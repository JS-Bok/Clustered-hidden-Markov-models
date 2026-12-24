"""Fetch the 225 published LCL BigWigs. No dependency on Python packages.

This decoder is deliberately limited to the pinned UCSC fixedStep files in
tracks.tsv. Both the downloaded bytes and the 22 binary columns are verified.
"""
import csv
import hashlib
import os
from pathlib import Path
import re
import struct
import subprocess
import sys
import zlib
from concurrent.futures import ProcessPoolExecutor

HERE = Path(__file__).resolve().parent
DATA = HERE.parents[2] / "data/zou_lcl75"
BASE = "https://public.hoffman2.idre.ucla.edu/ernst/4WSCV/LCL_trackhub/hg19/signal_bigwig/"


def rows(name):
    with (HERE / name).open(encoding="ascii", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


TRACKS = rows("tracks.tsv")
SIZES = {z["chrom"]: int(z["bins"]) for z in rows("hg19.tsv")}


def require(ok, text):
    if not ok:
        raise ValueError(text)


def validate_manifest():
    names = {v["feature"] for v in TRACKS}
    donors = {n.split("_")[0] for n in names}
    require(len(TRACKS) == len(names) == 225 and len(donors) == 75 and
            all(re.fullmatch(r"NA\d{5}", d) for d in donors) and
            names == {d+"_"+m for d in donors for m in ("H3K27AC", "H3K4ME1", "H3K4ME3")},
            "Unexpected LCL feature panel")
    require(list(SIZES) == ["chr"+str(i) for i in range(1, 23)] and
            sum(SIZES.values()) == 14405156, "Unexpected hg19 bin counts")
    for r in TRACKS:
        require(int(r["cutoff"]) > 0 and all(re.fullmatch(r"[a-f0-9]{64}", r[k])
                for k in ("bigwig_sha256", "column_sha256")), "Bad manifest entry")
    by_hash = {}
    for r in TRACKS:
        by_hash.setdefault(r["bigwig_sha256"], set()).add(r["feature"])
    require([s for s in by_hash.values() if len(s) > 1] ==
            [{"NA18856_H3K4ME1", "NA18858_H3K4ME1"}], "Unexpected duplicate tracks")


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def decode(path, cutoff, fast=True):
    # Four-byte little-endian floats, one contiguous 200 bp fixedStep section
    # per compressed block. No zoom levels, interpolation or imputation.
    require(sys.byteorder == "little", "Use a little-endian host")
    bw = path.read_bytes()
    magic, ver, _, tree, start, stop = struct.unpack_from("<IHHQQQ", bw)
    require(magic == 0x888FFC26 and ver == 4 and tree < start < stop < len(bw),
            "Unexpected BigWig header")
    sig, _, key_size, value_size, n = struct.unpack_from("<IIIIQ", bw, tree)
    leaf, _, items = struct.unpack_from("<BBH", bw, tree+32)
    require((sig, value_size, n, leaf, items) == (0x78CA8C91, 8, 22, 1, 22),
            "Unexpected chromosome dictionary")
    chroms = {}
    for j in range(items):
        at = tree+36+j*(key_size+value_size)
        name = bw[at:at+key_size].rstrip(b"\0").decode("ascii")
        idx, size = struct.unpack_from("<II", bw, at+key_size)
        require(name in SIZES and size//200 == SIZES[name], "Unexpected chromosome size")
        chroms[idx] = name
    require(set(chroms.values()) == set(SIZES), "Missing chromosome")
    # Chunks are verified independently of the BigWig block sizes and order.
    blocks, = struct.unpack_from("<Q", bw, start)
    values = {name: bytearray() for name in SIZES}
    pos = start+8
    for _ in range(blocks):
        decoder = zlib.decompressobj()
        chunk = bw[pos:min(pos+32768, stop)]
        rec = decoder.decompress(chunk)
        require(decoder.eof, "Incomplete BigWig section")
        pos += len(chunk)-len(decoder.unused_data)
        idx, left, right, step, span, kind, _, count = struct.unpack_from("<IIIIIBBH", rec)
        dest = values[chroms[idx]]
        require((kind, step, span) == (3, 200, 200) and len(rec) == 24+4*count and
                left == len(dest)*50 and right == left+count*200, "Unexpected 200 bp layout")
        dest.extend(rec[24:])
    require(pos == stop, "Unexpected end of BigWig sections")
    try:
        if fast:
            import numpy as np
            fast = hasattr(np, "packbits") and tuple(map(int, np.__version__.split(".")[:2])) >= (1, 17)
    except ImportError:
        fast = False
    data = bytearray()
    for name, n in SIZES.items():
        require(len(values[name]) == n*4, "Truncated input for "+name)
        if fast:
            x = np.frombuffer(values[name], dtype="<f4")
            data.extend(np.packbits(x >= cutoff, bitorder="little").tobytes())
        else:
            bits = bytearray((n+7)//8)
            for i, v in enumerate(memoryview(values[name]).cast("f")):
                if v >= cutoff:
                    bits[i//8] |= 1 << (i % 8)
            data.extend(bits)
    return data


def prepare_one(row):
    mark = row["feature"]
    raw = DATA / "bigwig" / (mark+".bw")
    col = DATA / "columns" / (mark+".bits")
    if raw.exists() and sha(raw) != row["bigwig_sha256"]:
        raise ValueError("Existing BigWig differs from the manifest, left untouched: "+str(raw))
    if not raw.exists():
        part = raw.with_suffix(".bw.part")
        subprocess.run(["curl", "-fsSL", "--retry", "5", "--connect-timeout", "30",
                        "--speed-limit", "512", "--speed-time", "120", "--max-time", "1800",
                        "--proto", "=https", "--proto-redir", "=https", "-o", str(part),
                        BASE+raw.name], check=True)
        require(sha(part) == row["bigwig_sha256"], "Publisher checksum changed: "+raw.name)
        part.replace(raw)
    if not col.exists() or sha(col) != row["column_sha256"]:
        bits = decode(raw, int(row["cutoff"]))
        require(hashlib.sha256(bits).hexdigest() == row["column_sha256"],
                "Binarized bytes disagree with reference: "+mark)
        temp = col.with_suffix(".bits.part")
        temp.write_bytes(bits)
        temp.replace(col)
    return mark


def main():
    validate_manifest()
    if sys.argv[1:] == ["check"]:
        print("Manifest OK: 75 people x 3 marks, 22 autosomes")
        return
    if sys.argv[1:]:
        raise SystemExit("Run via run.sh")
    for folder in ("bigwig", "columns"):
        (DATA / folder).mkdir(parents=True, exist_ok=True)
    print("Keeping all 225 features, including both identical H3K4ME1 tracks "
          "(NA18856 and NA18858).", flush=True)
    with ProcessPoolExecutor(max_workers=3) as pool:
        for i, mark in enumerate(pool.map(prepare_one, TRACKS), 1):
            print(f"{i}/225 verified {mark}", flush=True)
    print("All BigWigs and binary columns verified.", flush=True)


if __name__ == "__main__":
    main()
