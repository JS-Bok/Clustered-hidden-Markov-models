# Roadmap ChromHMM 1.10

`ChromHMM_parallel.jar` and `hg19.txt` are the unmodified Roadmap distribution and its chromosome-length file. ChromHMM is copyright Massachusetts Institute of Technology and distributed under GPL version 2 or later. See [COPYING](COPYING), the [Roadmap distribution](https://egg2.wustl.edu/roadmap/src/chromHMM/bin/) and its [source directory](https://egg2.wustl.edu/roadmap/src/chromHMM/bin/SRC/).

| File | SHA-256 |
| --- | --- |
| ChromHMM_parallel.jar | e1bed32813dd3721608760204a3bf489bc48fe3b28b6e9f2698a40057dfa08d3 |
| hg19.txt | 3cc099e47361c1a202aa7e75721e58cdd5d6b2a8dac10c52920646f0fa4c675c |

`ExportInformation.java` calls this version’s `informationInitializeNested()` with seed 999 and information smoothing 0.02. It reads the native start, transition and mark probabilities before the first training iteration or state reordering. The included Java 8 class runs without a compiler. To rebuild it, run the following command from this directory with a Java 8 JDK.

```sh
javac -cp ChromHMM_parallel.jar ExportInformation.java
```
