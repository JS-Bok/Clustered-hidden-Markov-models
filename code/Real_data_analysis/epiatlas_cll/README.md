# CLL CD19⁺ B세포 13명의 61상태 CHMM

CHMMs 루트에서 실행한다. CEEHRC 환자 13명의 동일한 200 bp 좌표를 맞춰 기증자당 H3K4me3, H3K27ac, H3K36me3 순서로 39열을 만든다. chr1–22와 X가 각각 한 서열이며 총 15,155,200개 bin으로 모형 하나를 학습한다. 기증자 순서, 에피게놈 ID 및 염색체별 공개 MD5는 `cohort.tsv`에 있다. [IHEC 데이터 포털](https://ihec-epigenomes.org/epiatlas/data/) · [공개 체크섬](https://ihec-epigenomes.org/epiatlas/index/post_processed_data/ChromHMM_SUPPL/hash.md5)

## 서버에서 다운로드와 적합

로컬에서 새 코드만 커밋·push한 뒤 서버의 저장소 루트에서 실행한다. 기존 분석과 같은 R 패키지 환경과 Linux의 `flock`을 사용한다. 아래 명령은 다운로드가 성공한 뒤 적합을 시작한다.

```bash
git pull --ff-only
mkdir -p logs
nohup bash -c 'bash code/Real_data_analysis/epiatlas_cll/run.sh download && exec bash code/Real_data_analysis/epiatlas_cll/run.sh fit 8' >> logs/cll13_61.log 2>&1 </dev/null &
echo $!
```

단계별로 실행하려면 아래 명령을 사용한다. `init`은 전체 자료의 초기값을 확인하고 종료한다.

```bash
bash code/Real_data_analysis/epiatlas_cll/run.sh download
bash code/Real_data_analysis/epiatlas_cll/run.sh init
nohup bash code/Real_data_analysis/epiatlas_cll/run.sh fit 8 >> logs/cll13_61.log 2>&1 </dev/null &
```

다운로더는 `data/epiatlas_cll13/`에 원본 299개를 저장한다. 기존 `data/epiatlas_local/` 또는 `data/epiatlas/`에서 체크섬이 맞는 파일을 먼저 재사용하고, 나머지만 IHEC에서 받는다. 원본은 6열이고 분석은 지정한 실측 3열을 선택한다.

## 기존 EpiATLAS 18상태 작업을 3개씩 재개

기존 명령이 `--jobs 6 --cores 8`이고 최상위 PID가 여전히 3533626이면 서버에서 실행한다.

```bash
python3 code/Real_data_analysis/epiatlas18/restart_3jobs.py 3533626
```

도구는 현재 사용자의 PID, 저장소, R 실행 파일, 실행 인자를 확인하고 해당 프로세스와 자손을 종료한다. 종료와 잠금 해제를 확인하면 기존 결과 폴더로 `--jobs 3 --cores 8`을 재실행한다. 로그는 `logs/epiatlas18_all23.log`에 추가한다. PID가 달라졌으면 `ps -ww -u "$USER" -o pid,ppid,args | grep '[e]piatlas18/run.R'`로 최상위 실행기를 확인한다. 기존 실행이 이미 끝난 경우에는 아래 명령으로 시작할 수 있다.

```bash
nohup Rscript code/Real_data_analysis/epiatlas18/run.R --jobs 3 --cores 8 >> logs/epiatlas18_all23.log 2>&1 </dev/null &
```

18상태 배치는 같은 실행 키의 완료된 시료를 건너뛰며, 미완료 시료에서는 저장된 HMM과 완료된 lambda를 재사용한다. 현재 계산 중이던 미저장 단계는 다시 계산한다.

## 초기화 및 산출물

염색체 안에서 동일한 양성 39비트 패턴이 연속 두 bin 이상 등장한 구간을 찾고, 그 구간에 속한 bin 수로 패턴을 정렬한다. 동률이면 39비트 패턴의 오름차순을 쓴다. 90%에 처음 도달하는 60개 양성 패턴을 상태 2–61로, 전체 0인 패턴을 상태 1로 둔다. 선택한 양성 패턴은 192,704개 연속 양성 bin 중 173,490개를 차지한다.

선택한 두 패턴이 원래 염색체에서 바로 이웃한 모든 위치에서 전이 횟수를 센다. 중간의 미선택 패턴과 염색체 경계를 가로지르는 쌍은 제외한다. 각 행을 선택 상태로 향한 전이 수로 정규화하고 균등행과 0.98 대 0.02로 섞는다. 전이가 한 건도 없는 행은 균등행을 쓴다. 초기 방출확률은 패턴의 1에 0.90, 0에 0.01이다. 실제 HMM 학습에는 미선택 패턴을 포함한 모든 bin이 들어간다.

`EM_MLE`와 `EM_MPLE`의 기본 수렴 기준, 반복 상한, lambda 순서, 경로 중단 기준 및 BIC 선택을 사용한다. 8은 한 CLL 모형의 염색체 병렬 워커 수다. 기존 18상태 작업 세 개(각 8워커)와 함께 돌리면 설정상 계산 워커는 최대 32개다. 61상태에서 원본 MPLE가 쓰는 조밀한 행 차분 행렬 하나는 약 3 GiB이고 계산 중 여러 행렬이 동시에 존재하므로 실제 메모리 사용량은 더 크다.

결과는 `results/epiatlas_cll13/`에 저장한다. `initial_patterns.tsv`는 패턴별 연속 bin 수와 유지·제외한 전이 수, `initial_transitions.tsv`는 원시 전이 횟수, `initial_A.tsv`는 평활 후 초기 확률이다. `initialization.rds`에는 초기 방출확률과 39열의 이름도 들어 있다. 적합 후 `HMM61.rds`, `CHMM61.rds`, `lambda_path.tsv`, `groups.tsv`, `row_distances.tsv`, `summary.tsv`를 확인한다. `groups.tsv`의 상태 번호는 초기 seed 번호와 대응하며 적합 과정에서 방출확률이 바뀔 수 있다.

같은 명령을 다시 실행하면 저장된 HMM과 완료된 lambda를 재사용한다. HMM 완료 전 또는 lambda 하나를 계산하는 도중에 멈추면 해당 적합은 처음부터 재개한다. `summary.tsv`는 전체 적합이 성공한 후 마지막에 기록된다.
