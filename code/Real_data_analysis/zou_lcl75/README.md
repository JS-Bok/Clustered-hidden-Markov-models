# Zou LCL 75명 · 상태 수 선택과 전이행 군집 분석

모든 분석은 75명의 200 bp 구간 전체를 사용한다. 두 표지 분석은 150개 열, 세 표지 분석은 225개 열을 사용한다. 아래 명령은 저장소 루트에서 실행한다.

| 목적 | 실행 파일 | 동시 작업 × 스레드 | `switch`가 중단할 수 있는 기존 작업 |
|---|---|---|---|
| 세 표지 Method 2의 112→101상태 추가 적합 | `bic.sh method2-101-112` | 최대 4 × 22 | 중단 없음 |
| 세 표지 Method 2의 100→2상태 HMM 및 CHMM BIC 비교 | `bic.sh method2` | 최대 4 × 22 | 중단 없음 |
| 세 표지의 80·100상태에서 초기화 방법 1·2 비교 | `bic.sh init` | 최대 4 × 22 | 중단 없음. 두 표지 작업 종료까지 대기 가능 |
| H3K27ac + H3K4me1의 40·60·80·100상태 HMM → CHMM 적합 | `bic.sh two-marks` | 4 × 22 | `chmm-refit` 배치만 |
| Newton 하한과 EM 허용오차를 조정한 CHMM 2~100상태 재적합 | `bic.sh chmm-refit` | 4 × 22 | `switch` 사용 불가 |
| 저장된 HMM에서 시작하는 CHMM 2~100상태의 BIC 비교 | `bic.sh chmm` | 4 × 22 | `switch` 사용 불가 |
| 일반 HMM 2~100상태의 BIC 비교 | `bic.sh` | 4 × 22 | 확인된 EpiATLAS, CLL 및 Zou 85·100상태 작업 |
| 85·100상태의 HMM 및 CHMM 적합 | `run.sh` | 2 × 22 | CLL의 PTE96 작업만 |

**이전 작업을 유지하려면 `start`를 사용한다.** 중단 대상 작업이 남아 있으면 시작을 보류한다. `switch`는 `status`로 대상을 확인한 뒤 사용한다. `start`와 지원되는 `switch` 명령은 `nohup`으로 실행한다. 접수 메시지 이후 로그에서 실제 시작 여부를 확인한다.

Linux의 Rscript, 기존 CHMMs 패키지, Rcpp 빌드 환경, OpenMP, Python 3.8 이상, `flock`과 `nohup`을 사용한다. 자료를 받으려면 `curl`도 필요하다. 저장소의 `code/Functions/`와 이 폴더, `epiatlas18/restart_3jobs.py`가 필요하다. 추가 Python 패키지는 사용하지 않는다.

## Method 2로 101~112상태 추가 적합

서버 저장소 루트에서 실행한다. 기존 225열 `ready.rds`를 그대로 읽고, 112·111·110·109상태부터 작업당 22스레드로 시작한다. 한 작업이 끝날 때마다 다음 상태 수를 배정한다. `start`에 입력 검사와 `nohup`이 포함된다.

```bash
p=code/Real_data_analysis/zou_lcl75/bic.sh
LCL_METHOD2_JOBS=4 bash "$p" method2-101-112 start
bash "$p" method2-101-112 status
tail -n 20 -F logs/zou_lcl75_method2_101_112.log
```

- 각 M은 모든 양성 구간의 빈도 상위 M−1개 패턴과 배경 1개로 시작한다. 상위 111개를 원래 입력에서 한 번 계산하고 M마다 초기 전이행렬을 다시 만든다. 공용 `EM_MLE`로 HMM을 적합한 뒤 같은 M의 HMM에서 `EM_MPLE`를 시작한다. λ 후보 60개, 조기 종료, EM 기준, ADMM 상한 100회는 기존과 같다.
- `bash "$p" method2-101-112 check`는 사전 검사만 한다. `stop`은 이 배치만 중단한다. `idle` 확인 후 같은 `start` 명령으로 재개한다. 완료한 M을 검증해 건너뛰고 HMM은 마지막 저장 반복부터 이어간다. 선택된 CHMM이 아직 없으면 저장된 HMM에서 첫 λ부터 다시 계산한다. 개별 로그는 `logs/zou_lcl75_method2_101_112/M112.log` 등이다.
- 결과는 `results/zou_lcl75_method2_101_112/`에 저장한다. `bic.tsv`, `best.tsv`, `best_hmm.tsv`, `bic.pdf`는 **새 12개**만 비교한다. λ=0인 행은 CHMM BIC를 비운다. BIC가 낮은 모형의 `em_converged`와 `admm_unconverged`도 확인한다.
- 12개 완료 후 기존 `results/zou_lcl75_method2/`의 99건과 입력·추정 코드·상위 99개 패턴이 모두 검증되면 새 폴더에 `bic_2_112.tsv`, `best_2_112.tsv`, `best_hmm_2_112.tsv`를 추가한다. 전체 111건을 기준으로 BIC 차이를 다시 계산한다. 기존 결과가 없어도 12개는 독립적으로 실행된다.

## Method 2로 100상태부터 2상태까지 적합

기존 LCL 75명의 세 표지 전체를 사용한다. 상태 수 M마다 전체 출현 빈도가 높은 양성 패턴 M−1개와 배경 1개를 선택한다. 순위는 한 번만 계산하고, 초기 전이행렬은 아래 Method 2 규칙으로 M마다 새로 계산한다. 각 M에서 공용 `EM_MLE`로 HMM을 적합한 뒤 그 결과로 공용 `EM_MPLE`를 시작한다. λ 후보 60개와 조기 종료, EM 및 ADMM 설정은 앞선 80·100상태 분석과 같다.

```bash
p=code/Real_data_analysis/zou_lcl75/bic.sh
bash "$p" method2 start
bash "$p" method2 status
tail -n 20 -F logs/zou_lcl75_method2.log
```

- `start`에 사전 검사와 `nohup`이 포함되어 있다. 따로 확인하려면 `bash "$p" method2 check`를 사용한다. 검사만 할 때는 기존 적합 결과를 복사하지 않는다.
- 첫 실행 시 `results/zou_lcl75_init/method2/`의 100·80상태 HMM과 CHMM을 검사한 뒤 새 폴더로 복사한다. 기존 결과는 보존한다. 두 건이 모두 검증되면 `2/99`에서 시작해 M=99, 98, 97, 96부터 97건을 적합한다. 완료 표시가 없는 M은 새로 적합한다. 입력, 추정 코드 또는 완료 파일 검증에 실패하면 로그를 확인한다.
- 동시 작업은 기본 4개이며 각각 22스레드를 쓴다. 작업 수를 줄이려면 시작할 때 `LCL_METHOD2_JOBS=2 bash "$p" method2 start`처럼 1~4를 지정한다. 다른 배치가 진행 중이면 중단하지 않고 시작을 보류한다.
- 중단은 `bash "$p" method2 stop`, 재개는 `idle` 확인 후 같은 `start` 명령을 쓴다. 완료한 M은 검증 후 건너뛴다. HMM은 마지막 저장 반복에서, CHMM은 저장된 HMM에서 λ 탐색을 재개한다. 아직 선택된 CHMM 파일이 없으면 첫 λ부터 다시 계산한다. M별 로그는 `logs/zou_lcl75_method2/M99.log` 등이다.

결과는 `results/zou_lcl75_method2/`에 저장한다.

| 파일 | 내용 |
|---|---|
| `bic.tsv` | 완료한 상태 수별 HMM·CHMM BIC, λ, 전이행 수 G, 감소량 M−G, EM·ADMM 진단. λ=0이면 CHMM BIC와 G는 공란이다. |
| `comparison.tsv` | 같은 M에서 기존 초기화와 Method 2 비교. 기존 자료의 서명과 완료 파일이 일치할 때만 `original`을 추가한다. |
| `best_hmm.tsv`, `best.tsv` | 99건 완료 후 각각 HMM과 양의 λ를 선택한 CHMM의 최소 BIC. CHMM은 선택한 행의 `em_converged`와 `admm_unconverged`를 함께 확인한다. |
| `bic.pdf`, `failures.tsv` | 배치 종료 시의 BIC 그림과 이번 실행에서 실패한 M 목록. |
| `ranked_patterns.tsv`, `hmm/M99/`, `M99/` 등 | 전체 빈도 상위 99개 패턴, 각 M의 초기값·HMM과 체크포인트, CHMM과 λ별 진단·군집·전이행 2-norm 거리. |

## 세 표지의 초기화 방법 비교

기존 Zou LCL 75명의 H3K27ac, H3K4me1, H3K4me3를 모두 사용한다. 입력은 225열, hg19 chr1–22의 200 bp 구간 14,405,156개다. `data/zou_lcl75/ready.rds` 또는 `results/zou_lcl75_bic/ready.rds`와 기존 검증 파일을 읽는다. 추가 다운로드는 필요 없다.

| 방법 | 양성 패턴 순위 | 80상태 | 100상태 |
|---|---|---|---|
| `method1` | 같은 양성 패턴이 2회 이상 연속한 구간의 총 bin 수 | 79개 + 배경 | 99개 + 배경 |
| `method2` | 단독으로 관측된 경우까지 포함한 전체 bin 수 | 79개 + 배경 | 99개 + 배경 |

두 방법 모두 염색체별로 집계한 빈도를 합산한다. 동률이면 기존 225열 순서로 패턴을 사전순 정렬한다. 초기 emission은 선택 패턴의 1에 0.90, 0에 0.01을 부여한다. 배경은 모든 열이 0인 패턴이다.

**초기 전이행렬**은 두 방법 모두 염색체 안의 인접 구간 14,405,134쌍으로 계산한다. 선택된 패턴과 정확히 일치하면 해당 상태에 가중치 1을 준다. 나머지는 상태별 Bernoulli likelihood를 합이 1이 되도록 정규화한다. 인접한 두 가중치 벡터의 외적을 모두 합친 뒤 행별로 정규화하고 기존과 같이 `0.98 × 전이확률 + 0.02/M`을 적용한다. 이 가중치는 초기화에만 사용한다.

**서버 실행**은 저장소 루트에서 다음과 같이 한다. 두 표지 작업이 진행 중이면 잠금이 풀릴 때까지 기다리고, 이미 끝났다면 바로 사전 검사를 시작한다. `nohup`이 내장돼 있다.

```bash
p=code/Real_data_analysis/zou_lcl75/bic.sh
bash "$p" init after-two-marks
bash "$p" init status
tail -F logs/zou_lcl75_init.log
```

기본값은 4작업 × 22스레드다. 동시 작업 수를 줄이려면 위 실행 명령 대신 `LCL_INIT_JOBS=2 bash "$p" init after-two-marks`처럼 1~4 사이 값을 지정한다. 작업 수를 줄여도 네 조합은 모두 실행한다.

```bash
# 필요에 따라 한 줄씩 실행한다.
bash "$p" init check      # 입력, 초기 패턴, 2상태 HMM 한 단계만 검사
bash "$p" init start      # 다른 배치가 없을 때 시작 또는 재개
bash "$p" init stop       # 이 배치의 대기 또는 실행만 중단
tail -n 20 logs/zou_lcl75_init/method2_M100.log
```

각 조합은 새 HMM을 학습한 뒤 해당 HMM에서 CHMM을 시작한다. 공용 EM_MLE와 EM_MPLE의 기존 설정을 사용한다. HMM은 허용오차 10⁻⁶, 최대 1,000회다. CHMM은 Newton 기준 `A_vec > 1e-6`, EM 허용오차 10⁻⁵, 최대 30회, ADMM 최대 100회이며 기존 λ 후보 60개와 조기 종료 규칙을 따른다. HMM은 매 EM 반복 후 저장한다. 재개 시 완료한 조합은 검증 후 건너뛴다. 미완료 HMM은 마지막 저장 지점에서, 중단된 CHMM은 해당 HMM에서 λ 탐색 첫 단계부터 재개한다.

**결과**는 `results/zou_lcl75_init/`에 저장한다.

- `comparison.tsv`는 같은 M에서 초기화별 결과를 비교한다. 입력과 추정 코드가 일치하고 파일 검증을 통과한 기존 세 표지 HMM·CHMM이 있으면 `original`로 함께 표시한다. `hmm_gap`은 해당 M에서 현재까지 가장 높은 HMM 로그우도에서 해당 행의 로그우도를 뺀 값이다. 0인 행이 가장 높다.
- `bic.tsv`는 이번 네 조합만 담는다. `groups`는 서로 다른 전이행 수 G, `M_minus_G`는 감소한 행 수다. λ=0이면 CHMM BIC와 G를 비운다. `best.tsv`는 네 조합을 완료한 뒤 양의 λ 중 CHMM BIC가 가장 낮은 조합을 표시한다. 수렴 여부는 별도로 확인한다.
- `method1/hmm/M80/` 등에는 `initial_patterns.tsv`, `initial_transitions.tsv`, `initial_A.tsv`, HMM 및 반복 기록을 저장한다. `method1/M80/` 등에는 CHMM 결과와 `lambda.tsv`를 저장한다. 선택된 λ에서 `em_converged=TRUE`와 `admm_unconverged=0`을 확인한다. 기존 분석에 없던 수렴 기록은 비교표에서 공란이다.

## 두 표지로 40·60·80·100상태 HMM과 CHMM 적합

기존 세 표지 분석에서 사용한 `ready.rds`를 그대로 읽는다. 서버에 코드를 반영한 뒤 아래 명령을 한 번 실행한다.

```bash
p=code/Real_data_analysis/zou_lcl75/bic.sh
bash "$p" two-marks switch
```

`switch`는 150개 열의 구성, 네 초기값, R 계산을 먼저 검사한다. 검사를 통과하고 남은 적합이 있으면 `chmm-refit`에만 중단을 요청한다. 해당 배치와 2~100상태 작업의 잠금이 모두 풀려야 시작한다. 이미 종료됐으면 그대로 진행한다. 180초가 지나도 잠금이 남으면 강제 종료 없이 새 작업을 보류한다. 이전 배치의 완료 결과와 HMM은 유지되며 중단된 CHMM의 λ 탐색은 재실행 시 처음부터 진행된다.

```bash
bash "$p" two-marks status
tail -F logs/zou_lcl75_ac_me1.log
# 필요할 때만 사용
bash "$p" two-marks check    # 사전 검사만 수행
bash "$p" two-marks stop     # 두 표지 배치만 중단
bash "$p" two-marks start    # 다른 배치가 종료된 뒤 미완료 작업 재개
```

각 상태 수에 22스레드를 배정한다. 각 작업은 HMM을 먼저 학습하고 수렴한 HMM에서 CHMM을 시작한다. HMM은 매 EM 반복을 저장한다. 완료한 상태 수는 검증 후 건너뛴다.

- **입력**은 hg19 chr1–22의 14,405,156개 구간이다. H3K27ac 75열과 H3K4me1 75열만 남기고 같아진 패턴을 합친 후 염색체별 연속 구간을 다시 센다. 양성 구간은 3,052,664개이며 같은 양성 패턴이 두 번 이상 이어진 구간은 124,023개, 해당 패턴은 1,150종이다. 동일한 H3K4me1 신호를 갖는 NA18856과 NA18858도 원자료대로 유지한다.
- **초기화**에는 두 표지의 연속 양성 구간 수 상위 39·59·79·99개 패턴과 배경 1개를 각각 사용한다. 학습에는 모든 구간을 사용한다.
- **공용 기본 설정**을 사용한다. HMM은 EM 허용오차 10⁻⁶, 최대 1,000회다. CHMM은 Newton 갱신 대상 `A_vec > 1e-6`, EM 허용오차 10⁻⁵, 최대 30회, ADMM 최대 100회다. 기존 λ 후보 60개와 조기 종료 규칙을 유지한다. `bic_refit.R`에서는 수렴 기록 기능만 재사용한다.
- **결과**는 `results/zou_lcl75_ac_me1/`에 저장한다. `features.tsv`와 `ranked_patterns.tsv`는 열과 초기 패턴 순위, `hmm/M40/` 등은 HMM과 중간 저장본, `M40/` 등은 CHMM과 `lambda.tsv`를 담는다. 상태별 로그는 `logs/zou_lcl75_ac_me1/M40.log` 등에서 확인한다.
- **비교**는 `bic.tsv`에서 확인한다. `groups`는 전체 전이행이 서로 다른 군집 수 G이며 자유도는 150M + G(M−1)이다. λ가 0이면 CHMM BIC와 군집 수를 비운다. 네 작업 종료 후 양의 λ가 선택된 모형 중 BIC가 가장 낮은 모형을 `best.tsv`에 기록한다. 두 표지와 세 표지는 관측변수가 달라 BIC 절댓값을 직접 비교할 수 없다.

## Newton 갱신 기준과 EM 허용오차를 조정한 CHMM 재적합

기존 HMM 99개를 그대로 사용해 각 상태 수에서 λ를 다시 선택한다. 서버에서 아래 명령을 실행한다.

```bash
p=code/Real_data_analysis/zou_lcl75/bic.sh
bash "$p" chmm-refit check && bash "$p" chmm-refit start
bash "$p" chmm-refit status
tail -F logs/zou_lcl75_chmm_bic_n10_e6.log
```

`start`는 자체 검사 뒤 100·99·98·97상태부터 최대 4개 작업을 실행한다. 각 작업이 염색체별 계산에 22스레드를 사용한다. `nohup`이 내장되어 있어 접속을 종료해도 계속된다. 기존 HMM이나 CHMM 배치가 실행 중이면 새로 시작하지 않는다.

| 공용 EM_MPLE의 설정 | 기존 `chmm` | 이번 `chmm-refit` |
|---|---:|---:|
| Newton 갱신에 포함하는 자유좌표 | `A_vec > 1e-6` | `A_vec > 1e-10` |
| EM의 벌점 로그우도 상대변화 허용오차 | `1e-5` | `1e-6` |

공용 함수의 파일은 두 기존 분석의 검증 대상이다. `bic_refit.R`은 별도 R 프로세스 안에서 공용 전이함수의 Newton 갱신 조건 한 곳만 찾아 바꾸고, 공용 `EM_MPLE`에 `tol=1e-6`을 전달한다. 조건이 한 곳에서 확인되지 않으면 검사를 중단한다. EM 최대 30회, ADMM 최대 100회와 잔차 기준, γ=3.7, 군집 판정 기준, λ 후보 60개, 조기 종료와 BIC 선택 규칙은 기존 서버 실행과 같다.

결과는 `results/zou_lcl75_chmm_bic_n10_e6/`에 별도로 저장한다. 기존 CHMM 결과는 필요하지 않다.

- `bic.tsv`와 `best.tsv`의 `EM`, `em_converged`, `admm_at_cap`, `admm_unconverged`는 선택된 λ의 반복 수와 수렴 기록이다. 마지막 두 열은 각각 ADMM 100회에 도달한 EM 단계 수와 잔차 기준을 하나라도 충족하지 못한 EM 단계 수다. 100회에서 수렴할 수도 있다.
- 수렴 정보는 비교를 위한 진단이다. 기존과 같이 양의 λ에서 선택한 BIC를 집계하므로 해석 전 `em_converged=TRUE`와 `admm_unconverged=0`을 확인한다. λ=0이면 CHMM BIC와 수렴 열이 빈칸이다.
- `M98/lambda.tsv` 등에는 시도한 λ별로 마지막 EM 상대변화, ADMM 잔차를 허용오차로 나눈 최댓값, 후보 BIC와 선택 여부를 남긴다. 조기 종료를 일으킨 후보도 기록되므로 최종 선택은 `selected=TRUE`로 확인한다. 개별 로그는 `logs/zou_lcl75_chmm_bic_n10_e6/M98.log` 등이다.
- `bash "$p" chmm-refit stop`으로 중단을 요청한다. `status`가 `idle`이면 같은 `start` 명령으로 재개한다. 완료된 상태 수는 건너뛰고 계산 중이던 상태 수의 λ 탐색은 해당 HMM에서 다시 시작한다.

## 저장된 HMM으로 2~100상태 CHMM의 BIC 비교

일반 HMM 99개가 끝났으면 이 단계부터 실행한다. `results/zou_lcl75_bic/M{M}/HMM{M}.rds`에서 같은 M의 적합을 읽는다. 원본 HMM 파일과 `bic.tsv`는 그대로 둔다.

```bash
p=code/Real_data_analysis/zou_lcl75/bic.sh
bash "$p" chmm check && bash "$p" chmm start
```

`check`는 기존 입력, 코드 검증값, 99개 HMM의 수렴 기록·모형·BIC를 확인하고 2상태 로그우도를 한 번 계산한다. 입력이나 적합 결과가 빠진 경우 해당 경로를 확인한다. 자동으로 HMM을 다시 적합하지 않는다. `start`는 `nohup`으로 실행되며 자체 검사 후 4개 작업에 각각 22스레드를 배정한다. 이전 분석을 종료하는 `switch`는 CHMM에 사용하지 않는다.

```bash
bash code/Real_data_analysis/zou_lcl75/bic.sh chmm status
tail -F logs/zou_lcl75_chmm_bic.log
# 특정 상태 수의 계산 내역
tail -n 15 logs/zou_lcl75_chmm_bic/M100.log
```

`bic_chmm.R`에서 공용 `EM_MPLE(y, dist_class="mvbern", initial_hmm=h, parallel_core=22L)`를 사용한다. 각 M에서 기존 60개 λ 후보와 조기 종료 규칙을 유지한다. λ별 로그우도와 HMM 로그우도 차이의 절댓값이 `0.5 × log(n) × (M−1)²`를 넘으면 그 후보를 채택하기 전에 탐색을 끝낸다. 그때까지 채택 가능한 양의 λ 중 최소 BIC를 구하고, 이 값을 M 간에 비교한다.

| `status` | 의미 | CHMM BIC 비교 |
|---|---|---|
| `clustered` | 양의 λ가 선택되고 전이행을 공유하는 상태가 있음 | 포함 |
| `no_fusion` | 양의 λ가 선택되고 모든 전이행이 다름 | 포함 |
| `hmm_fallback` | 공용 함수가 λ=0인 초기 HMM을 반환함 | CHMM BIC·로그우도·군집 수와 두 차이를 공란으로 두고 제외 |

`hmm_fallback`만 보고 조기 종료와 후보별 계산 오류를 구별할 수 없다. 완료 건수는 공용 함수의 반환값을 저장한 건수다. 이 값으로 CHMM의 EM 또는 ADMM 수렴을 판정할 수 없다.

**결과는 `results/zou_lcl75_chmm_bic/`에 저장한다.**

- `bic.tsv`는 M별로 갱신한다. `groups`는 서로 다른 전체 전이행 수 G, `M_minus_G`는 M−G이다. BIC는 `−2 × loglik + (225M + G(M−1)) × log(14,405,156)`으로 검산한다.
- `delta_BIC`는 현재 비교 가능한 최소 CHMM BIC와의 차이다. `delta_vs_hmm`은 같은 M의 CHMM BIC에서 HMM BIC를 뺀 값으로, 음수이면 CHMM의 BIC가 더 낮다.
- `best.tsv`는 99개 M의 처리가 끝난 뒤 양의 λ가 선택된 모형 중 최소 BIC 한 행을 담는다. 동점이면 작은 M을 택한다. 미완료이거나 모두 λ=0이면 헤더만 남는다. `bic.pdf`는 배치 종료 시 생성한다.
- `M{M}/summary.tsv`는 개별 결과다. 양의 λ가 선택되면 `CHMM{M}.rds`, `groups.tsv`와 `row_distances.tsv`도 저장한다. `failures.tsv`에는 실행 오류로 완료하지 못한 M을 기록한다.

`bash "$p" chmm stop`으로 중단한 뒤 `idle`을 확인하고 `bash "$p" chmm start`로 재개한다. `complete.md5`가 있고 검증된 M은 λ=0도 건너뛴다. 도중에 멈춘 M은 저장된 HMM에서 λ 탐색을 다시 시작한다. 이미 선택된 CHMM 파일이 있고 출력만 중단됐다면 그 파일을 읽어 출력을 마무리한다.

## 일반 HMM의 상태 수 선택

```bash
p=code/Real_data_analysis/zou_lcl75/bic.sh
bash "$p" status
bash "$p" check
```

- `data/zou_lcl75/ready.rds`와 `ready.md5`에서 입력 체크섬과 두 자료 목록을 확인한다. 이전 모델의 실행 키는 재사용하지 않는다. ready.rds가 없으면 검증된 `columns/*.bits` 225개로 새 결과 폴더에 입력을 재구성한다. 두 입력이 모두 없을 때는 기존 `python3 -u code/Real_data_analysis/zou_lcl75/download.py`로 자료를 먼저 준비한다.
- 사전 검사에서 입력, 85·100상태 초기값, 2상태 HMM 한 단계의 22스레드 계산과 기존 결과를 확인한다. 검사에 실패하면 이전 작업을 유지한다.
- 중단 범위는 현재 사용자와 저장소가 일치하는 기존 EpiATLAS 시료별·패턴별 작업, CLL의 PAT61·PT37·PTR60·PTE96·PAE69·AE69·PA30 및 AE69→PA30 대기열, 이전 Zou 85·100 적합과 해당 하위 프로세스다. 같은 상위 폴더의 `Clustered-hidden-Markov-models_CLL_FB_a95c295`에서는 CLL 작업을 확인한다. 임의의 R 세션이나 다른 프로젝트에는 신호를 보내지 않는다.
- 작업 경로, PID 시작 시각과 사용 중인 잠금을 확인한다. 확인된 이전 작업에는 SIGTERM을 보내고 종료를 기다린다. 소유자를 확인하지 못한 잠금이나 이전 Zou 준비 작업이 남아 있으면 새 적합을 시작하지 않는다. 강제 종료는 사용하지 않는다. 기존 저장 파일은 보존하며 저장되지 않은 반복은 유실될 수 있다.
- 첫 실행은 M=100, 99, 98, 97부터 시작한다. 빈자리가 생길 때마다 다음 M을 배정한다. 최대 88개는 논리 스레드 수다. 물리 코어 수, 공유 자원, 순차 계산 구간에 따라 CPU 사용률과 경과 시간이 달라진다.

| 명령 | 동작 |
|---|---|
| `bash "$p" check` | 사전 검사만 실행한다. 이전 작업을 중단하지 않는다. |
| `bash "$p" switch` | 사전 검사 후 확인된 이전 작업을 종료하고 새 적합을 시작한다. 활성 BIC 배치는 중복 실행하지 않는다. |
| `bash "$p" start` | 이전 작업을 중단하지 않고 시작하거나 재개한다. 기존 대상 작업이 있으면 시작하지 않는다. |
| `bash "$p" stop` | 이 BIC 배치의 중단을 요청한다. 상태가 idle로 바뀐 뒤 start로 재개한다. |
| `bash "$p" status` | 이전 작업과 현재 BIC 배치, 완료 수, 적합 중인 M, 마지막 EM 반복과 잠정 최소 BIC를 표시한다. |

```bash
tail -F logs/zou_lcl75_bic.log
tail -n 12 logs/zou_lcl75_bic/M100.log
```

저장된 HMM과 요약표가 검증되면 해당 M을 건너뛴다. 중간에 멈춘 모형은 `hmm_progress.rds`에 저장된 마지막 EM 반복부터 이어 간다. 실패한 모형이 있어도 다른 모형을 계속 처리한다. 실패 원인을 해결한 후 `start`로 미완료분을 다시 시도한다. 입력 또는 추정 코드가 변경되면 `analysis.key` 대조에서 중단한다. 이전 적합 때의 입력과 코드로 돌아가거나 별도 결과 디렉터리를 사용한다.

`bic_fit.R`은 공용 `EM_MLE(max_step=1L)`를 직전 전이행렬과 방출확률에서 이어 호출하고 각 반복을 저장한다. 수렴 판단에 `em_relative_change`를 사용한다. 85·100상태도 별도로 적합한다. `bic_queue.py`는 동시 작업과 결과 집계를, `bic_handover.py`는 이전 작업의 확인과 전환을 담당한다.

공용 `BICscore`를 호출하고 로그우도와 자유도로 검산한다. 전이행이 서로 다르면 자유도는 M×225 + M×(M−1)이다. 정확히 같은 행이 있으면 공용 함수가 서로 다른 행 수로 전이 자유도를 센다. 초기분포는 정상분포다.

모든 결과는 `results/zou_lcl75_bic/`에 저장한다. 기존 `results/zou_lcl75/`는 그대로 둔다.

| 파일 | 의미 |
|---|---|
| `bic.tsv` | 완료된 모형별 EM 반복, 수렴 여부, 로그우도, 자유도, BIC와 수렴한 모형 중 최솟값과의 차이. 각 모형 종료 시 갱신한다. |
| `best.tsv` | 99개가 모두 수렴한 뒤 선택한 한 행. 그전에는 헤더만 있다. 최소가 100이면 이번 탐색 범위의 경계라는 점에 유의한다. |
| `bic.pdf` | 작업이 끝난 뒤 생성하는 상태 수별 BIC 곡선. 회색 ×는 미수렴, 주황색 점은 수렴한 후보 중 최솟값이다. |
| `failures.tsv` | 이번 실행에서 실패한 M과 로그 위치. 최대 반복으로 종료한 모형은 bic.tsv의 converged 열에서 별도로 확인한다. |
| `M85/HMM85.rds` 등 | 상태 수별 모형, 같은 폴더의 초기 패턴·반복 기록·체크포인트·요약표. |

## 85·100상태의 HMM 및 CHMM 적합

```bash
p=code/Real_data_analysis/zou_lcl75/run.sh
bash "$p" status
bash "$p" check
```

- `check`는 `main.R`에서 일반 행렬과 압축 입력의 수치 오차, gradient와 Newton 방향, 희소행렬 및 22스레드 계산을 점검한다.
- `prepare`는 PTE96을 유지하고 자료 다운로드와 초기화까지 백그라운드에서 진행한다. [저자 공개 BigWig](https://public.hoffman2.idre.ucla.edu/ernst/4WSCV/LCL_trackhub/hg19/signal_bigwig/) 225개를 최대 3개씩 받고 원본과 변환 결과의 SHA-256을 각각 검증한다. 이미 검증된 파일은 재사용한다. 두 초기화까지 정상이어야 다음 단계로 넘어간다.
- `switch`는 준비가 끝난 뒤 다음 범위의 작업을 중단한다. 현재 사용자 소유의 `epiatlas_cll/panels.R fit PTE96` 작업과 그 하위 작업만 종료한다. 현재 저장소 및 같은 상위 폴더의 `Clustered-hidden-Markov-models_CLL_FB_a95c295`를 확인한다. PTE96이 이미 종료되었으면 그대로 진행한다. 작업이 둘 이상이거나 잠금의 소유자를 확인할 수 없으면 전환을 중단한다. PTE96에서 이미 저장한 파일은 보존되며, 저장 전의 반복은 유실될 수 있다.
- `start`와 `switch`는 각각 22스레드인 R 프로세스 두 개를 실행한다. 실행 중인 모형과 `summary.tsv`가 완성된 모형을 건너뛴다. HMM 적합이 끝나면 결과를 저장한다. 중간에 멈춘 HMM은 초기값에서 다시 시작하고, CHMM은 저장된 HMM에서 첫 λ부터 다시 시작한다.
- `run.key`가 다르면 이전 결과를 섞지 않고 중단한다. 준비 완료 메시지와 실제 적합 완료는 구별한다. 각 모형의 `summary.tsv`가 완료 기준이다.

```bash
tail -F logs/zou_lcl75_switch.log
tail -n 10 -F logs/zou_lcl75_M85.log logs/zou_lcl75_M100.log
```

`fit.R`은 공용 `EM_MLE`와 `EM_MPLE`를 직접 호출한다. CHMM은 같은 HMM에서 각 λ의 적합을 시작하며 group-fused SCAD와 BIC로 군집을 추정한다. 각 λ에서 EM 최대 30회, 허용오차 10⁻⁵, ADMM 최대 100회를 사용한다. 기존 조기 종료 규칙에 따라 λ 후보 60개를 모두 실행하기 전에 끝날 수 있다.

- `data/zou_lcl75/`에 원본 `bigwig/`, 이진 열 `columns/`, 분석 입력 `ready.rds`, 패턴 빈도 `ranked_patterns.tsv`가 생성된다.
- `results/zou_lcl75/M85/`와 `results/zou_lcl75/M100/`에 초기값, `HMM*.rds`, `CHMM*.rds`, `summary.tsv`를 구분해 저장한다. `groups.tsv`에는 상태별 군집과 225개 방출확률, `row_distances.tsv`에는 자기전이를 포함한 전이행 전체의 L2 거리와 방출확률 벡터의 L2 거리가 있다.
- `summary.tsv`에 선택된 λ, 군집 수, HMM과 CHMM의 로그우도와 BIC를 기록한다. `clustered`는 선택된 적합에서 전이행이 묶인 경우, `no_fusion`은 양의 λ에서 묶이지 않은 경우, `hmm_fallback`은 채택한 λ가 없어 HMM으로 돌아간 경우다. 이 요약표로는 ADMM 수렴 여부를 판단할 수 없다.

## 세 표지 원자료와 공통 초기화 규칙

[Zou, Maciejewski & Ernst (2025)](https://doi.org/10.1038/s42003-025-08179-5)의 LCL 시료 75명에서 H3K27ac, H3K4me1, H3K4me3를 측정한 225개 열을 사용한다. hg19의 chr1–22를 각각 독립 서열로 처리하고, 200 bp 구간 14,405,156개를 모두 학습한다. 같은 구간에서 얻은 225개 값을 하나의 관측벡터로 묶는다.

- 공개 신호를 원본 그대로 보관하고, 0/1 입력을 재구성한다. `tracks.tsv`는 저자 모형의 열 순서와 열별 임계값, 원본 및 이진 열의 검증값이다. 임계값은 각 열에서 전체 구간의 평균을 모수로 하는 Poisson 분포의 0.9999 분위수와 1 중 큰 값이다. 해당 값 이상이면 1로 둔다. 공개 BigWig로부터 재구성했으므로 저자가 학습에 사용한 중간 이진 행렬과의 완전 일치를 전제하지 않는다.
- 공개된 NA18856과 NA18858의 H3K4me1 파일은 바이트 단위로 동일하다. 두 열 모두 유지하므로 같은 관측 신호가 두 번 반영된다.
- 한 염색체 안에서 동일한 225차원 양성 패턴이 두 구간 이상 연속된 경우에만, 그 구간 수를 패턴별로 합산한다. 합계가 같으면 `tracks.tsv` 순서의 비트열을 오름차순으로 비교한다. 연속 양성 구간 54,699개에는 921개 패턴이 있다.
- `seed_model`은 상태 수 M에 대해 상위 M−1개 연속 양성 패턴과 전체 0인 배경을 사용한다.

| 모형 | 초기 패턴 | 포함한 연속 양성 구간 |
|---|---|---|
| M85 | 배경 1 + 상위 84 | 51,055 / 54,699 (93.34%) |
| M100 | 배경 1 + 상위 99 | 51,465 / 54,699 (94.09%) |

기존 CLL 방식대로 초기 방출확률은 패턴의 1에 0.90, 0에 0.01을 준다. 선택된 패턴의 모든 출현 위치에서 바로 인접하는 두 구간이 모두 선택된 경우에만 초기 전이 횟수를 센다. 행별 상대도수에 0.98을 곱하고 각 칸에 0.02/M을 더한다. 관측된 전이가 없는 행은 균등분포다. 이 선택은 초기화에만 쓰며, 적합 중 배경 상태나 방출확률을 고정하지 않는다.

`input.cpp`가 염색체별로 이진 패턴과 구간별 번호를 만든다. `PackedBernoulli.R`의 `packed_bernoulli_sequences()`가 이를 검증하고 공용 추정 함수에 전달한다. `PackedBernoulli_FB.cpp`는 압축 상태에서 forward–backward를 계산한다. 각 구간의 원래 순서와 염색체 경계를 유지한다.

HMM은 조건부 독립 Bernoulli 방출모형으로 최대 1,000회, 상대변화 허용오차 10⁻⁶을 사용한다. MLE와 MPLE 모두 같은 벡터화된 gradient를 사용한다. 기존 `grad_LB`의 행렬곱 순서를 바꿔 반복 계산을 줄인 식이며, 부동소수점 반올림 차이는 있을 수 있다. MLE는 행별 Newton 방향을 구하고 MPLE는 기존 ADMM 항과 Newton 계산을 유지한다. MPLE는 관측 자료 형식에 관계없이 상태 수가 같으면 전이행 차분행렬 D, 전치행렬, 두 행렬의 곱을 희소행렬로 한 번 계산해 EM 반복과 λ 후보 사이에 재사용한다.

`run.key`와 `analysis.key`에는 코드 경로와 내용의 검증값이 포함된다. 파일명을 바꾸면 기존 실행과 키가 달라진다. 진행 중인 적합은 시작할 때 사용한 버전으로 마치고, 다른 버전은 별도 작업 사본에서 실행한다. BIC 실행기는 기존 `ready.rds`의 파일 검증값과 열·염색체 목록을 별도로 대조한다.
