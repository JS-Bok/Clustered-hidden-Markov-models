# CLL 13명의 표지 조합별 CHMM 적합

## PT37 완료 후 PAE69만 시작

원래 Git 저장소에서 코드를 갱신한 뒤 아래 명령을 실행한다. 이전에 PT37을 실행한 `Clustered-hidden-Markov-models_CLL_FB_a95c295`는 고정된 버전의 실행용 복사본이다. 그 폴더의 PTR60과 PTE96은 그대로 둔다. 기존 CLL 자료 `data/epiatlas_cll13`의 299개 파일을 재사용한다. 다른 경로에 받았다면 기존과 같은 `CLL_DATA_DIR`를 지정한다.

```bash
cd ~/Volume2/jsbok/Project1_CHMM/Clustered-hidden-Markov-models
p=code/Real_data_analysis/epiatlas_cll/panels.sh
bash "$p" start PAE69 23
bash "$p" status PAE69
tail -n 10 -F logs/cll13_PAE69.log
```

`start PAE69 23`은 입력 체크섬과 R 환경, PAE69의 설정을 확인한 뒤 모형 하나를 `nohup`으로 실행한다. `PAE69 submitted`와 `running`을 확인하면 접속을 종료해도 된다. `Ctrl+C`는 위의 로그 보기만 종료한다. 상태 확인은 현재 저장소의 PAE69에 한정된다. 다른 작업에는 신호를 보내지 않는다. `start 23`과 `switch 23`은 이전 세 조합용이다.

PAE69는 환자별로 H3K4me3, H3K27ac, H3K4me1 순서로 쌓는다. 동일한 양성 패턴이 두 bin 이상 연속된 104,111개 bin 중 93,747개를 설명하는 68개 패턴에 배경을 더한다. `results/epiatlas_cll13_PAE69/panel.tsv`에서 39열과 69상태를 확인하고, 완료 후 같은 폴더의 `summary.tsv`에서 결과를 확인한다.

중단되면 같은 `start PAE69 23`을 다시 실행한다. 이미 실행 중이거나 완료된 작업은 건너뛴다. 완료된 `HMM69.rds`와 각 λ의 결과를 재사용하고, 미완료 HMM 또는 미완료 λ는 해당 단계부터 다시 계산한다.

기존 PAT61을 FB 최적화 이전 코드로 시작했다면 처음 실행한 버전을 기록해 둔다. PAE69 추가로 기존 모델의 R 코드는 바뀌지 않는다. 다만 이전 FB 변경까지 함께 받으면 기존 PAT61의 체크포인트를 나중에 재개할 때 당시 버전이 필요할 수 있다. 기존 `run.key`는 보존한다.

## PT37·PTR60·PTE96 일괄 전환

```bash
git pull --ff-only
p=code/Real_data_analysis/epiatlas_cll/panels.sh
bash "$p" status
bash "$p" switch 23
bash "$p" status
```

`status`에 표시되는 두 기존 EpiATLAS 실행기와 CLL의 진행 상황을 확인한다. 같은 배치가 launcher와 batch로 한 번씩 표시될 수 있다. `switch 23`은 다음 순서로 실행한다.

1. CLL 파일의 MD5, 분석 설정 키, R 환경과 희소행렬 연산을 점검한다. 이 단계에서 실패하면 기존 작업은 계속 진행된다.
2. 동일한 리눅스 사용자와 저장소에서 실행한 `epiatlas18/run.R --jobs 3 --cores 8`, `epiatlas18/run_patterns_queue.R --jobs 6 --cores 8`만 찾아 해당 실행기와 자손 프로세스에 종료 신호를 보낸다. Python 3 표준 라이브러리와 기존 `restart_3jobs.py`의 보조 함수를 사용한다. 예전 배치의 완료된 결과, 저장된 HMM과 완료된 λ는 보존된다. 저장 직전이던 계산은 재실행해야 할 수 있다.
3. 기존 배치와 시료별 잠금이 해제된 뒤, 새 조합마다 `nohup`으로 R 프로세스를 띄운다. 실행기 종료 후에도 소켓 워커가 정리되는 데 시간이 걸릴 수 있다. 120초 안에 해제되지 않으면 새 작업을 시작하지 않는다. `status`로 확인하고 해제된 뒤 `start 23`을 실행한다. 잠금 파일은 삭제하지 않는다.
4. 세 조합의 상태가 출력되면 접속을 종료해도 된다. 이미 실행 중이거나 완료된 조합은 건너뛴다. 기존 CLL 61상태 모형이 중단됐더라도 자동으로 시작하지 않는다.

`switch` 대신 단계별로 실행할 수도 있다.

```bash
p=code/Real_data_analysis/epiatlas_cll/panels.sh
bash "$p" check && bash "$p" stop-old && bash "$p" start 23
```

`stop-old`만 호출하면 두 배치를 중단하고 CLL은 새로 시작하지 않는다. 데이터 검사에서 파일 오류가 있는 경우에만 `bash code/Real_data_analysis/epiatlas_cll/run.sh download`로 원본을 점검하고 빠진 파일을 복구한다.

## 전환 중 시료 잠금이 남았을 때

`Still exiting: []`는 추적한 실행기와 자손이 종료되었다는 뜻이다. 분리된 R 워커가 잠금을 이어받았을 수 있다. `.fit.lock` 파일은 지우지 않는다. 파일이 존재해도 실제 잠금이 풀리면 시작할 수 있다.

```bash
p=code/Real_data_analysis/epiatlas_cll/panels.sh
bash "$p" status
bash "$p" start 23
```

`start 23`은 기존 작업에 신호를 보내지 않는다. 실행기와 잠금이 모두 사라지면 새 작업을 시작한다. 잠금이 남아 있으면 두 배치의 바쁜 시료를 모두 표시한다. 각 시료 아래에서 파일을 열고 있는 같은 사용자의 PID, 부모 PID, 프로세스 상태 및 종류를 확인한다.

모든 잠금이 `orphan candidate`로 표시된 경우에만 다음 명령을 선택할 수 있다.

```bash
bash "$p" recover 23
bash "$p" status
```

`recover 23`은 기존 실행기와 배치 잠금이 없고, 종료된 시료 작업에서 잠금을 이어받은 R 보조 프로세스만 확인될 때 해당 프로세스에 SIGTERM을 보낸다. 사용자, 저장소, 시료별 잠금 파일, 원래 잠금 보유 PID의 종료, 부모 PID 1과 PSOCK 또는 renv 보조 프로세스의 실행 인자를 확인하고, PID 재사용을 피하기 위해 pidfd를 사용한다. 모든 잠금이 해제되어야 새 작업을 시작한다. `diagnostic only`가 있거나 소유자를 확인할 수 없으면 자동 정리하지 않는다. 이때는 `status` 출력으로 원인을 확인한다. 일반 `switch`, `start`, `status`는 이 추가 종료 절차를 실행하지 않는다.

## 학습 구성과 확인

| 작업 | 표지 | 관측 차원 | 양성 패턴 + 배경 | 로그 | 결과 폴더 |
|---|---|---:|---:|---|---|
| PT37 | H3K4me3, H3K36me3 | 26 | 36 + 1 | `logs/cll13_PT37.log` | `results/epiatlas_cll13_PT37` |
| PTR60 | H3K4me3, H3K36me3, H3K27me3 | 39 | 59 + 1 | `logs/cll13_PTR60.log` | `results/epiatlas_cll13_PTR60` |
| PTE96 | H3K4me3, H3K36me3, H3K4me1 | 39 | 95 + 1 | `logs/cll13_PTE96.log` | `results/epiatlas_cll13_PTE96` |
| PAE69 | H3K4me3, H3K27ac, H3K4me1 | 39 | 68 + 1 | `logs/cll13_PAE69.log` | `results/epiatlas_cll13_PAE69` |
| PAT61 기존 | H3K4me3, H3K27ac, H3K36me3 | 39 | 60 + 1 | `logs/cll13_61.log` | `results/epiatlas_cll13` |

조합별로 염색체 1–22와 X를 독립 서열로 둔다. 13명 관측벡터를 같은 위치에서 쌓은 총 15,155,200개 bin을 전부 학습한다. 연속 양성 bin의 90%를 설명하는 패턴에 배경 하나를 더한다. `cll_initialization()`과 `fit_cll()`을 재사용한다. 초기 전이 평활, 방출확률, EM_MLE와 EM_MPLE의 기본 설정, 60개 λ의 순서, 조기 종료 및 BIC 선택은 기존과 같다. PT37·PTR60·PTE96·PAE69는 MPLE의 행 차분행렬과 그 곱을 같은 순서의 희소행렬로 계산한다. 96상태에서 차분행렬 하나의 조밀한 저장 크기는 약 29.4 GiB다.

23은 모형 하나의 E 단계와 로그우도 계산에 사용하는 최대 R 워커 수다. PT37이 끝나고 PAT61·PTR60·PTE96·PAE69를 각각 23개로 돌리면 최대 92개다. 관리 프로세스 등은 별도이고 순차 계산 단계도 있다. BLAS와 OpenMP의 추가 스레드는 1개로 제한한다.

```bash
bash code/Real_data_analysis/epiatlas_cll/panels.sh status
tail -n 5 -F logs/cll13_PT37.log logs/cll13_PTR60.log logs/cll13_PTE96.log
```

`Ctrl+C`는 로그 보기만 중단한다. 각 결과 폴더에서 `panel.tsv`와 `initialization.rds`를 먼저 확인할 수 있다. 이후 `HMM*.rds`, `lambda_path.tsv`, `CHMM*.rds`, `groups.tsv`, `row_distances.tsv`, `summary.tsv`가 생성된다. `summary.tsv`가 있어야 전체 적합이 완료된 것이다. `stopped`는 해당 모형에 잠금이 없고 설정 키만 남아 있는 미완료 상태를 포함한다.

## PT37·PTR60·PTE96 재시작 및 개별 실행

```bash
bash code/Real_data_analysis/epiatlas_cll/panels.sh start 23
```

원래 입력 및 모델 설정과 일치하면 저장된 HMM과 완료된 λ 결과를 재사용한다. HMM이 한 번도 완료되지 않았으면 HMM의 처음부터, 진행 중이던 λ는 해당 λ의 처음부터 계산한다. 서로 다른 모델의 체크포인트를 섞지 않는다.

개별 조합만 확인하거나 실행하려면 다음과 같이 한다. `init`은 초기화 후 종료하고 `fit`은 포그라운드 실행이므로 접속 종료 시에는 아래처럼 `nohup`을 사용한다.

```bash
bash code/Real_data_analysis/epiatlas_cll/panels.sh init PT37
mkdir -p logs
nohup bash code/Real_data_analysis/epiatlas_cll/panels.sh fit PT37 23 >> logs/cll13_PT37.log 2>&1 </dev/null &
```
