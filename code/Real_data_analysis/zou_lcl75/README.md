# Zou LCL 75명 · 85상태와 100상태 CHMM

저장소 루트에서 아래 한 줄로 전환한다. `switch`가 자체적으로 `nohup`을 사용하므로 SSH를 종료해도 작업은 계속된다.

```bash
bash code/Real_data_analysis/zou_lcl75/run.sh switch
```

1. 기존 CHMMs의 R 환경, 컴파일러, OpenMP 22스레드와 기존 함수 대비 수치 오차를 점검한다. Linux의 Rscript, Rcpp 빌드 환경, Python 3.8 이상, curl, flock, nohup을 사용한다. 추가 파이썬 패키지는 필요 없다.
2. [저자 공개 BigWig](https://public.hoffman2.idre.ucla.edu/ernst/4WSCV/LCL_trackhub/hg19/signal_bigwig/) 225개를 최대 3개씩 받고 원본과 변환 결과의 SHA-256을 각각 검증한다. 이미 검증된 파일은 재사용한다. 두 초기화까지 정상이어야 다음 단계로 넘어간다.
3. 현재 사용자 소유의 `epiatlas_cll/panels.R fit PTE96` 작업과 그 하위 작업만 종료한다. 현재 저장소 및 같은 상위 폴더의 `Clustered-hidden-Markov-models_CLL_FB_a95c295`를 확인한다. PTE96이 이미 종료되었으면 그대로 진행한다. 작업이 둘 이상이거나 잠금의 소유자를 확인할 수 없으면 전환을 중단한다. PTE96에서 이미 저장한 파일은 보존되며, 저장 전의 반복은 유실될 수 있다.
4. 독립된 R 프로세스 두 개를 동시에 실행한다. 각 프로세스의 forward–backward와 로그우도 계산은 염색체별 최대 22스레드다. 두 적합을 합해 최대 44스레드를 사용한다. 나머지 CLL 작업은 계속되며, 순차 계산 중에는 CPU 사용량이 줄어든다.

## 확인과 재개

```bash
bash code/Real_data_analysis/zou_lcl75/run.sh status
tail -F logs/zou_lcl75_switch.log
# 두 적합이 시작된 후
tail -n 10 -F logs/zou_lcl75_M85.log logs/zou_lcl75_M100.log
```

- `check`는 실행 환경만 검사한다. `prepare`는 PTE96을 유지한 채 다운로드와 초기화까지 백그라운드에서 진행한다.
- `switch`를 다시 실행하면 준비 단계에서 검증된 파일과 완료된 작업을 재사용한다. PTE96이 꺼져 있을 때는 `start`도 가능하다. `start`는 다른 작업을 중단하지 않는다.
- 실행 중인 모형과 `summary.tsv`가 완성된 모형은 건너뛴다. 중단된 모형은 완료된 HMM 및 λ를 재사용하고, 진행 중이던 HMM 또는 λ는 마지막으로 저장된 EM 반복에서 이어 간다. ADMM 도중에 중단되면 해당 EM 반복부터 다시 계산한다.
- `run.key`가 다르면 이전 결과를 섞지 않고 중단한다. 준비 완료 메시지와 실제 적합 완료는 구별한다. 각 모형의 `summary.tsv`가 완료 기준이다.

## 관측 자료와 초기값

[Zou, Maciejewski & Ernst (2025)](https://doi.org/10.1038/s42003-025-08179-5)의 LCL 시료 75명에서 H3K27ac, H3K4me1, H3K4me3를 측정한 225개 열을 사용한다. hg19의 chr1–22를 각각 독립 서열로 처리하고, 200 bp 구간 14,405,156개를 모두 학습한다. 두 모형 모두 같은 구간에서 얻은 225개 값을 하나의 관측벡터로 묶는다.

- 공개 신호를 원본 그대로 보관하고, 0/1 입력을 재구성한다. `tracks.tsv`는 저자 모형의 열 순서와 열별 임계값, 원본 및 이진 열의 검증값이다. 임계값은 각 열에서 전체 구간의 평균을 모수로 하는 Poisson 분포의 0.9999 분위수와 1 중 큰 값이다. 해당 값 이상이면 1로 둔다. 공개 BigWig로부터 재구성했으므로 저자가 학습에 사용한 중간 이진 행렬과의 완전 일치를 전제하지 않는다.
- 공개된 NA18856과 NA18858의 H3K4me1 파일은 바이트 단위로 동일하다. 두 열 모두 유지하므로 같은 관측 신호가 두 번 반영된다.
- 한 염색체 안에서 동일한 225차원 양성 패턴이 두 구간 이상 연속된 경우에만, 그 구간 수를 패턴별로 합산한다. 합계가 같으면 `tracks.tsv` 순서의 비트열을 오름차순으로 비교한다. 연속 양성 구간 54,699개에는 921개 패턴이 있다.

| 모형 | 초기 패턴 | 포함한 연속 양성 구간 |
|---|---|---|
| M85 | 배경 1 + 상위 84 | 51,055 / 54,699 (93.34%) |
| M100 | 배경 1 + 상위 99 | 51,465 / 54,699 (94.09%) |

두 모형 모두 첫 상태를 전부 0인 패턴으로 초기화한다. 기존 CLL 방식대로 초기 방출확률은 패턴의 1에 0.90, 0에 0.01을 준다. 선택된 패턴의 모든 출현 위치에서 바로 인접하는 두 구간이 모두 선택된 경우에만 초기 전이 횟수를 센다. 행별 상대도수에 0.98을 곱하고 각 칸에 0.02/M을 더한다. 관측된 전이가 없는 행은 균등분포다. 이 선택은 초기화에만 쓰며, 적합 중 배경 상태나 방출확률을 고정하지 않는다.

## 적합과 결과

기존 `EM_MLE`와 `EM_MPLE`의 반복, group-fused SCAD, λ 순서, 조기 종료, BIC 선택을 사용한다. HMM 최대 1,000회와 허용오차 10⁻⁶, 각 λ의 EM 최대 30회와 허용오차 10⁻⁵, ADMM 최대 100회, 후보 λ 60개다. 각 λ는 동일한 HMM에서 출발한다. 원래 조기 종료 규칙에 따라 60개를 모두 실행하기 전에 끝날 수 있다. 기존 함수 파일은 바꾸지 않는다. 이 실행에만 압축 관측값, 블록 단위 forward–backward, MLE 블록 선형계 풀이 및 PTE96의 희소 차분행렬을 적용한다.

- `data/zou_lcl75/`에 원본 `bigwig/`, 이진 열 `columns/`, 분석 입력 `ready.rds`, 패턴 빈도 `ranked_patterns.tsv`가 생성된다.
- `results/zou_lcl75/M85/`와 `results/zou_lcl75/M100/`에 초기값, `HMM*.rds`, `lambda_*.rds`, `CHMM*.rds`, `summary.tsv`를 구분해 저장한다. `groups.tsv`에는 상태별 군집과 225개 방출확률, `row_distances.tsv`에는 자기전이를 포함한 전이행 전체의 L2 거리와 방출확률 벡터의 L2 거리가 있다.
- `lambda_path.tsv`의 `admitted`는 원래 로그우도 차이 기준 통과 여부다. `summary.tsv`의 `clustered`는 선택된 적합에서 전이행이 묶였다는 뜻이다. `no_fusion`은 양의 λ에서 묶이지 않은 경우이고, `hmm_fallback`은 채택한 λ가 없어 HMM으로 돌아간 경우다.
- `hmm_converged`, `em_converged`와 `admm_unconverged`를 함께 확인한다. 마지막 항목은 선택된 λ에서 잔차 조건을 만족하지 못한 ADMM 갱신 횟수다. `total_admm_unconverged`는 시도한 모든 λ의 합계다. 각 `lambda_XX_iterations.tsv`에 primal·dual 잔차와 두 허용 기준을 남긴다. 미수렴 갱신을 BIC 비교에서 임의로 제외하지 않는다.
