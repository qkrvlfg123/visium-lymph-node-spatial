# 사람 림프절 Visium 공간전사체 분석

10x Genomics 공개 데이터 `V1_Human_Lymph_Node`(사람 림프절 절편 1장)로 QC, 정규화, 클러스터링, 공간 시각화, 공간변이유전자(Moran's I) 분석을 수행했다. 목표, 데이터, 규칙, 검증 기준을 먼저 정의하고, 그 기준으로 결과를 자동 판정하는 구조로 만들었다.


**핵심 결과: 좌표를 전혀 쓰지 않고 발현만으로 묶었는데, 옆 spot 이 같은 클러스터일 비율이 51.1% 로 나왔다. 라벨을 무작위로 섞으면 11.6% 다. 조직 구조가 발현에 그대로 남아 있다는 뜻이다.**

| 단계 | 결과 |
|---|---|
| 데이터 | spot 4,035개 × 유전자 36,601개 |
| QC | spot 44개 제거 → 3,991개, 유전자 19,812개 |
| 정규화 | spot 간 총량 10.8배 차이 제거. 상위 10개 유전자의 분산 몫 **90.1% → 0.1%** |
| 클러스터링 | HVG 2,000 → PC 30 → Leiden **10개**. **좌표는 입력에 넣지 않았다** |
| 공간 일관성 | 인접 spot 동일 클러스터 비율 **51.1%** (무작위 섞음 11.6%) |
| 공간변이유전자 | Moran's I > 0.3 인 유전자 **154개**, 최고 **0.75 (IGKC)** |
| Deconvolution | 개념만 정리하고 실행하지 않았다 |

클러스터는 알려진 림프절 구역과 맞는다 — T세포 구역(CD3E·IL7R·CCL19·CCL21, 뭉침 0.67),
형질세포 구역(IGHG1·IGKC·MZB1, 0.55), 림프동(CLEC4M·CD209·LYVE1, 0.38).
**좌표를 안 주고 얻은 묶음이 해부학적 구역과 대응한다는 것이 이 분석의 요점이다.**

### 숫자를 믿을 수 있게 만든 장치

- **Moran's I 를 직접 구현해 대조했다.** squidpy 값과 **소수 여섯째 자리까지 일치**한다. 라이브러리 한 줄을 그대로 믿지 않았다.
- **음성 대조와 순열 검정**을 함께 돌렸다. 공간성이 없는 유전자는 I 가 0 근처에 머문다.
- **인접 비율 51.1% 는 무작위 기준선 11.6% 와 함께 본다.** 기준선 없이는 51.1% 가 높은지 알 수 없다.
- **검증 기준을 먼저 정하고 자동 판정한다** — 필수 13개는 미달 0개, **참고 7개 중 3개는 미달**이다. 미달 항목을 숨기지 않고 `docs/decision_log.md` 와 `SUMMARY.md` 에 한계로 적었다.
- **미달 항목은 기준을 바꾸지 않고 원인을 나눠 쟀다.** Moran's I 순위가 발현량과 얽혀 있다는 미달(V13, 상관 0.57)에서, 상관은 분위 안이 아니라 **분위 사이**에서 생긴다(분위별 I 중앙값 −0.003 → 0.050, 분위 **안**의 상관 중앙값은 0.05). 처음에는 이것을 '검출 바닥 탓'으로 적었으나 **틀렸다**(D26) — 발현량 바닥을 올리면 상관이 사라지지 않고 더 세진다(전체 0.57, 바닥 1.0 에서 0.59, 바닥 2.0 에서 0.73). 상위 목록이 발현량으로 만들어진 것은 아니고(대조군 대비 백분위 중앙 87.2%, 대조군보다 낮은 유전자 0개), 순위가 **거친** 것이다. 발현량을 보정하면 리보솜 38개가 **0개**로 빠지고 원래 상위와 **7개만** 겹친다. **V13 은 통과시킬 수 있는데 그대로 미달로 뒀다** — 주 통계량을 Moran's I 에서 발현량 맞춘 백분위로 바꾸면 상관이 **0.003** 이 되어 통과한다. 그렇게 하지 않았다. 기준을 옮기거나 통계량을 갈아끼워 통과시키는 것은 결과를 바꾸는 것이 아니라 보고를 바꾸는 것이고, Moran's I 는 비교 가능한 표준 통계량이기 때문이다. 미달 3개(V08·V09·V13)는 **그대로**다. 통과시킬 수 있는지 재어 보고 **못 했다**(D26) — V13 은 발현량 바닥을 올리면 상관이 오히려 세지고, V08·V09 는 해상도 7가지를 전수로 재어 두 기준을 함께 넘는 해상도가 **없음**을 확인했다(`scripts/stability_sweep.py`, 해상도 0.6 만 V08 을 넘고 그때도 V09 는 0.688). 기준값을 0.60 으로 내리면 셋 다 통과하지만 하지 않았다.
- **검증 기준이 실제로 걸러내는지도 시험한다** — `validate_selftest.py` 가 기준을 일부러 어긋나게 해 판정이 바뀌는지 확인한다.
- **직접 구현한 식은 함수 단위로도 본다** — `tests/test_stats.py` 가 Moran's I 와 MAD 범위를 손으로 계산한 값과 맞춘다. 데이터 없이 돈다.
- **2회 실행 결과를 비교**해 재현성을 판정한다(V15, `run_all.py --repro`).

## 문서

| 문서 | 내용 |
|---|---|
| [docs/analysis_plan.md](docs/analysis_plan.md) | 목표, 데이터 출처, 변수 정의, 규칙, 검증 기준 |
| [docs/decision_log.md](docs/decision_log.md) | 판단이 들어간 결정과 그 근거 |
| [results/audit_report.md](results/audit_report.md) | 분석 전 점검 결과 (결측값, 이상값, 편향) |
| [results/validation_report.md](results/validation_report.md) | 검증 기준별 판정 결과 |
| [SUMMARY.md](SUMMARY.md) | 결과 한 장 요약 |
| [STORY.md](STORY.md) | 기초 생물학부터 분석 단계까지 풀어 쓴 설명 |
| [docs/qa_notes.md](docs/qa_notes.md) | 주제별 정리 노트 |

## 구조

```
config.toml            결과에 영향을 주는 기준값 전부 (QC 기준, 클러스터 설정, 검증 문턱, 원본 파일 체크섬)
run_all.py             전체 실행과 재현성 비교
validate_selftest.py   검증 기준을 일부러 어긋나게 해 판정이 바뀌는지 확인
tests/test_stats.py    직접 구현한 통계 함수의 유닛 테스트 18개 (데이터 없이 돈다)
scripts/
  common.py            설정 로드, 경로, 시드, 지표 저장
  step1_load.py        데이터 로드, 출처와 무결성 확인
  step1b_audit.py      분석 전 점검 (결측값, 이상값, 편향)
  step2_qc.py          품질관리
  step3_normalize.py   정규화와 로그 변환
  step4_cluster.py     HVG, PCA, Leiden 클러스터링, UMAP, 안정성 점검
  step5_spatial.py     공간 시각화, 공간적 일관성 점검
  step6_moran.py       Moran's I, 직접 계산 대조, 음성 대조, 순열 검정, 발현량 맞춘 대조
  validate.py          검증 기준 판정, 문서 수치와 지표 파일 대조
results/
  metrics/*.json       단계별 수치 (문서와 검증의 근거)
  *.csv                클러스터 라벨, 대표 유전자, Moran's I 전체 결과, 발현량 보정 순위
figures/               그림
```

## 실행

```
uv venv --python 3.12 .venv
uv pip install --python .venv\Scripts\python.exe -r requirements.txt

.venv\Scripts\python.exe run_all.py            # 전체 1회 실행 후 검증
.venv\Scripts\python.exe run_all.py --repro    # 전체 2회 실행해 결과 비교 후 검증
.venv\Scripts\python.exe validate_selftest.py  # 검증 기준이 실제로 걸러내는지 역방향 시험
.venv\Scripts\python.exe tests/test_stats.py   # 유닛 테스트 18개
.venv\Scripts\python.exe tests/test_stats.py --reverse   # 식을 틀리게 바꿔 검사가 잡는지
```

- 데이터는 첫 실행 때 자동으로 내려받는다(약 39MB). 중간 산출물까지 약 2GB가 `data/`에 생긴다.
- `data/`를 다른 위치에 두려면 환경 변수 `VISIUM_DATA_DIR`에 경로를 지정한다.
- 필수 검증 기준이 하나라도 미달이면 `run_all.py`가 종료 코드 1로 끝난다.
- 재현성 기준(V15)은 `--repro`로 실행해야 판정된다. 코드나 설정을 바꾼 뒤에는 이전 비교 결과를 쓰지 않고 "미실행"으로 표시한다.
- 2회 실행 비교는 이 컴퓨터에서 약 25분 걸린다.

## 실행 환경

Windows 11, Python 3.12, scanpy 1.12.6, squidpy 1.8.4. 전체 버전은 `requirements.txt`와 `results/run_manifest.json`에 있다.
