# 사람 림프절 Visium 공간전사체 분석

10x Genomics 공개 데이터 `V1_Human_Lymph_Node`(사람 림프절 절편 1장)로 QC, 정규화, 클러스터링, 공간 시각화, 공간변이유전자(Moran's I) 분석을 수행했다. 목표, 데이터, 규칙, 검증 기준을 먼저 정의하고, 그 기준으로 결과를 자동 판정하는 구조로 만들었다.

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
scripts/
  common.py            설정 로드, 경로, 시드, 지표 저장
  step1_load.py        데이터 로드, 출처와 무결성 확인
  step1b_audit.py      분석 전 점검 (결측값, 이상값, 편향)
  step2_qc.py          품질관리
  step3_normalize.py   정규화와 로그 변환
  step4_cluster.py     HVG, PCA, Leiden 클러스터링, UMAP, 안정성 점검
  step5_spatial.py     공간 시각화, 공간적 일관성 점검
  step6_moran.py       Moran's I, 직접 계산 대조, 음성 대조, 순열 검정
  validate.py          검증 기준 판정, 문서 수치와 지표 파일 대조
results/
  metrics/*.json       단계별 수치 (문서와 검증의 근거)
  *.csv                클러스터 라벨, 대표 유전자, Moran's I 전체 결과
figures/               그림
```

## 실행

```
uv venv --python 3.12 .venv
uv pip install --python .venv\Scripts\python.exe -r requirements.txt

.venv\Scripts\python.exe run_all.py            # 전체 1회 실행 후 검증
.venv\Scripts\python.exe run_all.py --repro    # 전체 2회 실행해 결과 비교 후 검증
.venv\Scripts\python.exe validate_selftest.py  # 검증 기준이 실제로 걸러내는지 역방향 시험
```

- 데이터는 첫 실행 때 자동으로 내려받는다(약 39MB). 중간 산출물까지 약 2GB가 `data/`에 생긴다.
- `data/`를 다른 위치에 두려면 환경 변수 `VISIUM_DATA_DIR`에 경로를 지정한다.
- 필수 검증 기준이 하나라도 미달이면 `run_all.py`가 종료 코드 1로 끝난다.
- 재현성 기준(V15)은 `--repro`로 실행해야 판정된다. 코드나 설정을 바꾼 뒤에는 이전 비교 결과를 쓰지 않고 "미실행"으로 표시한다.
- 2회 실행 비교는 이 컴퓨터에서 약 25분 걸린다.

## 실행 환경

Windows 11, Python 3.12, scanpy 1.12.6, squidpy 1.8.4. 전체 버전은 `requirements.txt`와 `results/run_manifest.json`에 있다.
