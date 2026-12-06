"""모든 단계가 공유하는 설정 로드, 경로, 시드, 지표 저장 함수.

하는 일: config.toml을 읽어 기준값을 제공하고, 단계별 수치를 results/metrics/*.json에 저장한다.
필요한 이유: 기준값이 스크립트마다 흩어져 있으면 결과의 근거를 추적할 수 없다.
"""
import hashlib
import json
import os
import random
import tomllib
import warnings
from pathlib import Path

warnings.filterwarnings("ignore")

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
FIG = ROOT / "figures"
OUT = ROOT / "results"
METRICS = OUT / "metrics"
# 데이터 폴더는 용량이 커서 환경 변수로 다른 위치를 지정할 수 있다 (기본값: 프로젝트 안 data/)
DATA = Path(os.environ.get("VISIUM_DATA_DIR", ROOT / "data"))
for d in (FIG, OUT, METRICS, DATA):
    d.mkdir(parents=True, exist_ok=True)

with open(ROOT / "config.toml", "rb") as fh:
    CFG = tomllib.load(fh)
SEED = CFG["seed"]["value"]
DPI = CFG["figure"]["dpi"]
DPI_SPATIAL = CFG["figure"]["dpi_spatial"]   # spot 을 점으로 찍는 그림만 낮춤

# 한글 제목 표시. 마이너스 기호가 없는 글꼴이라 DejaVu Sans를 보조 글꼴로 둠
plt.rcParams["font.family"] = ["Malgun Gothic", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False


def set_seed():
    """난수 시드 고정. 같은 입력과 같은 설정이면 같은 결과가 나오게 함."""
    random.seed(SEED)
    np.random.seed(SEED)


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def sha256_text(text):
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def code_fingerprint():
    """**결과를 만드는 코드**의 지문. 재현성 비교 결과가 지금의 코드로 얻은 것임을 확인하는 데 쓴다.

    덮는 범위: config.toml, run_all.py, scripts/common.py, scripts/step*.py.
    즉 `run_all.py` 의 STEPS 가 돌리는 것과 그들이 공유하는 모듈까지.

    `scripts/*.py` 전체를 덮던 것을 2026-12-06 에 여기로 좁힘. validate.py 는 결과를
    읽어 보고만 하므로 고쳐도 결과가 바뀌지 않는데, 지문에 들어 있어서 **미달 항목에
    설명을 한 줄 적을 때마다 V15 가 미실행으로 떨어짐.** 분석 도구(stability_sweep.py)를
    더하는 것도 같다. 재현성과 무관한 변경이 재현성 검사를 깨는 것은 검사가 과하게 넓은
    탓이고, 그 때문에 설명을 적기를 미루게 된다.

    좁힌 만큼 덮지 않는 것: validate.py 와 scripts/ 안의 분석 도구. 이들이 바뀌어도 V15 는
    통과로 남는다. 결과 파일 자체는 여전히 2회 실행으로 바이트 단위 비교한다.
    """
    files = [ROOT / "config.toml", ROOT / "run_all.py", ROOT / "scripts" / "common.py",
             *sorted((ROOT / "scripts").glob("step*.py"))]
    h = hashlib.sha256()
    for f in files:
        h.update(f.name.encode("utf-8"))
        h.update(f.read_bytes().replace(b"\r\n", b"\n"))  # 줄바꿈 방식 차이는 무시한다
    return h.hexdigest()


def _clean(v):
    if isinstance(v, dict):
        return {str(k): _clean(x) for k, x in v.items()}
    if isinstance(v, (list, tuple)):
        return [_clean(x) for x in v]
    if isinstance(v, np.ndarray):
        return [_clean(x) for x in v.tolist()]
    if isinstance(v, (np.bool_, bool)):
        return bool(v)
    if isinstance(v, (np.integer,)):
        return int(v)
    if isinstance(v, (np.floating, float)):
        return float(f"{float(v):.6g}")  # 유효숫자 6자리
    return v


def save_metrics(step, metrics):
    """단계별 수치를 JSON으로 저장. 검증 스크립트와 문서가 이 값을 근거로 쓴다."""
    path = METRICS / f"{step}.json"
    path.write_text(json.dumps(_clean(metrics), ensure_ascii=False, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"지표 저장: {path.relative_to(ROOT)}")


def load_metrics(step):
    return json.loads((METRICS / f"{step}.json").read_text(encoding="utf-8"))


def moran_manual(x, w):
    """Moran's I를 식 그대로 계산한다.

        I = (N / sum_ij w_ij) * sum_ij w_ij (x_i - m)(x_j - m) / sum_i (x_i - m)^2

    squidpy 결과와 맞춰 보는 대조용으로 쓴다. w는 희소행렬이어도 되고 밀집행렬이어도 된다.
    squidpy는 가중치를 행 정규화하므로(각 spot의 이웃 가중치 합이 1) 같은 w를 넣어야
    같은 값이 나온다. 행 정규화된 w는 sum이 N이 되어 앞의 (N / sum) 항이 1이 된다.

    상수 벡터를 넣으면 분모가 0이라 nan이 나온다 — 호출하는 쪽에서 걸러야 한다.
    """
    z = x - x.mean()
    return float((len(x) / w.sum()) * (z @ (w @ z)) / (z @ z))


def mad_bounds(x, k):
    """중앙값 ± k x MAD(정규분포 기준으로 1.4826을 곱해 표준편차 단위로 맞춘 값) 범위."""
    med = float(np.median(x))
    mad = float(np.median(np.abs(x - med))) * 1.4826
    return med - k * mad, med + k * mad
