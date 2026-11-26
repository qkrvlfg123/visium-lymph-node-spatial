"""모든 단계가 공유하는 설정 로드, 경로, 시드, 지표 저장 함수.

하는 일: config.toml을 읽어 기준값을 제공하고, 단계별 수치를 results/metrics/*.json에 저장함.
필요한 이유: 기준값이 스크립트마다 흩어져 있으면 결과의 근거를 추적할 수 없음.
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
# 데이터 폴더는 용량이 커서 환경 변수로 다른 위치를 지정할 수 있음 (기본값: 프로젝트 안 data/)
DATA = Path(os.environ.get("VISIUM_DATA_DIR", ROOT / "data"))
for d in (FIG, OUT, METRICS, DATA):
    d.mkdir(parents=True, exist_ok=True)

with open(ROOT / "config.toml", "rb") as fh:
    CFG = tomllib.load(fh)
SEED = CFG["seed"]["value"]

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
    """설정 파일과 분석 스크립트 전체의 지문. 재현성 비교 결과가 지금의 코드로 얻은 것임을 확인하는 데 씀."""
    files = [ROOT / "config.toml", ROOT / "run_all.py", *sorted((ROOT / "scripts").glob("*.py"))]
    h = hashlib.sha256()
    for f in files:
        h.update(f.name.encode("utf-8"))
        h.update(f.read_bytes().replace(b"\r\n", b"\n"))  # 줄바꿈 방식 차이는 무시함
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
    """단계별 수치를 JSON으로 저장. 검증 스크립트와 문서가 이 값을 근거로 씀."""
    path = METRICS / f"{step}.json"
    path.write_text(json.dumps(_clean(metrics), ensure_ascii=False, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"지표 저장: {path.relative_to(ROOT)}")


def load_metrics(step):
    return json.loads((METRICS / f"{step}.json").read_text(encoding="utf-8"))


def mad_bounds(x, k):
    """중앙값 ± k x MAD(정규분포 기준으로 1.4826을 곱해 표준편차 단위로 맞춘 값) 범위."""
    med = float(np.median(x))
    mad = float(np.median(np.abs(x - med))) * 1.4826
    return med - k * mad, med + k * mad
