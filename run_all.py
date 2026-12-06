"""전체 실행: 1단계부터 검증까지 한 번에 돌린다.

사용법:
    python run_all.py            전체 1회 실행 후 검증
    python run_all.py --repro    전체 2회 실행해 두 결과를 비교한 뒤 검증 (재현성, V15)

규칙: 어느 단계든 실패하면 즉시 멈춘다. 실행 환경과 설정 파일의 지문은 results/run_manifest.json에 기록한다.
"""
import hashlib
import json
import os
import platform
import shutil
import subprocess
import sys
import tempfile
from datetime import datetime
from importlib.metadata import version
from pathlib import Path

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "results"
sys.path.insert(0, str(ROOT / "scripts"))
from common import code_fingerprint  # noqa: E402
STEPS = ["step1_load", "step1b_audit", "step2_qc", "step3_normalize", "step4_cluster", "step5_spatial", "step6_moran"]
PACKAGES = ["scanpy", "squidpy", "anndata", "leidenalg", "igraph", "scikit-learn", "numpy", "scipy", "pandas", "matplotlib"]
# 실행마다 값이 달라질 수 있는 항목 없이, 분석 결과만 담긴 지표 파일
METRIC_FILES = [f"{s}.json" for s in STEPS]


def run_steps():
    env = dict(os.environ, PYTHONIOENCODING="utf-8", PYTHONHASHSEED="0")
    for step in STEPS:
        print(f"\n########## {step} ##########", flush=True)
        r = subprocess.run([sys.executable, str(ROOT / "scripts" / f"{step}.py")], cwd=ROOT, env=env)
        if r.returncode != 0:
            sys.exit(f"{step} 실패 (종료 코드 {r.returncode}). 이후 단계를 실행하지 않는다.")


def snapshot(dst):
    dst.mkdir(parents=True, exist_ok=True)
    for name in ["cluster_labels.csv", "moran_all_genes.csv"]:
        shutil.copy(OUT / name, dst / name)
    for name in METRIC_FILES:
        shutil.copy(OUT / "metrics" / name, dst / name)


def flatten(d, prefix=""):
    out = {}
    for k, v in d.items():
        key = f"{prefix}{k}"
        if isinstance(v, dict):
            out.update(flatten(v, key + "."))
        else:
            out[key] = v
    return out


def compare(first):
    import pandas as pd

    lab1 = pd.read_csv(first / "cluster_labels.csv", index_col=0)
    lab2 = pd.read_csv(OUT / "cluster_labels.csv", index_col=0)
    mo1 = pd.read_csv(first / "moran_all_genes.csv", index_col=0)
    mo2 = pd.read_csv(OUT / "moran_all_genes.csv", index_col=0)
    diffs = []
    for name in METRIC_FILES:
        a = flatten(json.loads((first / name).read_text(encoding="utf-8")))
        b = flatten(json.loads((OUT / "metrics" / name).read_text(encoding="utf-8")))
        diffs += [f"{name}:{k}" for k in sorted(set(a) | set(b)) if a.get(k) != b.get(k)]
    m4 = json.loads((OUT / "metrics" / "step4_cluster.json").read_text(encoding="utf-8"))
    m6 = json.loads((OUT / "metrics" / "step6_moran.json").read_text(encoding="utf-8"))
    result = {
        "n_runs": 2,
        # 이 비교의 대상인 코드와 결과의 지문을 남긴다. 검증(V15)이 지금의 코드·결과와 대조한다
        "code_fingerprint": code_fingerprint(),
        "cluster_labels_sha256": m4["cluster_labels_sha256"],
        "moran_I_sha256": m6["moran_I_sha256"],
        "cluster_labels_identical": bool(lab1.index.equals(lab2.index) and (lab1.cluster.astype(str).values == lab2.cluster.astype(str).values).all()),
        "moran_gene_order_identical": bool(list(mo1.index) == list(mo2.index)),
        "moran_max_abs_diff": float((mo1.I - mo2.I.reindex(mo1.index)).abs().max()),
        "n_metric_diffs": len(diffs),
        "metric_diffs": diffs[:50],
    }
    (OUT / "reproducibility.json").write_text(json.dumps(result, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print("\n=== 재현성 비교 ===")
    print(json.dumps(result, ensure_ascii=False, indent=2))


def write_manifest(repro):
    manifest = {
        "finished_at": datetime.now().isoformat(timespec="seconds"),
        "mode": "2회 실행 비교" if repro else "1회 실행",
        "python": platform.python_version(),
        "platform": platform.platform(),
        "packages": {p: version(p) for p in PACKAGES},
        "config_sha256": hashlib.sha256((ROOT / "config.toml").read_bytes().replace(b"\r\n", b"\n")).hexdigest(),
        "code_fingerprint": code_fingerprint(),
        "steps": STEPS,
    }
    (OUT / "run_manifest.json").write_text(json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    repro = "--repro" in sys.argv
    run_steps()
    if repro:
        with tempfile.TemporaryDirectory() as tmp:
            first = Path(tmp) / "run1"
            snapshot(first)
            print("\n########## 2회차 실행 (재현성 확인) ##########", flush=True)
            run_steps()
            compare(first)
    write_manifest(repro)
    print("\n########## 검증 ##########", flush=True)
    r = subprocess.run([sys.executable, str(ROOT / "scripts" / "validate.py")], cwd=ROOT, env=dict(os.environ, PYTHONIOENCODING="utf-8"))
    sys.exit(r.returncode)
