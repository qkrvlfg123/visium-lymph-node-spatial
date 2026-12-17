#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""미달 두 개(V08·V09)를 기준값을 바꾸지 않고 통과시킬 수 있는지 재는 스크립트.

묻는 것
-------
V08(시드 안정성)과 V09(PC 개수 민감도)는 "설정을 바꾸면 결과가 유지되는가"를 ARI 0.80
으로 봅니다. 기준 설정(해상도 0.8, 클러스터 10개)에서 둘 다 미달. 해상도를 바꿔
**데이터가 받쳐 주는 입도**를 고르면 통과하는지 봅니다. 기준값 0.80 은 건드리지 않습니다.

답(2026-12-06, 해상도 7가지)
---------------------------
**통과시킬 수 없습니다.** 두 기준을 함께 넘는 해상도가 없습니다. 해상도 0.6(8개)만 V08 을 넘고
(0.827), 그때도 V09 는 0.688 로 미달. "거칠게 자르면 안정해진다"도 사실이 아님 —
해상도 0.2(4개)에서 V08 은 0.759, V09 는 0.461 로 오히려 더 나쁨.

그래서 해상도를 바꾸지 않습니다. 해상도 0.6 으로 옮기면 V08 은 녹색이 되지만, 0.6 을
고를 독립적인 이유가 없습니다. 기준값인 0.8 은 scanpy 의 통상값이고, 그때의 10개가 알려진
표지 유전자와 맞습니다(V07: B세포·배중심·T세포·형질세포 묶음이 서로 다른 클러스터).
검사를 통과시키려고 분석 설정을 옮기는 것은 기준값을 내리는 것과 같습니다.

실행
  python scripts/stability_sweep.py            # 저장된 결과를 읽어 표로 보여 줌
  python scripts/stability_sweep.py --run      # 다시 측정 (오래 걸림. scanpy 필요)
"""
from __future__ import annotations

import argparse
import io
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
STORE = ROOT / "results" / "stability_sweep.json"

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")


def measure():
    """해상도마다 V08·V09 를 다시 잼. 원본 데이터와 scanpy 가 있어야 함."""
    import os
    import warnings
    warnings.filterwarnings("ignore")
    sys.path.insert(0, str(ROOT / "scripts"))
    import numpy as np
    import scanpy as sc
    from sklearn.metrics import adjusted_rand_score as ari
    from common import CFG, DATA, SEED

    C, S = CFG["cluster"], CFG["sensitivity"]
    V = CFG["validation"]
    SEEDS, PCS = S["seeds"], S["n_pcs"]

    ad0 = sc.read_h5ad(DATA / "step3_norm.h5ad")
    sc.pp.highly_variable_genes(ad0, flavor="seurat", n_top_genes=C["n_hvg"])
    hv = ad0[:, ad0.var.highly_variable].copy()
    sc.pp.scale(hv, max_value=C["scale_max_value"])
    sc.tl.pca(hv, n_comps=C["n_pcs_computed"], random_state=SEED)
    ad0.obsm["X_pca"] = hv.obsm["X_pca"]

    def leiden(ad, res, seed, key):
        sc.tl.leiden(ad, resolution=res, random_state=seed, key_added=key,
                     flavor="igraph", n_iterations=-1)

    rows = []
    for res in [0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1.0]:
        ad = ad0.copy()
        sc.pp.neighbors(ad, n_neighbors=C["n_neighbors"], n_pcs=C["n_pcs"],
                        random_state=SEED)
        leiden(ad, res, SEED, "ref")
        ref = ad.obs.ref.values
        sa = []
        for s in SEEDS:
            leiden(ad, res, s, "_t")
            sa.append(float(ari(ref, ad.obs._t.values)))
        pa, pk = [], []
        for n in PCS:
            t = ad0.copy()
            sc.pp.neighbors(t, n_neighbors=C["n_neighbors"], n_pcs=n, random_state=SEED)
            leiden(t, res, SEED, "c")
            pa.append(float(ari(ref, t.obs.c.values)))
            pk.append(int(t.obs.c.nunique()))
        rows.append({"resolution": res, "k": int(ad.obs.ref.nunique()),
                     "seed_ari_mean": round(float(np.mean(sa)), 6),
                     "pcs_ari_min": round(float(min(pa)), 6),
                     "pcs_k": pk,
                     "V08": bool(np.mean(sa) >= V["min_seed_ari_mean"]),
                     "V09": bool(min(pa) >= V["min_pcs_ari_min"])})
    STORE.write_text(json.dumps(rows, ensure_ascii=False, indent=2) + "\n",
                     encoding="utf-8")
    return rows


def main() -> int:
    ap = argparse.ArgumentParser(description="해상도별 V08·V09 안정성")
    ap.add_argument("--run", action="store_true", help="다시 측정 (scanpy·원본 필요)")
    a = ap.parse_args()

    if a.run:
        rows = measure()
    elif STORE.exists():
        rows = json.loads(STORE.read_text(encoding="utf-8"))
    else:
        print(f"저장된 결과가 없습니다: {STORE}")
        print("python scripts/stability_sweep.py --run 으로 측정할 것")
        return 1

    import tomllib
    with open(ROOT / "config.toml", "rb") as fh:
        V = tomllib.load(fh)["validation"]
    t8, t9 = V["min_seed_ari_mean"], V["min_pcs_ari_min"]
    print(f"기준(바꾸지 않음) — V08 평균 ARI >= {t8} · V09 최소 ARI >= {t9}")
    print()
    print(f"{'해상도':>6} {'클러스터':>8} {'V08 평균':>9} {'':>4} {'V09 최소':>9} {'':>4} {'PC별 클러스터 수':>18}")
    print("-" * 70)
    for r in rows:
        print(f"{r['resolution']:>6} {r['k']:>8} {r['seed_ari_mean']:>9.3f} "
              f"{'통과' if r['V08'] else '미달':>4} {r['pcs_ari_min']:>9.3f} "
              f"{'통과' if r['V09'] else '미달':>4} {str(r['pcs_k']):>18}")
    both = [r["resolution"] for r in rows if r["V08"] and r["V09"]]
    only8 = [r["resolution"] for r in rows if r["V08"] and not r["V09"]]
    print()
    print(f"두 기준을 함께 넘는 해상도: {both or '없음'}")
    print(f"V08 만 넘는 해상도: {only8 or '없음'}")
    print()
    if both:
        print("FAIL  이 문서는 '통과시킬 수 없다'로 적혀 있습니다. 결과가 달라졌으면 문서를 고칠 것.")
        return 1
    print("문서의 결론과 일치 — 기준값을 바꾸지 않고 두 기준을 함께 넘길 방법을 찾지 못했습니다.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
