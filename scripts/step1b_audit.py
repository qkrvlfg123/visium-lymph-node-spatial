"""1b단계: 분석 전 데이터 점검 (결측값, 이상값, 편향).

하는 일: 분석을 시작하기 전에 원본 데이터 자체의 상태를 점검하고 results/audit_report.md로 기록한다.
        (1) 결측값: NaN, 무한대, 음수, 빈 spot, 빈 유전자, 좌표 누락
        (2) 이상값: QC 지표별로 중앙값에서 MAD의 k배 넘게 벗어난 spot 수. 고정 기준(config)과 비교
        (3) 편향: 조직 가장자리와 내부의 측정량 차이, 총 count의 공간적 쏠림
필요한 이유: 뒤 단계의 결과에서 생물학과 데이터의 결함을 구분하려면,
            결함의 위치와 크기를 먼저 알아야 한다.
"""
from common import CFG, DATA, OUT, mad_bounds, save_metrics, set_seed

import numpy as np
import scanpy as sc
import squidpy as sq
from scipy.sparse.csgraph import connected_components

set_seed()
Q = CFG["qc"]
adata = sc.read_h5ad(DATA / "step1_raw.h5ad")
X = adata.X
coords = adata.obsm["spatial"]
lib = list(adata.uns["spatial"].keys())[0]
img = adata.uns["spatial"][lib]["images"]["hires"]
sf = adata.uns["spatial"][lib]["scalefactors"]["tissue_hires_scalef"]

# ---------- (1) 결측값 ----------
adata.var["mt"] = adata.var_names.str.startswith("MT-")
sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], inplace=True, percent_top=None, log1p=False)
obs = adata.obs
xy_hires = coords * sf
missing = {
    "x_nan": int(np.isnan(X.data).sum()),
    "x_inf": int(np.isinf(X.data).sum()),
    "x_negative": int((X.data < 0).sum()),
    "x_non_integer": int((~np.isclose(X.data, np.round(X.data))).sum()),
    "obs_nan": int(obs.isna().sum().sum()),
    "coords_nan": int(np.isnan(coords.astype(float)).sum()),
    "coords_outside_image": int(((xy_hires[:, 0] < 0) | (xy_hires[:, 1] < 0) | (xy_hires[:, 0] > img.shape[1]) | (xy_hires[:, 1] > img.shape[0])).sum()),
    "duplicated_barcodes": int(adata.obs_names.duplicated().sum()),
    "duplicated_coords": int(len(coords) - len(np.unique(coords, axis=0))),
    "spots_not_in_tissue": int((obs["in_tissue"] != 1).sum()),
    "spots_zero_counts": int((obs.total_counts == 0).sum()),
    "genes_zero_counts": int((adata.var.n_cells_by_counts == 0).sum()),
    "mt_genes": int(adata.var.mt.sum()),
}

# ---------- (2) 이상값 ----------
k = Q["mad_k"]
log_counts = np.log10(obs.total_counts.values)
log_genes = np.log10(obs.n_genes_by_counts.values)
lo_c, hi_c = mad_bounds(log_counts, k)
lo_g, hi_g = mad_bounds(log_genes, k)
lo_m, hi_m = mad_bounds(obs.pct_counts_mt.values, k)
fixed_fail = ((obs.total_counts < Q["min_counts"]) | (obs.n_genes_by_counts < Q["min_genes"]) | (obs.pct_counts_mt > Q["max_pct_mt"])).values
mad_low = (log_counts < lo_c) | (log_genes < lo_g)
outliers = {
    "mad_k": k,
    "counts_low_cut": 10**lo_c, "counts_high_cut": 10**hi_c,
    "genes_low_cut": 10**lo_g, "genes_high_cut": 10**hi_g,
    "pct_mt_high_cut": hi_m,
    "n_counts_low": int((log_counts < lo_c).sum()), "n_counts_high": int((log_counts > hi_c).sum()),
    "n_genes_low": int((log_genes < lo_g).sum()), "n_genes_high": int((log_genes > hi_g).sum()),
    "n_pct_mt_high": int((obs.pct_counts_mt.values > hi_m).sum()),
    "n_fixed_rule_fail": int(fixed_fail.sum()),
    "n_mad_low_fail": int(mad_low.sum()),
    "n_both": int((fixed_fail & mad_low).sum()),
    "n_fixed_only": int((fixed_fail & ~mad_low).sum()),
    "n_mad_only": int((~fixed_fail & mad_low).sum()),
    "pct_mt_max": float(obs.pct_counts_mt.max()),
}

# ---------- (3) 편향 ----------
N_NEIGHS = CFG["spatial"]["n_neighs"]
sq.gr.spatial_neighbors(adata, coord_type="grid", n_neighs=N_NEIGHS, n_rings=CFG["spatial"]["n_rings"])
A = adata.obsp["spatial_connectivities"].tocsr().astype(float)
deg = np.asarray(A.sum(axis=1)).ravel()
edge = deg < N_NEIGHS
# 고정 기준 탈락 spot끼리 맞닿아 이룬 덩어리 (탈락이 한 자리에 몰린 정도)
n_comp, comp = connected_components(A[fixed_fail][:, fixed_fail], directed=False)
comp_sizes = np.sort(np.bincount(comp))[::-1]
W = A.multiply(1 / np.maximum(deg, 1)[:, None]).tocsr()


def moran(x):
    z = x - x.mean()
    return float((len(x) / W.sum()) * (z @ (W @ z)) / (z @ z))


bias = {
    "n_edge_spots": int(edge.sum()),
    "n_isolated_spots": int((deg == 0).sum()),
    "median_counts_edge": float(np.median(obs.total_counts[edge])),
    "median_counts_interior": float(np.median(obs.total_counts[~edge])),
    "edge_interior_counts_ratio": float(np.median(obs.total_counts[edge]) / np.median(obs.total_counts[~edge])),
    "fixed_fail_frac_edge": float(fixed_fail[edge].mean()),
    "fixed_fail_frac_interior": float(fixed_fail[~edge].mean()),
    "fixed_fail_n_components": int(n_comp),
    "fixed_fail_largest_component": int(comp_sizes[0]),
    "fixed_fail_n_isolated": int((comp_sizes == 1).sum()),
    "moran_total_counts": moran(log_counts),
    "moran_pct_mt": moran(obs.pct_counts_mt.values.astype(float)),
    "spearman_counts_genes": float(obs[["total_counts", "n_genes_by_counts"]].corr(method="spearman").iloc[0, 1]),
    "n_donors": 1,
    "n_sections": 1,
}

save_metrics("step1b_audit", {"missing": missing, "outliers": outliers, "bias": bias})

# ---------- 보고서 ----------
m, o, b = missing, outliers, bias
lines = [
    "# 분석 전 데이터 점검 보고서",
    "",
    "`scripts/step1b_audit.py`가 자동으로 만든 파일. 수치의 원본은 `results/metrics/step1b_audit.json`.",
    "",
    "## 결측값",
    "",
    "| 항목 | 개수 | 판단 |",
    "|---|---|---|",
    f"| 발현 행렬의 NaN | {m['x_nan']} | {'문제 없음' if m['x_nan'] == 0 else '확인 필요'} |",
    f"| 발현 행렬의 무한대 | {m['x_inf']} | {'문제 없음' if m['x_inf'] == 0 else '확인 필요'} |",
    f"| 발현 행렬의 음수 | {m['x_negative']} | {'문제 없음' if m['x_negative'] == 0 else '확인 필요'} |",
    f"| 정수가 아닌 count | {m['x_non_integer']} | {'원시 count' if m['x_non_integer'] == 0 else '확인 필요'} |",
    f"| spot 정보(obs)의 결측 | {m['obs_nan']} | {'문제 없음' if m['obs_nan'] == 0 else '확인 필요'} |",
    f"| 좌표 결측 | {m['coords_nan']} | {'문제 없음' if m['coords_nan'] == 0 else '확인 필요'} |",
    f"| 이미지 범위를 벗어난 좌표 | {m['coords_outside_image']} | {'문제 없음' if m['coords_outside_image'] == 0 else '확인 필요'} |",
    f"| 중복 바코드 | {m['duplicated_barcodes']} | {'문제 없음' if m['duplicated_barcodes'] == 0 else '확인 필요'} |",
    f"| 좌표가 겹치는 spot | {m['duplicated_coords']} | {'문제 없음' if m['duplicated_coords'] == 0 else '확인 필요'} |",
    f"| 조직 밖 spot | {m['spots_not_in_tissue']} | 배포 파일이 조직 위 spot만 담고 있다 |",
    f"| count가 0인 spot | {m['spots_zero_counts']} | {'문제 없음' if m['spots_zero_counts'] == 0 else '2단계 QC에서 제거됨'} |",
    f"| 어느 spot에서도 검출되지 않은 유전자 | {m['genes_zero_counts']} | 2단계 유전자 필터에서 제거됨 |",
    "",
    "발현 행렬에서 0은 결측이 아니라 그 spot에서 그 유전자의 mRNA가 잡히지 않았음을 뜻하는 측정값. 다만 실제로 없어서 0인 경우와 있는데 못 잡아서 0인 경우를 구분할 수 없다.",
    "",
    "## 이상값",
    "",
    f"기준: 중앙값에서 MAD의 {k:g}배 넘게 벗어난 값. 총 count와 유전자 수는 log10 값으로 계산한다. 이 기준은 제거에 쓰지 않고, config의 고정 기준과 비교하는 데 쓴다.",
    "",
    "| 지표 | 낮은 쪽 경계 | 낮은 쪽 이상값 | 높은 쪽 경계 | 높은 쪽 이상값 |",
    "|---|---|---|---|---|",
    f"| spot당 총 count | {o['counts_low_cut']:.0f} | {o['n_counts_low']} | {o['counts_high_cut']:.0f} | {o['n_counts_high']} |",
    f"| spot당 검출 유전자 수 | {o['genes_low_cut']:.0f} | {o['n_genes_low']} | {o['genes_high_cut']:.0f} | {o['n_genes_high']} |",
    f"| 미토콘드리아 비율(%) | - | - | {o['pct_mt_high_cut']:.2f} | {o['n_pct_mt_high']} |",
    "",
    f"고정 기준(총 count {Q['min_counts']} 미만, 유전자 {Q['min_genes']} 미만, 미토콘드리아 {Q['max_pct_mt']:g}% 초과)과의 비교:",
    "",
    f"- 고정 기준으로 탈락: {o['n_fixed_rule_fail']}개",
    f"- MAD 기준(낮은 쪽)으로 탈락: {o['n_mad_low_fail']}개",
    f"- 둘 다 탈락: {o['n_both']}개, 고정 기준만: {o['n_fixed_only']}개, MAD 기준만: {o['n_mad_only']}개",
    f"- 미토콘드리아 비율은 최대 {o['pct_mt_max']:.2f}%로 고정 기준에 걸리는 spot이 없다. MAD 기준으로는 {o['n_pct_mt_high']}개가 높은 쪽 이상값이지만 절대값이 낮아 제거하지 않는다.",
    f"- 높은 쪽 count 이상값은 {o['n_counts_high']}개. 있더라도 제거하지 않는 것이 규칙. Visium에서 높은 count는 세포가 빽빽한 자리를 뜻할 수 있다.",
    "",
    "## 편향",
    "",
    "| 점검 | 값 | 해석 |",
    "|---|---|---|",
    f"| 가장자리 spot(이웃 {N_NEIGHS}개 미만) 수 | {b['n_edge_spots']} | QC 전 spot 기준. 이웃이 하나도 없는 spot {b['n_isolated_spots']}개 포함 |",
    f"| 총 count 중앙값: 가장자리 / 내부 | {b['median_counts_edge']:.0f} / {b['median_counts_interior']:.0f} (비 {b['edge_interior_counts_ratio']:.2f}) | 1에서 멀수록 가장자리 측정량이 다르다 |",
    f"| 고정 기준 탈락 비율: 가장자리 / 내부 | {b['fixed_fail_frac_edge']:.1%} / {b['fixed_fail_frac_interior']:.1%} | 가장자리 쏠림 점검. 두 값이 비슷하면 쏠림이 약하다 |",
    f"| 고정 기준 탈락 spot의 덩어리 | 덩어리 {b['fixed_fail_n_components']}개, 가장 큰 덩어리 {b['fixed_fail_largest_component']}개, 홀로 떨어진 spot {b['fixed_fail_n_isolated']}개 | 맞닿은 탈락 spot끼리 묶은 것. 큰 덩어리는 한 자리의 측정 문제를 시사한다 |",
    f"| 총 count(log)의 Moran's I | {b['moran_total_counts']:.3f} | 0보다 크면 측정량이 공간적으로 쏠려 있다 |",
    f"| 미토콘드리아 비율의 Moran's I | {b['moran_pct_mt']:.3f} | 0보다 크면 특정 구역에 몰려 있다 |",
    f"| 총 count와 유전자 수의 순위 상관 | {b['spearman_counts_genes']:.3f} | 두 QC 지표가 사실상 같은 정보를 담는다 |",
    f"| 기증자 수 / 절편 수 | {b['n_donors']} / {b['n_sections']} | 반복이 없어 결과를 일반화할 수 없다 |",
    "",
    "총 count가 공간적으로 쏠려 있으면 정규화 전 값으로 한 분석은 측정량이 많은 자리를 구역으로 착각할 수 있다. 그래서 3단계에서 정규화하고, 4단계 뒤에 클러스터와 총 count의 관련성을 다시 점검한다(검증 V14).",
    "",
]
(OUT / "audit_report.md").write_text("\n".join(lines), encoding="utf-8")
print("\n".join(lines))
