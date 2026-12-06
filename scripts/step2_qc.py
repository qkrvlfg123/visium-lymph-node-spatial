"""2단계: 품질관리(QC).

하는 일: spot마다 (1) 총 count, (2) 검출 유전자 수, (3) 미토콘드리아 유전자 비율을 계산하고,
        config.toml의 고정 기준에 미달하는 spot과 거의 검출되지 않은 유전자를 제거한다.
필요한 이유: 조직이 얇게 덮였거나 찢어진 자리의 spot은 mRNA가 거의 안 잡혀 숫자가 불안정하다.
            그대로 두면 뒤의 클러스터링에서 "품질이 나쁜 spot끼리" 한 무리가 되어 생물학적 해석을 흐린다.
생물학적 의미: 미토콘드리아 비율이 높으면 세포가 손상돼 세포질 mRNA가 빠져나간 신호일 수 있다.
    단, 공간 데이터에서 count가 낮거나 높은 것은 품질뿐 아니라 "그 자리의 세포 밀도"도 반영하므로
    단일세포 분석보다 느슨한 기준을 쓰고, 조직 위 위치를 같이 보고 판단한다.
"""
from common import CFG, DATA, DPI, DPI_SPATIAL, FIG, plt, save_metrics, set_seed

import numpy as np
import scanpy as sc

set_seed()
Q = CFG["qc"]
MIN_COUNTS, MIN_GENES, MAX_MT, MIN_SPOTS = Q["min_counts"], Q["min_genes"], Q["max_pct_mt"], Q["min_spots_per_gene"]

adata = sc.read_h5ad(DATA / "step1_raw.h5ad")

# 사람 미토콘드리아 유전자는 이름이 "MT-"로 시작한다 (13개)
adata.var["mt"] = adata.var_names.str.startswith("MT-")
sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], inplace=True, percent_top=None, log1p=False)

obs = adata.obs
print("=== QC 지표 분포 (최소 / 1% / 5% / 중앙값 / 95% / 99% / 최대) ===")
quant = {}
for col in ["total_counts", "n_genes_by_counts", "pct_counts_mt"]:
    q = np.percentile(obs[col], [0, 1, 5, 50, 95, 99, 100])
    quant[col] = q
    print(f"{col:20s}", np.round(q, 2))

fail_counts = obs.total_counts < MIN_COUNTS
fail_genes = obs.n_genes_by_counts < MIN_GENES
fail_mt = obs.pct_counts_mt > MAX_MT
obs["qc_pass"] = ~(fail_counts | fail_genes | fail_mt)
print("\n=== 기준별 탈락 spot 수 ===")
print(f"총 count < {MIN_COUNTS}: {int(fail_counts.sum())}")
print(f"유전자 수 < {MIN_GENES}: {int(fail_genes.sum())}")
print(f"미토콘드리아 > {MAX_MT}%: {int(fail_mt.sum())}")
print(f"하나라도 걸린 spot: {int((~obs.qc_pass).sum())} / {adata.n_obs}")

# 그림 2-1: 분포(히스토그램)와 기준선, 두 지표의 산점도
fig, axes = plt.subplots(1, 4, figsize=(20, 4.5))
axes[0].hist(obs.total_counts, bins=80, color="#4c72b0")
axes[0].axvline(MIN_COUNTS, color="red", ls="--")
axes[0].set(title="spot당 총 count", xlabel="total_counts", ylabel="spot 수")
axes[1].hist(obs.n_genes_by_counts, bins=80, color="#55a868")
axes[1].axvline(MIN_GENES, color="red", ls="--")
axes[1].set(title="spot당 검출 유전자 수", xlabel="n_genes_by_counts")
axes[2].hist(obs.pct_counts_mt, bins=80, color="#c44e52")
axes[2].set(title="미토콘드리아 비율(%)", xlabel="pct_counts_mt")
s = axes[3].scatter(obs.total_counts, obs.n_genes_by_counts, c=obs.pct_counts_mt, s=4, cmap="viridis")
axes[3].axvline(MIN_COUNTS, color="red", ls="--")
axes[3].axhline(MIN_GENES, color="red", ls="--")
axes[3].set(title="총 count 대 유전자 수 (색: 미토콘드리아 %)", xlabel="total_counts", ylabel="n_genes_by_counts")
fig.colorbar(s, ax=axes[3])
fig.tight_layout()
fig.savefig(FIG / "02_qc_distributions.png", dpi=DPI)

# 그림 2-2: 같은 지표를 조직 위에 얹어 보기 + 탈락 spot 위치
obs["qc_label"] = np.where(obs.qc_pass, "통과", "탈락")
fig, axes = plt.subplots(1, 4, figsize=(24, 6))
sc.pl.spatial(adata, color="total_counts", ax=axes[0], show=False, title="총 count", cmap="viridis")
sc.pl.spatial(adata, color="n_genes_by_counts", ax=axes[1], show=False, title="검출 유전자 수", cmap="viridis")
sc.pl.spatial(adata, color="pct_counts_mt", ax=axes[2], show=False, title="미토콘드리아 비율(%)", cmap="magma")
sc.pl.spatial(adata, color="qc_label", ax=axes[3], show=False, title="QC 결과", palette={"통과": "#d9d9d9", "탈락": "#e41a1c"})
for ax in axes:
    ax.set_xlabel("")
    ax.set_ylabel("")
fig.tight_layout()
fig.savefig(FIG / "02_qc_spatial.png", dpi=DPI_SPATIAL)

# 거르기
n_spots0, n_genes0 = adata.shape
n_genes_never = int((adata.var.n_cells_by_counts == 0).sum())
adata = adata[adata.obs.qc_pass].copy()
sc.pp.filter_genes(adata, min_cells=MIN_SPOTS)  # scanpy 용어로는 cells지만 여기서는 spot
print("\n=== 거른 뒤 ===")
print(f"spot: {n_spots0} -> {adata.n_obs} ({n_spots0 - adata.n_obs}개 제거)")
print(f"유전자: {n_genes0} -> {adata.n_vars} ({n_genes0 - adata.n_vars}개 제거)")

save_metrics("step2_qc", {
    "thresholds": {"min_counts": MIN_COUNTS, "min_genes": MIN_GENES, "max_pct_mt": MAX_MT, "min_spots_per_gene": MIN_SPOTS},
    "quantiles_0_1_5_50_95_99_100": quant,
    "n_fail_counts": int(fail_counts.sum()),
    "n_fail_genes": int(fail_genes.sum()),
    "n_fail_mt": int(fail_mt.sum()),
    "n_spots_before": n_spots0,
    "n_spots_after": adata.n_obs,
    "removed_frac": (n_spots0 - adata.n_obs) / n_spots0,
    "n_genes_before": n_genes0,
    "n_genes_after": adata.n_vars,
    "n_genes_never_detected": n_genes_never,
    "median_counts_after": float(np.median(adata.obs.total_counts)),
    "median_genes_after": float(np.median(adata.obs.n_genes_by_counts)),
})
del adata.obs["qc_label"]
adata.write(DATA / "step2_qc.h5ad")
