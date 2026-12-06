"""4단계: 고변이유전자(HVG) -> PCA -> 이웃 그래프 -> Leiden 클러스터링 -> UMAP.

하는 일: 발현 패턴이 비슷한 spot끼리 묶어 무리(클러스터)를 만든다. 이 단계는 좌표를 전혀 쓰지 않는다.
필요한 이유: 약 2만 개 유전자를 그대로 비교하면 대부분은 잡음에 가깝다. 단계마다 정보를 추린다.
    HVG  : spot마다 값이 크게 달라지는 유전자만 남긴다 (어디서나 비슷한 유전자는 구분에 도움이 안 됨)
    PCA  : 같이 움직이는 유전자들을 묶어 수십 개 축으로 압축한다
    이웃 그래프: 각 spot을 발현이 가장 비슷한 spot들과 선으로 잇는다
    Leiden: 그 그래프에서 서로 촘촘히 이어진 덩어리를 찾아 번호를 붙인다
    UMAP : 그래프를 2차원 평면에 펼쳐 눈으로 보게 함 (보기용. 클러스터는 UMAP으로 정한 것이 아님)
생물학적 의미: Visium 클러스터는 "세포 유형"이 아니라 "비슷한 세포 조합을 가진 조직 구역"에 가까움.
점검: 설정(해상도, 시드, PC 개수)을 바꿨을 때의 안정성, 클러스터와 측정량(총 count)의 관련성.
"""
from common import CFG, DATA, DPI, FIG, OUT, SEED, plt, save_metrics, set_seed, sha256_text

import numpy as np
import pandas as pd
import scanpy as sc
from sklearn.metrics import adjusted_rand_score

set_seed()
C, S = CFG["cluster"], CFG["sensitivity"]
N_HVG, N_PCS, N_NEIGHBORS, RESOLUTION = C["n_hvg"], C["n_pcs"], C["n_neighbors"], C["resolution"]
N_COMPS, SCALE_MAX, N_TOP = C["n_pcs_computed"], C["scale_max_value"], C["n_top_markers"]
ALPHA = CFG["stats"]["alpha"]


def leiden(ad, resolution, seed, key):
    sc.tl.leiden(ad, resolution=resolution, random_state=seed, key_added=key, flavor="igraph", n_iterations=-1)


adata = sc.read_h5ad(DATA / "step3_norm.h5ad")

# --- HVG ---
sc.pp.highly_variable_genes(adata, flavor="seurat", n_top_genes=N_HVG)
hv = adata.var[adata.var.highly_variable].sort_values("dispersions_norm", ascending=False)
print(f"HVG: {int(adata.var.highly_variable.sum())} / {adata.n_vars}")

# --- PCA (HVG만 사용, 유전자별로 평균 0, 분산 1로 맞춘 뒤) ---
hvg = adata[:, adata.var.highly_variable].copy()
sc.pp.scale(hvg, max_value=SCALE_MAX)
sc.tl.pca(hvg, n_comps=N_COMPS, random_state=SEED)
adata.obsm["X_pca"] = hvg.obsm["X_pca"]
vr = hvg.uns["pca"]["variance_ratio"]
print(f"PC 1~{N_PCS}이 설명하는 분산(HVG 기준): {vr[:N_PCS].sum():.1%}")

# --- 이웃 그래프 -> Leiden -> UMAP ---
sc.pp.neighbors(adata, n_neighbors=N_NEIGHBORS, n_pcs=N_PCS, random_state=SEED)
leiden(adata, RESOLUTION, SEED, "cluster")
sc.tl.umap(adata, random_state=SEED)
sizes = adata.obs.cluster.value_counts().sort_index()
print(f"\nLeiden(resolution={RESOLUTION}) 클러스터 수: {len(sizes)}")
print(sizes.to_string())

# --- 점검 1: 해상도에 따른 클러스터 수 ---
print("\n=== 점검 1: resolution에 따른 클러스터 수 ===")
res_counts = {}
for res in S["resolutions"]:
    leiden(adata, res, SEED, "_tmp")
    res_counts[str(res)] = int(adata.obs["_tmp"].nunique())
    print(f"resolution {res}: {res_counts[str(res)]}개")

# --- 점검 2: 난수 시드 안정성 (ARI: 1이면 완전 일치, 0이면 우연 수준) ---
print("\n=== 점검 2: 시드 안정성 (기준 시드와의 ARI) ===")
seed_ari, seed_k = {}, {}
for s in S["seeds"]:
    leiden(adata, RESOLUTION, s, "_tmp")
    seed_ari[str(s)] = float(adjusted_rand_score(adata.obs.cluster, adata.obs["_tmp"]))
    seed_k[str(s)] = int(adata.obs["_tmp"].nunique())
    print(f"seed {s}: ARI {seed_ari[str(s)]:.3f}, 클러스터 {seed_k[str(s)]}개")

# --- 점검 3: PC 개수 민감도 ---
print(f"\n=== 점검 3: PC 개수 민감도 ({N_PCS}개 기준과의 ARI) ===")
pcs_ari, pcs_k = {}, {}
for n in S["n_pcs"]:
    tmp = adata.copy()
    sc.pp.neighbors(tmp, n_neighbors=N_NEIGHBORS, n_pcs=n, random_state=SEED)
    leiden(tmp, RESOLUTION, SEED, "c")
    pcs_ari[str(n)] = float(adjusted_rand_score(adata.obs.cluster, tmp.obs.c))
    pcs_k[str(n)] = int(tmp.obs.c.nunique())
    print(f"PC {n}개: ARI {pcs_ari[str(n)]:.3f}, 클러스터 {pcs_k[str(n)]}개")
adata.obs = adata.obs.drop(columns=["_tmp"])

# --- 점검 4: 클러스터와 측정량의 관련성 (깊이 편향) ---
# 정규화했는데도 클러스터가 총 count로 갈린다면, 클러스터에 측정량 차이가 섞여 있다는 뜻.
logc = np.log10(adata.obs.total_counts.values)
grp = adata.obs.cluster.values
ss_total = float(((logc - logc.mean()) ** 2).sum())
ss_between = float(sum((grp == c).sum() * (logc[grp == c].mean() - logc.mean()) ** 2 for c in sizes.index))
eta2 = ss_between / ss_total
pc1_corr = float(np.corrcoef(adata.obsm["X_pca"][:, 0], logc)[0, 1])
by_cluster = adata.obs.groupby("cluster", observed=True).agg(median_counts=("total_counts", "median"), median_pct_mt=("pct_counts_mt", "median"))
print("\n=== 점검 4: 클러스터와 측정량 ===")
print(f"클러스터가 설명하는 log 총 count 분산 비율(eta^2): {eta2:.3f}")
print(f"PC1과 log 총 count의 상관계수: {pc1_corr:.3f}")
print(by_cluster.round(2).to_string())

# --- 클러스터별 대표 유전자 (Wilcoxon 순위합 검정: 한 클러스터 대 나머지 전부) ---
sc.tl.rank_genes_groups(adata, "cluster", method="wilcoxon", pts=True)
rows = []
for c in adata.obs.cluster.cat.categories:
    df = sc.get.rank_genes_groups_df(adata, group=c)
    df = df[(df.pvals_adj < ALPHA) & (df.logfoldchanges > 0)].head(N_TOP)
    df.insert(0, "cluster", c)
    rows.append(df)
markers = pd.concat(rows)
markers.to_csv(OUT / "cluster_markers.csv", index=False)
top_markers = {c: list(df.names) for c, df in markers.groupby("cluster", observed=True)}  # 클러스터별 상위 N_TOP개
print("\n=== 클러스터별 상위 유전자 10개 ===")
for c, names in top_markers.items():
    print(f"[{c}] n={sizes[c]:4d}  " + ", ".join(names[:10]))

# --- 알려진 림프절 표지 유전자의 클러스터별 평균 발현 ---
known = {k: [g for g in v if g in adata.var_names] for k, v in CFG["markers"].items()}
flat = [g for gs in known.values() for g in gs]
means = pd.DataFrame(adata[:, flat].X.toarray(), columns=flat, index=adata.obs_names).groupby(adata.obs.cluster, observed=True).mean()
means.round(3).to_csv(OUT / "known_marker_means.csv")
# 묶음별로 평균이 가장 높은 클러스터 (유전자별로 클러스터 간 표준화한 뒤 묶음 평균)
z = (means - means.mean()) / means.std()
set_top = {k: str(z[v].mean(axis=1).idxmax()) for k, v in known.items()}
print("\n=== 표지 유전자 묶음별 최고 클러스터 ===")
for k, c in set_top.items():
    print(f"{k}: {c}")

# 그림 4-1: PCA 분산(elbow) + UMAP
fig, axes = plt.subplots(1, 3, figsize=(19, 5.5))
axes[0].plot(range(1, N_COMPS + 1), vr * 100, "o-", ms=3)
axes[0].axvline(N_PCS, color="red", ls="--")
axes[0].set(title=f"PC별 설명 분산 (빨간 선: 사용한 {N_PCS}개)", xlabel="주성분 번호", ylabel="설명 분산(%)")
sc.pl.umap(adata, color="cluster", ax=axes[1], show=False, title="UMAP: Leiden 클러스터", legend_loc="on data")
sc.pl.umap(adata, color="total_counts", ax=axes[2], show=False, title="UMAP: 원본 총 count", cmap="viridis")
fig.tight_layout()
fig.savefig(FIG / "04_pca_umap.png", dpi=DPI)

# 그림 4-2: 알려진 표지 유전자 dotplot
sc.pl.dotplot(adata, known, groupby="cluster", standard_scale="var", show=False, figsize=(15, 5))
plt.savefig(FIG / "04_marker_dotplot.png", dpi=DPI, bbox_inches="tight")

labels = adata.obs.cluster.astype(str)
labels.to_csv(OUT / "cluster_labels.csv", header=["cluster"], index_label="barcode")
save_metrics("step4_cluster", {
    "params": {"n_hvg": N_HVG, "n_pcs": N_PCS, "n_neighbors": N_NEIGHBORS, "resolution": RESOLUTION, "seed": SEED, "n_top_markers": N_TOP},
    "n_hvg": int(adata.var.highly_variable.sum()),
    "top_hvg": list(hv.index[:15]),
    "pca_var_ratio": vr,
    "pca_var_cum_used": float(vr[:N_PCS].sum()),
    "n_clusters": int(len(sizes)),
    "cluster_sizes": {str(k): int(v) for k, v in sizes.items()},
    "resolution_n_clusters": res_counts,
    "seed_ari": seed_ari,
    "seed_ari_mean": float(np.mean(list(seed_ari.values()))),
    "seed_ari_min": float(np.min(list(seed_ari.values()))),
    "seed_n_clusters": seed_k,
    "pcs_ari": pcs_ari,
    "pcs_ari_min": float(np.min(list(pcs_ari.values()))),
    "pcs_n_clusters": pcs_k,
    "depth_eta2_by_cluster": eta2,
    "pc1_logcounts_corr": pc1_corr,
    "median_counts_by_cluster": {str(k): float(v) for k, v in by_cluster.median_counts.items()},
    "median_pct_mt_by_cluster": {str(k): float(v) for k, v in by_cluster.median_pct_mt.items()},
    "top_markers": top_markers,
    "marker_set_top_cluster": set_top,
    "ms4a1_mean_by_cluster": {str(k): float(v) for k, v in means["MS4A1"].items()},
    "cluster_labels_sha256": sha256_text(",".join(labels.values)),
})
adata.write(DATA / "step4_clustered.h5ad")
