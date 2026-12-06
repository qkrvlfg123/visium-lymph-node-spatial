"""5단계: 공간 시각화.

하는 일: 4단계에서 발현만으로 나눈 클러스터를 조직 사진 위 원래 자리에 색으로 칠한다.
필요한 이유: 4단계는 좌표를 전혀 쓰지 않았다. 그런데도 같은 클러스터의 spot이 조직 위에서 모여 있고
    H&E에서 보이는 구조와 겹친다면, 클러스터가 잡음이 아니라 실제 조직 구역이라는 독립적인 근거가 된다.
생물학적 의미: 림프절은 B세포 여포(안쪽에 배중심), T세포 구역, 형질세포가 모이는 수질, 림프동으로 구획돼 있다.
    클러스터에 붙인 이름은 대표 유전자를 보고 붙인 "추정"이며, 병리 판독으로 확인한 것이 아님.
"""
from common import CFG, DATA, DPI, DPI_SPATIAL, FIG, SEED, plt, save_metrics, set_seed

import numpy as np
import scanpy as sc
import squidpy as sq

set_seed()
adata = sc.read_h5ad(DATA / "step4_clustered.h5ad")
cats = list(adata.obs.cluster.cat.categories)

# 추정 이름은 config.toml에서 가져온다. 클러스터 구성이 config와 다르면 번호만 쓴다
LABELS = CFG["cluster_labels"]
labels_applied = set(cats) == set(LABELS)
if not labels_applied:
    print("경고: 클러스터 구성이 config의 이름표와 달라 번호만 사용한다")
    LABELS = {c: c for c in cats}
adata.obs["region"] = adata.obs.cluster.map(LABELS).astype("category")
adata.obs["region"] = adata.obs.region.cat.reorder_categories([LABELS[c] for c in cats])
adata.uns["region_colors"] = adata.uns["cluster_colors"]

# --- 점검: 클러스터의 공간적 뭉침 ---
# 각 spot의 바로 옆 spot(벌집 격자에서 맞닿은 spot) 중 같은 클러스터인 비율을 세고,
# 클러스터 라벨을 무작위로 섞었을 때의 비율과 비교한다.
N_NEIGHS = CFG["spatial"]["n_neighs"]
sq.gr.spatial_neighbors(adata, coord_type="grid", n_neighs=N_NEIGHS, n_rings=CFG["spatial"]["n_rings"])
A = adata.obsp["spatial_connectivities"].tocsr()
lab = adata.obs.cluster.cat.codes.values
rows, cols = A.nonzero()


def same_frac(labels):
    return float((labels[rows] == labels[cols]).mean())


obs_frac = same_frac(lab)
rng = np.random.default_rng(SEED)
null = np.array([same_frac(rng.permutation(lab)) for _ in range(CFG["spatial"]["n_label_perms"])])
per_cluster, expected = {}, {}
print(f"공간 이웃 수: 평균 {A.sum(1).mean():.2f}개 (벌집 격자라 최대 {N_NEIGHS})")
print("\n=== 점검: 옆 spot이 같은 클러스터일 비율 ===")
print(f"실제: {obs_frac:.3f}")
print(f"라벨을 섞었을 때({len(null)}회): 평균 {null.mean():.3f}, 최대 {null.max():.3f}")
for i, c in enumerate(cats):
    m = lab[rows] == i
    per_cluster[c] = float((lab[cols][m] == i).mean())
    expected[c] = float((lab == i).mean())
    print(f"  [{LABELS[c]}] {per_cluster[c]:.2f} (무작위 기대 {expected[c]:.2f})")

# 그림 5-1: H&E / 클러스터 지도 / UMAP (같은 색)
fig, axes = plt.subplots(1, 3, figsize=(24, 7.5))
sc.pl.spatial(adata, color=None, ax=axes[0], show=False, title="H&E 조직 사진", alpha=0)
sc.pl.spatial(adata, color="region", ax=axes[1], show=False, title="조직 위 클러스터", legend_loc=None, size=1.3)
sc.pl.umap(adata, color="region", ax=axes[2], show=False, title="UMAP (같은 색)")
for ax in axes[:2]:
    ax.set_xlabel("")
    ax.set_ylabel("")
fig.tight_layout()
fig.savefig(FIG / "05_spatial_clusters.png", dpi=DPI_SPATIAL)

# 그림 5-2: 구역별 대표 유전자를 조직 위에
genes = ["MS4A1", "CR2", "RGS13", "CD3E", "CCL19", "IGHG1", "LYVE1", "ISG15"]
titles = ["MS4A1 (B세포)", "CR2 (여포/여포수지상세포)", "RGS13 (배중심)", "CD3E (T세포)",
          "CCL19 (T세포 구역 기질)", "IGHG1 (형질세포 항체)", "LYVE1 (림프동)", "ISG15 (인터페론 반응)"]
fig, axes = plt.subplots(2, 4, figsize=(24, 12))
for ax, g, t in zip(axes.ravel(), genes, titles):
    sc.pl.spatial(adata, color=g, ax=ax, show=False, title=t, cmap="magma", size=1.3)
    ax.set_xlabel("")
    ax.set_ylabel("")
fig.tight_layout()
fig.savefig(FIG / "05_marker_genes_spatial.png", dpi=DPI_SPATIAL)

save_metrics("step5_spatial", {
    "labels_applied": labels_applied,
    "mean_spatial_neighbors": float(A.sum(1).mean()),
    "same_cluster_neighbor_frac": obs_frac,
    "null_mean": float(null.mean()),
    "null_max": float(null.max()),
    "n_label_perms": int(len(null)),
    "per_cluster_same_frac": per_cluster,
    "per_cluster_expected": expected,
})
adata.write(DATA / "step5_spatial.h5ad")
