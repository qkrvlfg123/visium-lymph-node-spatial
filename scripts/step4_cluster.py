"""4단계: 고변이유전자(HVG) -> PCA -> 이웃 그래프 -> Leiden 클러스터링 -> UMAP.

하는 일: 발현 패턴이 비슷한 spot끼리 묶어 무리(클러스터)를 만듦. 이 단계는 좌표를 전혀 쓰지 않음.
필요한 이유: 약 2만 개 유전자를 그대로 비교하면 대부분은 잡음임. 단계마다 정보를 추림.
    HVG  : spot마다 값이 크게 달라지는 유전자 2,000개만 남김 (어디서나 비슷한 유전자는 구분에 도움이 안 됨)
    PCA  : 같이 움직이는 유전자들을 묶어 2,000개 축을 수십 개 축으로 압축함
    이웃 그래프: 각 spot을 발현이 가장 비슷한 spot 15개와 선으로 이음
    Leiden: 그 그래프에서 서로 촘촘히 이어진 덩어리를 찾아 번호를 붙임
    UMAP : 그래프를 2차원 평면에 펼쳐 눈으로 보게 함 (보기용. 클러스터는 UMAP으로 정한 것이 아님)
생물학적 의미: Visium 클러스터는 "세포 유형"이 아니라 "비슷한 세포 조합을 가진 조직 구역"에 가까움.
"""
import warnings
from pathlib import Path

warnings.filterwarnings("ignore")

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from sklearn.metrics import adjusted_rand_score

plt.rcParams["font.family"] = ["Malgun Gothic", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False

ROOT = Path(__file__).resolve().parents[1]
FIG = ROOT / "figures"
DATA = ROOT / "data"
OUT = ROOT / "results"
OUT.mkdir(exist_ok=True)

N_HVG = 2000
N_PCS = 30
N_NEIGHBORS = 15
RESOLUTION = 0.8
SEED = 0

adata = sc.read_h5ad(DATA / "step3_norm.h5ad")

# --- HVG ---
sc.pp.highly_variable_genes(adata, flavor="seurat", n_top_genes=N_HVG)
print(f"HVG: {int(adata.var.highly_variable.sum())} / {adata.n_vars}")
hv = adata.var[adata.var.highly_variable].sort_values("dispersions_norm", ascending=False)
print("변동이 가장 큰 유전자 15개:", list(hv.index[:15]))

# --- PCA (HVG만 사용, 유전자별로 평균 0, 분산 1로 맞춘 뒤) ---
hvg = adata[:, adata.var.highly_variable].copy()
sc.pp.scale(hvg, max_value=10)
sc.tl.pca(hvg, n_comps=50, random_state=SEED)
adata.obsm["X_pca"] = hvg.obsm["X_pca"]
vr = hvg.uns["pca"]["variance_ratio"]
print(f"\nPC 1~{N_PCS}이 설명하는 분산(HVG 기준): {vr[:N_PCS].sum():.1%}, PC 1~50: {vr.sum():.1%}")
print("PC별 분산 비율(앞 10개):", np.round(vr[:10], 4))

# --- 이웃 그래프 -> Leiden -> UMAP ---
sc.pp.neighbors(adata, n_neighbors=N_NEIGHBORS, n_pcs=N_PCS, random_state=SEED)
sc.tl.leiden(adata, resolution=RESOLUTION, random_state=SEED, key_added="cluster", flavor="igraph", n_iterations=-1)
sc.tl.umap(adata, random_state=SEED)
sizes = adata.obs.cluster.value_counts().sort_index()
print(f"\nLeiden(resolution={RESOLUTION}) 클러스터 수: {len(sizes)}")
print(sizes.to_string())

# --- 검증 1: 해상도에 따른 클러스터 수 ---
print("\n=== 검증 1: resolution에 따른 클러스터 수 ===")
for res in [0.3, 0.5, 0.8, 1.0, 1.5]:
    sc.tl.leiden(adata, resolution=res, random_state=SEED, key_added=f"_r{res}", flavor="igraph", n_iterations=-1)
    print(f"resolution {res}: {adata.obs[f'_r{res}'].nunique()}개")

# --- 검증 2: 난수 시드를 바꿔도 같은 결과가 나오는지 (ARI: 1이면 완전 일치, 0이면 우연 수준) ---
print("\n=== 검증 2: 시드 안정성 (기준 시드 0과의 ARI) ===")
aris = []
for s in [1, 2, 3, 4, 5]:
    sc.tl.leiden(adata, resolution=RESOLUTION, random_state=s, key_added="_seed", flavor="igraph", n_iterations=-1)
    ari = adjusted_rand_score(adata.obs.cluster, adata.obs._seed)
    aris.append(ari)
    print(f"seed {s}: ARI {ari:.3f}, 클러스터 {adata.obs._seed.nunique()}개")
print(f"평균 ARI: {np.mean(aris):.3f}")

# --- 검증 3: PC 개수를 바꿨을 때 ---
print("\n=== 검증 3: PC 개수 민감도 (30개 기준과의 ARI) ===")
for n in [15, 20, 40, 50]:
    tmp = adata.copy()
    sc.pp.neighbors(tmp, n_neighbors=N_NEIGHBORS, n_pcs=n, random_state=SEED)
    sc.tl.leiden(tmp, resolution=RESOLUTION, random_state=SEED, key_added="c", flavor="igraph", n_iterations=-1)
    print(f"PC {n}개: ARI {adjusted_rand_score(adata.obs.cluster, tmp.obs.c):.3f}, 클러스터 {tmp.obs.c.nunique()}개")
adata.obs = adata.obs.drop(columns=[c for c in adata.obs.columns if c.startswith("_")])

# --- 클러스터별 대표 유전자 (Wilcoxon 순위합 검정: 한 클러스터 대 나머지 전부) ---
sc.tl.rank_genes_groups(adata, "cluster", method="wilcoxon", pts=True)
rows = []
for c in adata.obs.cluster.cat.categories:
    df = sc.get.rank_genes_groups_df(adata, group=c)
    df = df[(df.pvals_adj < 0.05) & (df.logfoldchanges > 0)].head(15)
    df.insert(0, "cluster", c)
    rows.append(df)
markers = pd.concat(rows)
markers.to_csv(OUT / "cluster_markers.csv", index=False)
print("\n=== 클러스터별 상위 유전자 10개 ===")
for c, df in markers.groupby("cluster", observed=True):
    print(f"[{c}] n={sizes[c]:4d}  " + ", ".join(df.names.head(10)))

# --- 알려진 림프절 표지 유전자의 클러스터별 평균 발현 ---
known = {
    "B세포": ["MS4A1", "CD79A", "CD19", "CR2"],
    "배중심": ["MKI67", "AICDA", "BCL6", "RGS13"],
    "T세포": ["CD3E", "CD3D", "IL7R", "CCR7"],
    "T세포 구역 기질/수지상세포": ["CCL19", "CCL21", "LAMP3"],
    "형질세포": ["JCHAIN", "IGHG1", "MZB1", "XBP1"],
    "대식세포": ["CD68", "C1QA", "LYZ"],
    "혈관/림프관/기질": ["PECAM1", "VWF", "LYVE1", "COL1A1"],
}
flat = [g for gs in known.values() for g in gs if g in adata.var_names]
means = pd.DataFrame(adata[:, flat].X.toarray(), columns=flat, index=adata.obs_names).groupby(adata.obs.cluster, observed=True).mean()
means.round(2).to_csv(OUT / "known_marker_means.csv")
print("\n=== 알려진 표지 유전자의 클러스터별 평균(로그 정규화 값) ===")
print(means.round(2).T.to_string())

# 그림 4-1: PCA 분산(elbow) + UMAP
fig, axes = plt.subplots(1, 3, figsize=(19, 5.5))
axes[0].plot(range(1, 51), vr * 100, "o-", ms=3)
axes[0].axvline(N_PCS, color="red", ls="--")
axes[0].set(title="PC별 설명 분산 (빨간 선: 사용한 30개)", xlabel="주성분 번호", ylabel="설명 분산(%)")
sc.pl.umap(adata, color="cluster", ax=axes[1], show=False, title="UMAP: Leiden 클러스터", legend_loc="on data")
sc.pl.umap(adata, color="total_counts", ax=axes[2], show=False, title="UMAP: 원본 총 count", cmap="viridis")
fig.tight_layout()
fig.savefig(FIG / "04_pca_umap.png", dpi=150)

# 그림 4-2: 알려진 표지 유전자 dotplot
dp = sc.pl.dotplot(adata, {k: [g for g in v if g in adata.var_names] for k, v in known.items()}, groupby="cluster",
                   standard_scale="var", show=False, figsize=(15, 5))
plt.savefig(FIG / "04_marker_dotplot.png", dpi=150, bbox_inches="tight")

adata.write(DATA / "step4_clustered.h5ad")
print("\n저장:", DATA / "step4_clustered.h5ad")
