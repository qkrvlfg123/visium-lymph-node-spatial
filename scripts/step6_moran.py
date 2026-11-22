"""6단계: 공간변이유전자(SVG) 찾기 - Moran's I.

하는 일: 유전자마다 "옆 spot끼리 발현이 비슷한 정도"를 숫자 하나(Moran's I)로 잼.
    I가 1에 가까우면 높은 곳은 높은 곳끼리, 낮은 곳은 낮은 곳끼리 뭉쳐 있음(공간 패턴 있음).
    I가 0 근처면 위치와 무관하게 흩어져 있음. 음수면 바둑판처럼 엇갈림(실제로는 드묾).
필요한 이유: 4단계의 HVG는 "spot마다 값이 얼마나 다른지"만 봄. 좌표를 섞어도 HVG는 그대로임.
    Moran's I는 좌표를 써야만 계산되므로, 위치 정보가 있는 공간전사체에서만 할 수 있는 분석임.
생물학적 의미: 공간적으로 뭉쳐 발현하는 유전자는 조직 구조(여포, 혈관, 림프동 등)나
    국소 신호(케모카인 등)를 반영함. 클러스터를 미리 정하지 않고도 찾을 수 있음.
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
import squidpy as sq

plt.rcParams["font.family"] = ["Malgun Gothic", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False

ROOT = Path(__file__).resolve().parents[1]
FIG = ROOT / "figures"
DATA = ROOT / "data"
OUT = ROOT / "results"

adata = sc.read_h5ad(DATA / "step5_spatial.h5ad")

# 공간 이웃 그래프: 벌집 격자에서 바로 맞닿은 spot(최대 6개)을 이웃으로 봄.
# (4단계의 이웃 그래프는 "발현이 비슷한 spot", 여기는 "위치가 가까운 spot". 서로 다른 그래프임)
sq.gr.spatial_neighbors(adata, coord_type="grid", n_neighs=6, n_rings=1)

# 전체 유전자에 대해 Moran's I 계산. p값은 정규분포 근사(해석적 계산)로 구함.
# (전체 유전자에 순열 검정을 하면 이 PC에서 40분 이상 걸려, 순열 검정은 아래에서 일부 유전자에만 함)
sq.gr.spatial_autocorr(adata, mode="moran", genes=adata.var_names, n_perms=None, n_jobs=1, show_progress_bar=False)
res = adata.uns["moranI"].copy()
res["highly_variable"] = adata.var.loc[res.index, "highly_variable"].values
res["mean_expr"] = np.asarray(adata[:, res.index].X.mean(axis=0)).ravel()
res.to_csv(OUT / "moran_all_genes.csv")

print("=== Moran's I 분포 (전체 유전자) ===")
print(res.I.describe().round(3).to_string())
sig = res[res.pval_norm_fdr_bh < 0.05]
print(f"\n정규 근사 p값 FDR < 0.05 이면서 I > 0: {int((sig.I > 0).sum())} / {len(res)}")
for thr in [0.1, 0.3, 0.5]:
    print(f"I > {thr}: {(res.I > thr).sum()}개")
print("\n=== 상위 20개 ===")
print(res.head(20)[["I", "pval_norm_fdr_bh", "highly_variable", "mean_expr"]].round(3).to_string())

# --- 검증 0: 순열 검정(좌표를 100번 섞기)을 상위 300개와, I가 0에 가장 가까운 300개에 적용 ---
tmp = adata.copy()
near0 = list(res.I.abs().sort_values().index[:300])
top300 = list(res.index[:300])
sq.gr.spatial_autocorr(tmp, mode="moran", genes=top300 + near0, n_perms=100, n_jobs=1, seed=0, show_progress_bar=False)
perm_res = tmp.uns["moranI"]
print("\n=== 검증 0: 순열 검정 (100회) ===")
print(f"상위 300개 중 순열 p < 0.05: {int((perm_res.loc[top300, 'pval_sim'] < 0.05).sum())}개 (100회 순열로 나올 수 있는 최소 p는 약 0.0099)")
print(f"I가 0에 가장 가까운 300개 중 순열 p < 0.05: {int((perm_res.loc[near0, 'pval_sim'] < 0.05).sum())}개 (우연 기대 약 15개)")
del tmp

# --- 검증 1: 한 유전자의 Moran's I를 공식대로 직접 계산해 squidpy 값과 비교 ---
# I = (N / W) * sum_ij w_ij (x_i - m)(x_j - m) / sum_i (x_i - m)^2
# squidpy는 가중치를 행 정규화함(각 spot의 이웃 가중치 합이 1). 가장자리 spot은 이웃이 6개보다 적어서
# 정규화하지 않으면 값이 1% 안팎 달라짐. 같은 조건으로 맞춰 비교함.
A = adata.obsp["spatial_connectivities"].tocsr().astype(float)
deg = np.asarray(A.sum(axis=1)).ravel()
print("\n이웃 수별 spot 수:", {int(k): int(v) for k, v in zip(*np.unique(deg, return_counts=True))})
W = A.multiply(1 / np.maximum(deg, 1)[:, None]).tocsr()


def moran_manual(x, w):
    z = x - x.mean()
    return (len(x) / w.sum()) * (z @ (w @ z)) / (z @ z)


print("\n=== 검증 1: 직접 계산과 비교 ===")
for g in list(res.index[:3]) + ["ACTB"]:
    x = adata[:, g].X.toarray().ravel().astype(float)
    print(f"{g}: 직접 {moran_manual(x, W):.4f}, squidpy {res.loc[g, 'I']:.4f}")

# --- 검증 2: 음성 대조. spot 위치를 무작위로 섞으면 I가 0 근처로 떨어져야 한다 ---
rng = np.random.default_rng(0)
top200 = res.index[:200]
X = adata[:, top200].X.toarray().astype(float)
perm = rng.permutation(adata.n_obs)
shuf = np.array([moran_manual(X[perm, j], W) for j in range(X.shape[1])])
real = res.loc[top200, "I"].values
print("\n=== 검증 2: 위치를 섞은 음성 대조 (상위 200개 유전자) ===")
print(f"실제: 평균 {real.mean():.3f} (최소 {real.min():.3f})")
print(f"섞은 뒤: 평균 {shuf.mean():.4f}, 최대 절댓값 {np.abs(shuf).max():.4f}")
print(f"이론상 무작위 기대값 -1/(N-1) = {-1 / (adata.n_obs - 1):.5f}")

# --- 검증 3: HVG와 SVG는 같은 것이 아니다 ---
n = 500
top_svg = set(res.index[:n])
hvg_rank = adata.var.sort_values("dispersions_norm", ascending=False)
top_hvg = set(hvg_rank.index[:n])
print(f"\n=== 검증 3: 상위 {n}개 SVG와 상위 {n}개 HVG의 겹침 ===")
print(f"겹치는 유전자: {len(top_svg & top_hvg)}개")
hv_only = res.loc[[g for g in hvg_rank.index[:n] if g not in top_svg]].sort_values("I")
print("HVG 상위인데 Moran's I가 낮은 예:", [(g, round(float(i), 3)) for g, i in hv_only.I.head(5).items()])
sv_only = [g for g in res.index[:n] if not adata.var.loc[g, "highly_variable"]]
print(f"SVG 상위 {n}개 중 HVG 2000개에 들지 못한 유전자: {len(sv_only)}개, 예: {sv_only[:8]}")
rho = res[["I", "mean_expr"]].corr(method="spearman").iloc[0, 1]
print(f"\nMoran's I와 평균 발현량의 순위 상관(Spearman): {rho:.3f}")

# --- 미토콘드리아/리보솜 유전자가 상위에 얼마나 있는지 (해석 주의 대상) ---
top100 = res.index[:100]
mt = [g for g in top100 if g.startswith("MT-")]
ribo = [g for g in top100 if g.startswith(("RPS", "RPL"))]
ig = [g for g in top100 if g.startswith(("IGH", "IGK", "IGL"))]
print(f"\n상위 100개 중 미토콘드리아 {len(mt)}개, 리보솜 {len(ribo)}개, 면역글로불린 {len(ig)}개")

# 그림 6-1: 상위 SVG 8개(면역글로불린/미토콘드리아는 대표 1개씩만) + 대조 2개
picked, seen_ig, seen_mt = [], False, False
for g in res.index:
    if g.startswith(("IGH", "IGK", "IGL")):
        if seen_ig:
            continue
        seen_ig = True
    if g.startswith("MT-"):
        if seen_mt:
            continue
        seen_mt = True
    if g.startswith(("RPS", "RPL")):
        continue
    picked.append(g)
    if len(picked) == 6:
        break
low = res[(res.mean_expr > 1.0)].sort_values("I").index[:2].tolist()  # 발현은 충분한데 공간 패턴이 없는 유전자
show = picked + low
fig, axes = plt.subplots(2, 4, figsize=(24, 12))
for ax, g in zip(axes.ravel(), show):
    tag = "공간 패턴 있음" if g in picked else "대조: 패턴 없음"
    sc.pl.spatial(adata, color=g, ax=ax, show=False, title=f"{g}  (I = {res.loc[g, 'I']:.2f}, {tag})", cmap="magma", size=1.3)
    ax.set_xlabel("")
    ax.set_ylabel("")
fig.tight_layout()
fig.savefig(FIG / "06_top_svg_spatial.png", dpi=130)
print("그림에 쓴 유전자:", show)

# 그림 6-2: I 분포 / 실제 대 섞은 뒤 / HVG 변동성 대 Moran's I
fig, axes = plt.subplots(1, 3, figsize=(18, 5))
axes[0].hist(res.I, bins=100, color="#4c72b0")
axes[0].set(title="전체 유전자의 Moran's I 분포", xlabel="Moran's I", ylabel="유전자 수", yscale="log")
axes[1].hist(real, bins=40, color="#c44e52", label="실제 위치")
axes[1].hist(shuf, bins=40, color="#8c8c8c", label="위치를 섞은 뒤")
axes[1].set(title="상위 200개 유전자: 실제 대 음성 대조", xlabel="Moran's I", ylabel="유전자 수")
axes[1].legend()
d = adata.var.loc[res.index, "dispersions_norm"]
axes[2].scatter(d, res.I, s=3, alpha=0.3, c=np.where(res.highly_variable, "#dd8452", "#8c8c8c"))
axes[2].set(title="변동성(HVG 기준) 대 Moran's I (주황: HVG)", xlabel="정규화된 분산(dispersion)", ylabel="Moran's I")
fig.tight_layout()
fig.savefig(FIG / "06_moran_validation.png", dpi=150)

adata.write(DATA / "step6_moran.h5ad")
print("\n저장:", OUT / "moran_all_genes.csv")
