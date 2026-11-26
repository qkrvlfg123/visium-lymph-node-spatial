"""6단계: 공간변이유전자(SVG) 찾기 - Moran's I.

하는 일: 유전자마다 "옆 spot끼리 발현이 비슷한 정도"를 숫자 하나(Moran's I)로 잼.
    I가 1에 가까우면 높은 곳은 높은 곳끼리, 낮은 곳은 낮은 곳끼리 뭉쳐 있음(공간 패턴 있음).
    I가 0 근처면 위치와 무관하게 흩어져 있음. 음수면 바둑판처럼 엇갈림(실제로는 드묾).
필요한 이유: 4단계의 HVG는 "spot마다 값이 얼마나 다른지"만 봄. 좌표를 섞어도 HVG는 그대로임.
    Moran's I는 좌표를 써야만 계산되므로, 위치 정보가 있는 공간전사체에서만 할 수 있는 분석임.
생물학적 의미: 공간적으로 뭉쳐 발현하는 유전자는 조직 구조(여포, 혈관, 림프동 등)나
    국소 신호(케모카인 등)를 반영함. 클러스터를 미리 정하지 않고도 찾을 수 있음.
점검: 공식 직접 계산과의 일치, 위치 셔플 음성 대조, 순열 검정, 발현량에 따른 편향.
"""
from common import CFG, DATA, FIG, OUT, SEED, plt, save_metrics, set_seed, sha256_text

import numpy as np
import scanpy as sc
import squidpy as sq

set_seed()
M = CFG["moran"]
ALPHA = CFG["stats"]["alpha"]
N_NEIGHS = CFG["spatial"]["n_neighs"]
adata = sc.read_h5ad(DATA / "step5_spatial.h5ad")

# 공간 이웃 그래프: 벌집 격자에서 바로 맞닿은 spot(최대 6개)을 이웃으로 봄.
# (4단계의 이웃 그래프는 "발현이 비슷한 spot", 여기는 "위치가 가까운 spot". 서로 다른 그래프임)
sq.gr.spatial_neighbors(adata, coord_type="grid", n_neighs=N_NEIGHS, n_rings=CFG["spatial"]["n_rings"])

# 전체 유전자에 대해 Moran's I 계산. p값은 정규분포 근사(해석적 계산)로 구함.
# n_jobs=1: Windows에서 다중 프로세스로 돌리면 멈추는 것을 확인함.
sq.gr.spatial_autocorr(adata, mode="moran", genes=adata.var_names, n_perms=None, n_jobs=1, show_progress_bar=False)
res = adata.uns["moranI"].copy()
res["highly_variable"] = adata.var.loc[res.index, "highly_variable"].values
res["mean_expr"] = np.asarray(adata[:, res.index].X.mean(axis=0)).ravel()
res.round(6).to_csv(OUT / "moran_all_genes.csv")

n_sig = int(((res.pval_norm_fdr_bh < ALPHA) & (res.I > 0)).sum())
print("=== Moran's I 분포 (전체 유전자) ===")
print(res.I.describe().round(3).to_string())
print(f"\n정규 근사 p값 FDR < {ALPHA} 이면서 I > 0: {n_sig} / {len(res)}")
print("\n=== 상위 20개 ===")
print(res.head(20)[["I", "pval_norm_fdr_bh", "highly_variable", "mean_expr"]].round(3).to_string())

# --- 점검 0: 순열 검정(좌표를 섞기)을 상위 유전자와, I가 0에 가장 가까운 유전자에 적용 ---
n_pg = M["n_perm_genes"]
tmp = adata.copy()
near0 = list(res.I.abs().sort_values().index[:n_pg])
topn = list(res.index[:n_pg])
sq.gr.spatial_autocorr(tmp, mode="moran", genes=topn + near0, n_perms=M["n_perms"], n_jobs=1, seed=SEED, show_progress_bar=False)
perm_res = tmp.uns["moranI"]
top_sig = float((perm_res.loc[topn, "pval_sim"] < ALPHA).mean())
null_sig = float((perm_res.loc[near0, "pval_sim"] < ALPHA).mean())
del tmp
print(f"\n=== 점검 0: 순열 검정 ({M['n_perms']}회) ===")
print(f"상위 {n_pg}개 중 순열 p < {ALPHA} 비율: {top_sig:.3f}")
print(f"I가 0에 가장 가까운 {n_pg}개 중 순열 p < {ALPHA} 비율: {null_sig:.3f}")

# --- 점검 1: Moran's I를 공식대로 직접 계산해 squidpy 값과 비교 ---
# I = (N / W) * sum_ij w_ij (x_i - m)(x_j - m) / sum_i (x_i - m)^2
# squidpy는 가중치를 행 정규화함(각 spot의 이웃 가중치 합이 1). 같은 조건으로 맞춰 비교함.
A = adata.obsp["spatial_connectivities"].tocsr().astype(float)
deg = np.asarray(A.sum(axis=1)).ravel()
W = A.multiply(1 / np.maximum(deg, 1)[:, None]).tocsr()


def moran_manual(x, w):
    z = x - x.mean()
    return float((len(x) / w.sum()) * (z @ (w @ z)) / (z @ z))


manual = {}
print("\n=== 점검 1: 직접 계산과 비교 ===")
for g in M["manual_check_genes"]:
    x = adata[:, g].X.toarray().ravel().astype(float)
    manual[g] = {"manual": moran_manual(x, W), "squidpy": float(res.loc[g, "I"])}
    print(f"{g}: 직접 {manual[g]['manual']:.6f}, squidpy {manual[g]['squidpy']:.6f}")
manual_max_diff = max(abs(v["manual"] - v["squidpy"]) for v in manual.values())

# --- 점검 2: 음성 대조. spot 위치를 무작위로 섞으면 I가 0 근처로 떨어져야 함 ---
rng = np.random.default_rng(SEED)
tops = res.index[: M["n_shuffle_genes"]]
X = adata[:, tops].X.toarray().astype(float)
perm = rng.permutation(adata.n_obs)
shuf = np.array([moran_manual(X[perm, j], W) for j in range(X.shape[1])])
real = res.loc[tops, "I"].values
print(f"\n=== 점검 2: 위치를 섞은 음성 대조 (상위 {len(tops)}개 유전자) ===")
print(f"실제: 평균 {real.mean():.3f} (최소 {real.min():.3f})")
print(f"섞은 뒤: 평균 {shuf.mean():.4f}, 최대 절댓값 {np.abs(shuf).max():.4f}")

# --- 점검 3: HVG와 SVG는 같은 것이 아님 ---
n = M["n_overlap_top"]
top_svg = set(res.index[:n])
hvg_rank = adata.var.sort_values("dispersions_norm", ascending=False)
overlap = len(top_svg & set(hvg_rank.index[:n]))
sv_not_hvg = [g for g in res.index[:n] if not adata.var.loc[g, "highly_variable"]]
print(f"\n=== 점검 3: 상위 {n}개 SVG와 상위 {n}개 HVG의 겹침: {overlap}개 ===")
print(f"SVG 상위 {n}개 중 HVG에 들지 못한 유전자: {len(sv_not_hvg)}개")

# --- 점검 4: 발현량에 따른 편향 ---
rho = float(res[["I", "mean_expr"]].corr(method="spearman").iloc[0, 1])
n_bias = M["n_bias_top"]
topb = res.index[:n_bias]
n_mt = sum(g.startswith("MT-") for g in topb)
n_ribo = sum(g.startswith(("RPS", "RPL")) for g in topb)
n_ig = sum(g.startswith(("IGH", "IGK", "IGL")) for g in topb)
print("\n=== 점검 4: 발현량 편향 ===")
print(f"Moran's I와 평균 발현량의 순위 상관(Spearman): {rho:.3f}")
print(f"상위 {n_bias}개 중 미토콘드리아 {n_mt}개, 리보솜 {n_ribo}개, 면역글로불린 {n_ig}개")

# 그림 6-1: 상위 SVG 6개(면역글로불린/미토콘드리아는 대표 1개씩, 리보솜 제외) + 대조 2개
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
    if len(picked) == M["n_figure_genes"]:
        break
low = res[res.mean_expr > M["control_min_mean_expr"]].sort_values("I").index[:2].tolist()  # 발현은 충분한데 공간 패턴이 없는 유전자
show = picked + low
fig, axes = plt.subplots(2, 4, figsize=(24, 12))
for ax, g in zip(axes.ravel(), show):
    tag = "공간 패턴 있음" if g in picked else "대조: 패턴 없음"
    sc.pl.spatial(adata, color=g, ax=ax, show=False, title=f"{g}  (I = {res.loc[g, 'I']:.2f}, {tag})", cmap="magma", size=1.3)
    ax.set_xlabel("")
    ax.set_ylabel("")
fig.tight_layout()
fig.savefig(FIG / "06_top_svg_spatial.png", dpi=130)

# 그림 6-2: I 분포 / 실제 대 섞은 뒤 / HVG 변동성 대 Moran's I
fig, axes = plt.subplots(1, 3, figsize=(18, 5))
axes[0].hist(res.I, bins=100, color="#4c72b0")
axes[0].set(title="전체 유전자의 Moran's I 분포", xlabel="Moran's I", ylabel="유전자 수", yscale="log")
axes[1].hist(real, bins=40, color="#c44e52", label="실제 위치")
axes[1].hist(shuf, bins=40, color="#8c8c8c", label="위치를 섞은 뒤")
axes[1].set(title=f"상위 {len(tops)}개 유전자: 실제 대 음성 대조", xlabel="Moran's I", ylabel="유전자 수")
axes[1].legend()
d = adata.var.loc[res.index, "dispersions_norm"]
axes[2].scatter(d, res.I, s=3, alpha=0.3, c=np.where(res.highly_variable, "#dd8452", "#8c8c8c"))
axes[2].set(title="변동성(HVG 기준) 대 Moran's I (주황: HVG)", xlabel="정규화된 분산(dispersion)", ylabel="Moran's I")
fig.tight_layout()
fig.savefig(FIG / "06_moran_validation.png", dpi=150)

fingerprint = sha256_text(",".join(f"{g}:{i:.6f}" for g, i in sorted(res.I.items())))
save_metrics("step6_moran", {
    "n_genes": int(len(res)),
    "I_median": float(res.I.median()),
    "I_max": float(res.I.max()),
    "n_I_gt_0.1": int((res.I > 0.1).sum()),
    "n_I_gt_0.3": int((res.I > 0.3).sum()),
    "n_I_gt_0.5": int((res.I > 0.5).sum()),
    "n_sig_fdr_positive": n_sig,
    "top20": {g: float(i) for g, i in res.I.head(20).items()},
    "perm_top_sig_frac": top_sig,
    "perm_null_sig_frac": null_sig,
    "manual_check": manual,
    "manual_max_abs_diff": manual_max_diff,
    "edge_spots": int((deg < N_NEIGHS).sum()),
    "shuffle_real_mean": float(real.mean()),
    "shuffle_mean": float(shuf.mean()),
    "shuffle_max_abs": float(np.abs(shuf).max()),
    "n_overlap_top": n,
    "svg_hvg_overlap_top": overlap,
    "svg_top_not_hvg": len(sv_not_hvg),
    "I_mean_expr_spearman": rho,
    "n_bias_top": n_bias,
    "bias_top_n_mt": n_mt,
    "bias_top_n_ribo": n_ribo,
    "bias_top_n_ig": n_ig,
    "figure_genes": show,
    "moran_I_sha256": fingerprint,
})
adata.write(DATA / "step6_moran.h5ad")
