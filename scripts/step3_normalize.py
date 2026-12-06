"""3단계: 정규화 + 로그 변환.

하는 일: (1) spot마다 총 count가 같아지도록 비율을 맞추고(정규화), (2) log(1 + x)를 씌움(로그 변환).
필요한 이유: (1) spot마다 잡힌 mRNA 총량이 다름. 총량 차이를 그대로 두면
                "많이 잡힌 spot"이 모든 유전자에서 높게 나와, 유전자 구성의 차이를 볼 수 없다.
            (2) count는 소수의 유전자가 극단적으로 큰 값을 가진다. 로그를 씌우면 큰 값의 영향이 줄어
                뒤의 PCA, 클러스터링이 몇몇 고발현 유전자에 끌려가지 않는다.
생물학적 의미: "이 spot에서 전체 mRNA 중 이 유전자가 차지하는 몫"을 비교하게 된다.
한계: 공간 데이터에서 총 count는 세포 밀도라는 실제 정보도 담고 있는데, 정규화는 그것까지 지움.
      그래서 원본 count는 layers['counts']에 따로 보관한다.
"""
from common import DATA, DPI, FIG, plt, save_metrics, set_seed

import numpy as np
import scanpy as sc

set_seed()
adata = sc.read_h5ad(DATA / "step2_qc.h5ad")
adata.layers["counts"] = adata.X.copy()  # 원본 count 보관

raw = adata.layers["counts"]
raw_total = np.asarray(raw.sum(axis=1)).ravel()
raw_mean = np.asarray(raw.mean(axis=0)).ravel()
raw_var = np.asarray(raw.multiply(raw).mean(axis=0)).ravel() - raw_mean**2

# (1) 정규화: 각 spot의 count를 그 spot의 총합으로 나눈 뒤, 전체 spot 총합의 중앙값을 곱한다
target = float(np.median(raw_total))
sc.pp.normalize_total(adata, target_sum=target)
norm_total = np.asarray(adata.X.sum(axis=1)).ravel()

# (2) 로그 변환: log(1 + x). 1을 더하는 이유는 0에 로그를 씌울 수 없기 때문
sc.pp.log1p(adata)
log_mean = np.asarray(adata.X.mean(axis=0)).ravel()
log_var = np.asarray(adata.X.multiply(adata.X).mean(axis=0)).ravel() - log_mean**2

top = np.argsort(raw_var)[::-1][:10]
share_before = float(raw_var[top].sum() / raw_var.sum())
share_after = float(log_var[top].sum() / log_var.sum())

print("=== 정규화 ===")
print(f"목표 총합(원본 총 count의 중앙값): {target:.0f}")
print(f"정규화 전 spot 총합: 최소 {raw_total.min():.0f}, 최대 {raw_total.max():.0f} (최대/최소 {raw_total.max() / raw_total.min():.1f}배)")
print(f"정규화 후 spot 총합: 최소 {norm_total.min():.0f}, 최대 {norm_total.max():.0f}")
print("\n=== 로그 변환 ===")
print(f"값 범위: 0 ~ {raw.max():.0f} -> 0 ~ {adata.X.max():.2f}")
print("원본 count에서 분산이 가장 큰 유전자 10개:", list(adata.var_names[top]))
print(f"그 10개가 전체 분산에서 차지하는 몫: 변환 전 {share_before:.1%}, 변환 후 {share_after:.1%}")

# 그림 3: 정규화 전후 spot 총합 / 한 유전자의 분포 전후 / 유전자별 평균-분산 관계 전후
gene = "IGKC" if "IGKC" in adata.var_names else adata.var_names[top[0]]
gi = adata.var_names.get_loc(gene)
fig, axes = plt.subplots(1, 4, figsize=(20, 4.5))
axes[0].hist(raw_total, bins=60, color="#4c72b0", label="정규화 전")
axes[0].axvline(target, color="red", ls="--", label="정규화 후(모두 같은 값)")
axes[0].set(title="spot당 총합", xlabel="총 count", ylabel="spot 수")
axes[0].legend(fontsize=8)
axes[1].hist(raw[:, gi].toarray().ravel(), bins=60, color="#dd8452")
axes[1].set(title=f"{gene}: 원본 count 분포", xlabel="count", ylabel="spot 수")
axes[2].hist(adata.X[:, gi].toarray().ravel(), bins=60, color="#55a868")
axes[2].set(title=f"{gene}: 정규화 + 로그 후 분포", xlabel="log(1 + 정규화 값)")
axes[3].scatter(np.log10(raw_mean), np.log10(raw_var), s=2, alpha=0.3, color="#dd8452", label="변환 전")
axes[3].scatter(np.log10(log_mean), np.log10(log_var), s=2, alpha=0.3, color="#55a868", label="변환 후")
axes[3].set(title="유전자별 평균 대 분산 (축은 10의 거듭제곱)", xlabel="log10(평균)", ylabel="log10(분산)")
axes[3].legend(markerscale=5)
fig.tight_layout()
fig.savefig(FIG / "03_normalization.png", dpi=DPI)

save_metrics("step3_normalize", {
    "target_sum": target,
    "raw_total_min": float(raw_total.min()),
    "raw_total_max": float(raw_total.max()),
    "raw_total_max_over_min": float(raw_total.max() / raw_total.min()),
    "norm_total_min": float(norm_total.min()),
    "norm_total_max": float(norm_total.max()),
    "norm_total_rel_spread": float((norm_total.max() - norm_total.min()) / target),
    "x_max_before": float(raw.max()),
    "x_max_after": float(adata.X.max()),
    "top10_var_genes": list(adata.var_names[top]),
    "top10_var_share_before": share_before,
    "top10_var_share_after": share_after,
})
adata.write(DATA / "step3_norm.h5ad")
