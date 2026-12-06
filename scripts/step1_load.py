"""1단계: 데이터 로드, 출처와 무결성 확인.

하는 일: 10x Genomics 공개 데이터 V1_Human_Lymph_Node(사람 림프절)를 내려받아 AnnData로 읽고,
        내려받은 파일을 config.toml에 고정한 체크섬·크기와 대조한다.
필요한 이유: 이후 모든 분석은 "유전자 x spot 발현 행렬 + spot 좌표 + 조직 이미지"가 묶인 이 객체 위에서 진행된다.
            입력 파일이 달라지면 결과도 달라지므로, 같은 파일로 시작했다는 것을 먼저 고정한다.
생물학적 의미: 림프절은 B세포 여포, T세포 구역, 배중심이 구역별로 나뉜 조직이라
              세포와 유전자의 위치를 보는 공간전사체 분석에 적합하다.
"""
from common import CFG, DATA, DPI, DPI_SPATIAL, FIG, plt, save_metrics, set_seed, sha256_file

import h5py
import numpy as np
import scanpy as sc

set_seed()
D = CFG["data"]
sc.settings.datasetdir = DATA

# scverse 미러에서 자동 다운로드(최초 1회). 발현 행렬(h5) + spatial 폴더(이미지, 좌표)
adata = sc.datasets.visium_sge(sample_id=D["sample_id"])
n_dup_genes = int(adata.var_names.duplicated().sum())
adata.var_names_make_unique()  # 같은 이름의 유전자에 접미사를 붙여 구분

# 무결성: 내려받은 원본 파일의 SHA-256과 생성 소프트웨어 버전
raw_dir = DATA / D["sample_id"]
sha_matrix = sha256_file(raw_dir / D["matrix_file"])
sha_spatial = sha256_file(raw_dir / D["spatial_file"])
with h5py.File(raw_dir / D["matrix_file"], "r") as h:
    software = h.attrs["software_version"]
    chemistry = h.attrs["chemistry_description"]
software = software.decode() if isinstance(software, bytes) else str(software)
chemistry = chemistry.decode() if isinstance(chemistry, bytes) else str(chemistry)

X = adata.X
lib = list(adata.uns["spatial"].keys())[0]
sf = adata.uns["spatial"][lib]["scalefactors"]
um_per_px = CFG["spatial"]["spot_diameter_um"] / sf["spot_diameter_fullres"]  # Visium 규격의 spot 지름으로 환산

print("=== 출처와 무결성 ===")
print(f"내려받은 곳: {D['download_base']}")
print(f"생성 소프트웨어: {software}, 화학: {chemistry}")
print(f"SHA-256 행렬 파일 일치: {sha_matrix == D['sha256_matrix']}")
print(f"SHA-256 공간 파일 일치: {sha_spatial == D['sha256_spatial']}")
print("\n=== AnnData 요약 ===")
print(adata)
print(f"\nspot 수(행): {adata.n_obs}, 유전자 수(열): {adata.n_vars}, 이름이 중복된 유전자: {n_dup_genes}")
print(f"0이 아닌 칸 비율: {X.nnz / (X.shape[0] * X.shape[1]):.1%}, 값 범위: {X.min()} ~ {X.max()}")
print(f"이미지 크기: { {k: v.shape for k, v in adata.uns['spatial'][lib]['images'].items()} }")
print(f"spot 지름 {sf['spot_diameter_fullres']:.1f} px => 1 px 약 {um_per_px:.3f} um")

# 그림 1: 조직 이미지(H&E)만 / spot 위치를 얹은 것
fig, axes = plt.subplots(1, 2, figsize=(13, 6))
sc.pl.spatial(adata, img_key="hires", color=None, alpha=0, ax=axes[0], show=False, title="H&E 조직 이미지")
adata.obs["_spot"] = "spot"
sc.pl.spatial(adata, img_key="hires", color="_spot", palette=["#1f77b4"], alpha=0.6,
              ax=axes[1], show=False, title=f"spot {adata.n_obs}개 위치", legend_loc=None)
for ax in axes:
    ax.set_xlabel("")
    ax.set_ylabel("")
fig.tight_layout()
fig.savefig(FIG / "01_tissue_and_spots.png", dpi=DPI_SPATIAL)
del adata.obs["_spot"]

save_metrics("step1_load", {
    "download_base": D["download_base"],
    "software_version": software,
    "chemistry": chemistry,
    "sha256_matrix": sha_matrix,
    "sha256_spatial": sha_spatial,
    "sha256_matrix_match": sha_matrix == D["sha256_matrix"],
    "sha256_spatial_match": sha_spatial == D["sha256_spatial"],
    "n_spots": adata.n_obs,
    "n_genes": adata.n_vars,
    "n_duplicated_gene_names": n_dup_genes,
    "nonzero_frac": X.nnz / (X.shape[0] * X.shape[1]),
    "x_min": float(X.min()),
    "x_max": float(X.max()),
    "is_integer_counts": bool(np.allclose(X.data, np.round(X.data))),
    "um_per_px": um_per_px,
})
adata.write(DATA / "step1_raw.h5ad")
