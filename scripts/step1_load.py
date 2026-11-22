"""1단계: Visium 데이터 로드와 구조 확인.

하는 일: 10x Genomics 공개 데이터 V1_Human_Lymph_Node(사람 림프절)를 내려받아 AnnData로 읽음.
필요한 이유: 이후 모든 분석은 "유전자 x spot 발현 행렬 + spot 좌표 + 조직 이미지"가 묶인 이 객체 위에서 진행됨.
생물학적 의미: 림프절은 B세포 여포, T세포 영역, 배중심이 구역별로 나뉜 조직이라
              "어디에 무엇이 있는지"를 보는 공간전사체 연습에 적합함.
"""
import warnings
from pathlib import Path

warnings.filterwarnings("ignore")

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import scanpy as sc

plt.rcParams["font.family"] = "Malgun Gothic"  # 한글 제목 표시
plt.rcParams["axes.unicode_minus"] = False

ROOT = Path(__file__).resolve().parents[1]
FIG = ROOT / "figures"
DATA = ROOT / "data"
FIG.mkdir(exist_ok=True)
DATA.mkdir(exist_ok=True)
sc.settings.datasetdir = DATA

# 10x 서버에서 자동 다운로드(최초 1회). 발현 행렬(h5) + spatial 폴더(이미지, 좌표)
adata = sc.datasets.visium_sge(sample_id="V1_Human_Lymph_Node")
adata.var_names_make_unique()  # 같은 이름의 유전자가 있으면 구분되게 접미사 부여

print("=== AnnData 요약 ===")
print(adata)

print("\n=== 크기 ===")
print(f"spot 수(행): {adata.n_obs}, 유전자 수(열): {adata.n_vars}")

X = adata.X
print("\n=== 발현 행렬 X ===")
print(f"자료형: {type(X).__name__}, dtype: {X.dtype}")
nnz = X.nnz
print(f"0이 아닌 칸 비율: {nnz / (X.shape[0] * X.shape[1]):.1%}")
print(f"값 범위: {X.min()} ~ {X.max()} (정수 count인지: {np.allclose(X.data, np.round(X.data))})")

print("\n=== obs (spot 정보) 앞 5줄 ===")
print(adata.obs.head())
print("\n=== var (유전자 정보) 앞 5줄 ===")
print(adata.var.head())

print("\n=== 공간 좌표 obsm['spatial'] 앞 5줄 (full-res 이미지의 픽셀 x, y) ===")
print(adata.obsm["spatial"][:5])

lib = list(adata.uns["spatial"].keys())[0]
sp = adata.uns["spatial"][lib]
print("\n=== uns['spatial'] ===")
print("library id:", lib)
print("이미지 종류와 크기:", {k: v.shape for k, v in sp["images"].items()})
print("scalefactors:", sp["scalefactors"])

# spot 간 중심 거리(픽셀)와 spot 지름(픽셀)으로 실제 크기 감 잡기
sf = sp["scalefactors"]
d_px = sf["spot_diameter_fullres"]
print(f"\nspot 지름: {d_px:.1f} px (full-res). Visium 규격상 spot 지름 55 um, 중심 간 100 um")
print(f"=> 1 px 약 {55 / d_px:.3f} um")

# 그림 1: 조직 이미지(H&E)만 / spot 위치를 얹은 것
fig, axes = plt.subplots(1, 2, figsize=(13, 6))
sc.pl.spatial(adata, img_key="hires", color=None, ax=axes[0], show=False, title="H&E 조직 이미지")
adata.obs["in_tissue_str"] = "spot"
sc.pl.spatial(
    adata, img_key="hires", color="in_tissue_str", palette=["#1f77b4"], alpha=0.6,
    ax=axes[1], show=False, title=f"spot {adata.n_obs}개 위치", legend_loc=None,
)
for ax in axes:
    ax.set_xlabel("")
    ax.set_ylabel("")
fig.tight_layout()
fig.savefig(FIG / "01_tissue_and_spots.png", dpi=150)
print("\n저장:", FIG / "01_tissue_and_spots.png")

del adata.obs["in_tissue_str"]
adata.write(DATA / "step1_raw.h5ad")
print("저장:", DATA / "step1_raw.h5ad")
