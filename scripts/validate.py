"""검증: 미리 정한 기준(docs/analysis_plan.md, config.toml)으로 결과를 판정함.

하는 일: 각 단계가 저장한 results/metrics/*.json을 읽어 기준별 통과 여부를 판정하고
        results/validation_report.md로 기록함.
규칙: "필수" 기준이 하나라도 미달이면 종료 코드 1로 끝남. "참고" 기준 미달은 한계로 기록함.
"""
import json
import sys

from common import CFG, OUT, load_metrics, save_metrics

V = CFG["validation"]
m1, ma, m2, m3 = load_metrics("step1_load"), load_metrics("step1b_audit"), load_metrics("step2_qc"), load_metrics("step3_normalize")
m4, m5, m6 = load_metrics("step4_cluster"), load_metrics("step5_spatial"), load_metrics("step6_moran")
repro_path = OUT / "reproducibility.json"
repro = json.loads(repro_path.read_text(encoding="utf-8")) if repro_path.exists() else None

checks = []


def add(cid, kind, name, criterion, observed, passed):
    checks.append({"id": cid, "kind": kind, "name": name, "criterion": criterion, "observed": observed, "passed": None if passed is None else bool(passed)})


miss = ma["missing"]
add("V01", "필수", "원본 파일 무결성", "두 파일의 SHA-256이 config와 일치",
    f"행렬 {m1['sha256_matrix_match']}, 공간 {m1['sha256_spatial_match']}", m1["sha256_matrix_match"] and m1["sha256_spatial_match"])
add("V02", "필수", "데이터 크기와 생성 소프트웨어", f"spot {CFG['data']['expected_spots']}, 유전자 {CFG['data']['expected_genes']}, {CFG['data']['expected_software']}",
    f"spot {m1['n_spots']}, 유전자 {m1['n_genes']}, {m1['software_version']}",
    m1["n_spots"] == CFG["data"]["expected_spots"] and m1["n_genes"] == CFG["data"]["expected_genes"] and m1["software_version"] == CFG["data"]["expected_software"])
bad = sum(miss[k] for k in ["x_nan", "x_inf", "x_negative", "x_non_integer", "obs_nan", "coords_nan", "coords_outside_image", "duplicated_barcodes", "duplicated_coords"])
add("V03", "필수", "결측값과 형식", "NaN, 무한대, 음수, 비정수 count, 좌표 결측·범위 이탈, 중복 바코드·좌표가 모두 0", f"합계 {bad}", bad == 0)
add("V04", "필수", "QC 제거 비율", f"제거된 spot 비율 {V['max_qc_removed_frac']:.0%} 이하", f"{m2['removed_frac']:.2%} ({m2['n_spots_before'] - m2['n_spots_after']}개)", m2["removed_frac"] <= V["max_qc_removed_frac"])
add("V05", "필수", "정규화 결과", f"정규화 후 spot 총합의 상대 편차 {V['norm_total_rel_tol']:g} 미만", f"{m3['norm_total_rel_spread']:.2e}", m3["norm_total_rel_spread"] < V["norm_total_rel_tol"])
add("V06", "필수", "클러스터의 공간적 일관성", "옆 spot이 같은 클러스터일 비율이 라벨 섞기 전체의 최대값보다 큼",
    f"실제 {m5['same_cluster_neighbor_frac']:.3f}, 섞기 최대 {m5['null_max']:.3f} ({m5['n_label_perms']}회)", m5["same_cluster_neighbor_frac"] > m5["null_max"])
tops = m4["marker_set_top_cluster"]
core = ["B세포", "배중심", "T세포", "형질세포"]
core_tops = [tops[k] for k in core]
add("V07", "필수", "알려진 표지 유전자와의 일치", "B세포, 배중심, T세포, 형질세포 묶음의 최고 클러스터가 서로 다름",
    ", ".join(f"{k}={tops[k]}" for k in core), len(set(core_tops)) == len(core))
ev = CFG["cluster_label_evidence"]
missing_ev = [c for c, genes in ev.items() if not set(genes) & set(m4["top_markers"].get(c, []))]
add("V07b", "필수", "클러스터 이름표의 근거", "이름을 붙인 클러스터마다 근거 유전자가 대표 유전자 15개 안에 1개 이상 있음",
    "모두 있음" if not missing_ev else f"근거 없는 클러스터: {missing_ev}", m5["labels_applied"] and not missing_ev)
add("V08", "참고", "난수 시드 안정성", f"시드를 바꾼 결과와의 평균 ARI {V['min_seed_ari_mean']} 이상",
    f"평균 {m4['seed_ari_mean']:.3f} (최소 {m4['seed_ari_min']:.3f})", m4["seed_ari_mean"] >= V["min_seed_ari_mean"])
add("V09", "참고", "PC 개수 민감도", f"PC 개수를 바꾼 결과와의 최소 ARI {V['min_pcs_ari_min']} 이상", f"최소 {m4['pcs_ari_min']:.3f}", m4["pcs_ari_min"] >= V["min_pcs_ari_min"])
add("V10", "필수", "Moran's I 계산 정확성", f"공식 직접 계산과 squidpy 값의 차이 {V['moran_manual_abs_tol']:g} 미만", f"최대 차이 {m6['manual_max_abs_diff']:.2e}", m6["manual_max_abs_diff"] < V["moran_manual_abs_tol"])
add("V11", "필수", "위치 셔플 음성 대조", f"위치를 섞은 뒤 I 절댓값의 최대값 {V['max_shuffled_abs_I']} 미만", f"최대 {m6['shuffle_max_abs']:.4f} (실제 평균 {m6['shuffle_real_mean']:.3f})", m6["shuffle_max_abs"] < V["max_shuffled_abs_I"])
add("V12", "필수", "순열 검정", f"상위 유전자의 유의 비율 {V['min_top_perm_sig_frac']:.0%} 이상, I가 0에 가까운 유전자의 유의 비율 {V['max_null_perm_sig_frac']:.0%} 이하",
    f"상위 {m6['perm_top_sig_frac']:.1%}, 0 근처 {m6['perm_null_sig_frac']:.1%}", m6["perm_top_sig_frac"] >= V["min_top_perm_sig_frac"] and m6["perm_null_sig_frac"] <= V["max_null_perm_sig_frac"])
add("V13", "참고", "Moran's I의 발현량 편향", f"I와 평균 발현량의 순위 상관 {V['max_I_mean_expr_spearman']} 미만", f"{m6['I_mean_expr_spearman']:.3f} (상위 100개 중 리보솜 {m6['top100_n_ribo']}개)", m6["I_mean_expr_spearman"] < V["max_I_mean_expr_spearman"])
add("V14", "참고", "클러스터의 측정량 편향", f"클러스터가 설명하는 log 총 count 분산 비율 {V['max_depth_eta2_by_cluster']} 미만", f"{m4['depth_eta2_by_cluster']:.3f}", m4["depth_eta2_by_cluster"] < V["max_depth_eta2_by_cluster"])
if repro is None:
    add("V15", "필수", "재현성", "전체를 두 번 실행해 클러스터 라벨이 같고 Moran's I 차이가 허용치 미만", "미실행 (python run_all.py --repro 필요)", None)
else:
    add("V15", "필수", "재현성", f"전체를 두 번 실행해 클러스터 라벨이 같고 Moran's I 최대 차이 {V['repro_moran_abs_tol']:g} 미만",
        f"라벨 동일 {repro['cluster_labels_identical']}, I 최대 차이 {repro['moran_max_abs_diff']:.1e}, 달라진 지표 {repro['n_metric_diffs']}개",
        repro["cluster_labels_identical"] and repro["moran_max_abs_diff"] < V["repro_moran_abs_tol"])
lo, hi = V["edge_depth_ratio_range"]
ratio = ma["bias"]["edge_interior_counts_ratio"]
add("V16", "참고", "가장자리 측정량 편향", f"가장자리와 내부의 총 count 중앙값 비가 {lo}~{hi}", f"{ratio:.3f}", lo <= ratio <= hi)

must_fail = [c for c in checks if c["kind"] == "필수" and c["passed"] is False]
must_pending = [c for c in checks if c["kind"] == "필수" and c["passed"] is None]
ref_fail = [c for c in checks if c["kind"] == "참고" and c["passed"] is False]


def mark(c):
    return "미실행" if c["passed"] is None else ("통과" if c["passed"] else "미달")


lines = [
    "# 검증 보고서",
    "",
    "`scripts/validate.py`가 자동으로 만든 파일임. 기준의 정의는 `docs/analysis_plan.md`, 기준값은 `config.toml`, 수치의 원본은 `results/metrics/`.",
    "",
    f"- 필수 기준: {sum(c['kind'] == '필수' for c in checks)}개 중 미달 {len(must_fail)}개, 미실행 {len(must_pending)}개",
    f"- 참고 기준: {sum(c['kind'] == '참고' for c in checks)}개 중 미달 {len(ref_fail)}개",
    "",
    "| ID | 종류 | 항목 | 기준 | 관측값 | 판정 |",
    "|---|---|---|---|---|---|",
]
lines += [f"| {c['id']} | {c['kind']} | {c['name']} | {c['criterion']} | {c['observed']} | {mark(c)} |" for c in checks]
lines += ["", "## 미달 항목의 처리", ""]
if not must_fail and not ref_fail:
    lines.append("미달 항목 없음.")
for c in must_fail:
    lines.append(f"- **{c['id']} {c['name']} (필수 미달)**: 결과를 쓰기 전에 원인을 확인해야 함.")
for c in ref_fail:
    lines.append(f"- **{c['id']} {c['name']} (참고 미달)**: 관측값 {c['observed']}. 결과 해석의 한계로 `docs/decision_log.md`와 `SUMMARY.md`에 기록함.")
lines.append("")
(OUT / "validation_report.md").write_text("\n".join(lines), encoding="utf-8")
save_metrics("validation", {"checks": checks, "n_must_fail": len(must_fail), "n_must_pending": len(must_pending), "n_reference_fail": len(ref_fail)})
print("\n".join(lines))
sys.exit(1 if must_fail else 0)
