"""검증: 미리 정한 기준(docs/analysis_plan.md, config.toml)으로 결과를 판정합니다.

하는 일: 각 단계가 저장한 results/metrics/*.json을 읽어 기준별 통과 여부를 판정하고
        results/validation_report.md로 기록합니다.
규칙: "필수" 기준이 하나라도 미달이면 종료 코드 1로 끝납니다. "참고" 기준 미달은 한계로 기록합니다.
      재현성(V15)은 지금의 코드와 설정으로 2회 실행 비교를 마친 경우에만 판정하고, 아니면 "미실행"으로 적습니다.
"""
import json
import sys

from common import CFG, OUT, ROOT, code_fingerprint, load_metrics, save_metrics

# 출력을 파이프·파일로 넘기면 Windows 가 콘솔 기본 인코딩(cp949)을 잡아 '—'·'−' 를
# 찍다가 UnicodeEncodeError 로 죽습니다. 판정 파일을 쓴 뒤에 죽으므로 종료 코드만 보는 쪽에는
# 크래시가 "미달" 로 읽힙니다.
# 출력 인코딩을 utf-8 로 고정해 막습니다.
for _stream in (sys.stdout, sys.stderr):
    if hasattr(_stream, "reconfigure"):
        _stream.reconfigure(encoding="utf-8")

V = CFG["validation"]
ALPHA = CFG["stats"]["alpha"]
m1, ma, m2, m3 = load_metrics("step1_load"), load_metrics("step1b_audit"), load_metrics("step2_qc"), load_metrics("step3_normalize")
m4, m5, m6 = load_metrics("step4_cluster"), load_metrics("step5_spatial"), load_metrics("step6_moran")
repro_path = OUT / "reproducibility.json"
repro = json.loads(repro_path.read_text(encoding="utf-8")) if repro_path.exists() else None

checks = []


def add(cid, kind, name, criterion, observed, passed, note=None):
    """note: 미달일 때 보고서에 적을 설명. 없으면 기본 문장을 씁니다."""
    checks.append({"id": cid, "kind": kind, "name": name, "criterion": criterion, "observed": observed,
                   "passed": None if passed is None else bool(passed), "note": note})


miss = ma["missing"]
add("V01", "필수", "원본 파일 무결성", "두 파일의 SHA-256이 config와 일치",
    f"행렬 {'일치' if m1['sha256_matrix_match'] else '불일치'}, 공간 {'일치' if m1['sha256_spatial_match'] else '불일치'}",
    m1["sha256_matrix_match"] and m1["sha256_spatial_match"])
add("V02", "필수", "데이터 크기와 생성 소프트웨어", f"spot {CFG['data']['expected_spots']}, 유전자 {CFG['data']['expected_genes']}, {CFG['data']['expected_software']}",
    f"spot {m1['n_spots']}, 유전자 {m1['n_genes']}, {m1['software_version']}",
    m1["n_spots"] == CFG["data"]["expected_spots"] and m1["n_genes"] == CFG["data"]["expected_genes"] and m1["software_version"] == CFG["data"]["expected_software"])
bad = sum(miss[k] for k in ["x_nan", "x_inf", "x_negative", "x_non_integer", "obs_nan", "coords_nan", "coords_outside_image", "duplicated_barcodes", "duplicated_coords"])
add("V03", "필수", "결측값과 형식", "NaN, 무한대, 음수, 비정수 count, 좌표 결측·범위 이탈, 중복 바코드·좌표가 모두 0", f"합계 {bad}", bad == 0)
add("V04", "필수", "QC 제거 비율", f"제거된 spot 비율 {V['max_qc_removed_frac']:.0%} 이하", f"{m2['removed_frac']:.2%} ({m2['n_spots_before'] - m2['n_spots_after']}개)", m2["removed_frac"] <= V["max_qc_removed_frac"])
add("V05", "필수", "정규화 결과", f"정규화 후 spot 총합의 상대 편차 {V['norm_total_rel_tol']:g} 미만", f"{m3['norm_total_rel_spread']:.1e}", m3["norm_total_rel_spread"] < V["norm_total_rel_tol"])
add("V06", "필수", "클러스터의 공간적 일관성", "옆 spot이 같은 클러스터일 비율이 라벨 섞기 전체의 최대값보다 큼",
    f"실제 {m5['same_cluster_neighbor_frac']:.3f}, 섞기 최대 {m5['null_max']:.3f} ({m5['n_label_perms']}회)", m5["same_cluster_neighbor_frac"] > m5["null_max"])
tops = m4["marker_set_top_cluster"]
core = V["core_marker_sets"]
core_tops = [tops[k] for k in core]
add("V07", "필수", "알려진 표지 유전자와의 일치", f"{', '.join(core)} 묶음의 최고 클러스터가 서로 다름",
    ", ".join(f"{k}={tops[k]}" for k in core), len(set(core_tops)) == len(core))
ev = CFG["cluster_label_evidence"]
missing_ev = [c for c, genes in ev.items() if not set(genes) & set(m4["top_markers"].get(c, []))]
add("V07b", "필수", "클러스터 이름표의 근거", f"이름을 붙인 클러스터마다 근거 유전자가 대표 유전자 {m4['params']['n_top_markers']}개 안에 1개 이상 있음",
    "모두 있음" if not missing_ev else f"근거 없는 클러스터: {missing_ev}", m5["labels_applied"] and not missing_ev)
_same_k_seed = [v for k, v in m4["seed_ari"].items()
                if m4["seed_n_clusters"][k] == m4["n_clusters"]]
_same_k_mean = sum(_same_k_seed) / len(_same_k_seed) if _same_k_seed else float("nan")
_res_k = m4["resolution_n_clusters"]
add("V08", "참고", "난수 시드 안정성", f"시드를 바꾼 결과와의 평균 ARI {V['min_seed_ari_mean']} 이상",
    f"평균 {m4['seed_ari_mean']:.3f} (최소 {m4['seed_ari_min']:.3f})", m4["seed_ari_mean"] >= V["min_seed_ari_mean"],
    note=(f"관측값 평균 {m4['seed_ari_mean']:.3f} (최소 {m4['seed_ari_min']:.3f}). 기준을 바꾸지 않고 "
          f"원인을 나눠 쟀습니다. **클러스터 개수가 달라져서 생긴 것이 아닙니다**. 기준과 같은 "
          f"{m4['n_clusters']}개가 나온 시드 {len(_same_k_seed)}개만 봐도 평균 {_same_k_mean:.3f} 로 "
          f"여전히 미달입니다. 움직이는 것은 개수가 아니라 **경계 spot 의 소속**입니다. "
          f"해상도를 바꾸면 클러스터 수가 {_res_k['0.3']} → {_res_k['1.5']}개로 매끄럽게 "
          f"변합니다({', '.join(f'{k}→{v}' for k, v in _res_k.items())}) — 끊어진 구역이 아니라 "
          f"이어진 기울기를 자르고 있다는 뜻입니다. 림프절은 배중심에서 외투층, T세포 구역으로 "
          f"발현이 이어지므로 '정확히 몇 개'라는 답이 없습니다. 합의 클러스터링(여러 시드를 평균)을 "
          f"쓰면 이 기준은 통과하지만, 그때 V08 은 **스스로 평균한 것의 안정성**을 재게 되어 "
          f"묻던 질문이 사라집니다. 해상도를 바꿔 통과시킬 수 있는지도 7가지로 전수 확인했습니다"
          f"(`scripts/stability_sweep.py`, `results/stability_sweep.json`) — 해상도 0.6(8개)만 "
          f"V08 을 넘고(0.827) 그때도 V09 는 0.688 로 미달입니다. 거칠게 자르면 안정해진다는 것도 "
          f"사실이 아니었습니다(해상도 0.2 에서 V08 0.759, V09 0.461). 0.6 을 고를 독립적인 이유가 "
          f"없어 옮기지 않았습니다. 검사를 통과시키려고 분석 설정을 옮기는 것은 기준값을 내리는 것과 "
          f"같습니다. 그래서 미달로 남깁니다. `docs/decision_log.md`와 `SUMMARY.md`에 기록합니다."))
_same_k_pcs = {k: v for k, v in m4["pcs_ari"].items()
               if m4["pcs_n_clusters"][k] == m4["n_clusters"]}
add("V09", "참고", "PC 개수 민감도", f"PC 개수를 바꾼 결과와의 최소 ARI {V['min_pcs_ari_min']} 이상",
    f"최소 {m4['pcs_ari_min']:.3f}", m4["pcs_ari_min"] >= V["min_pcs_ari_min"],
    note=(f"관측값 최소 {m4['pcs_ari_min']:.3f}. PC 개수를 바꾸면 클러스터 수부터 달라집니다"
          f"({', '.join(f'PC {k}→{v}개' for k, v in m4['pcs_n_clusters'].items())}; "
          f"기준은 PC {m4['params']['n_pcs']}개에서 {m4['n_clusters']}개). 개수가 다르면 ARI 는 "
          f"1 이 될 수 없으므로 그만큼은 기준 자체가 닿기 어렵습니다. 다만 그것만이 원인은 아닙니다 — "
          f"기준과 같은 개수가 나온 "
          f"{', '.join(f'PC {k}개의 ARI {v:.3f}' for k, v in _same_k_pcs.items()) or '경우가 없고'}"
          f" 로 역시 미달입니다. V08 과 같은 성질이고, 같은 이유로 미달로 남깁니다. "
          f"`docs/decision_log.md`와 `SUMMARY.md`에 기록합니다."))
add("V10", "필수", "Moran's I 계산 정확성", f"공식 직접 계산과 squidpy 값의 차이 {V['moran_manual_abs_tol']:g} 미만", f"최대 차이 {m6['manual_max_abs_diff']:.1e}", m6["manual_max_abs_diff"] < V["moran_manual_abs_tol"])
add("V11", "필수", "위치 셔플 음성 대조", f"위치를 섞은 뒤 I 절댓값의 최대값 {V['max_shuffled_abs_I']} 미만", f"최대 {m6['shuffle_max_abs']:.4f} (실제 평균 {m6['shuffle_real_mean']:.3f})", m6["shuffle_max_abs"] < V["max_shuffled_abs_I"])
add("V12", "필수", "순열 검정", f"상위 유전자 중 p < {ALPHA}인 비율 {V['min_top_perm_sig_frac']:.0%} 이상, I가 0에 가까운 유전자 중에서는 {V['max_null_perm_sig_frac']:.0%} 이하",
    f"상위 {m6['perm_top_sig_frac']:.1%}, 0 근처 {m6['perm_null_sig_frac']:.1%}", m6["perm_top_sig_frac"] >= V["min_top_perm_sig_frac"] and m6["perm_null_sig_frac"] <= V["max_null_perm_sig_frac"])
add("V13", "참고", "Moran's I의 발현량 편향", f"I와 평균 발현량의 순위 상관 {V['max_I_mean_expr_spearman']} 미만",
    f"{m6['I_mean_expr_spearman']:.3f} (상위 {m6['n_bias_top']}개 중 리보솜 {m6['bias_top_n_ribo']}개)",
    m6["I_mean_expr_spearman"] < V["max_I_mean_expr_spearman"],
    note=(f"관측값 {m6['I_mean_expr_spearman']:.3f}. 기준을 바꾸지 않고 원인을 나눠 쟀습니다(step6 점검 5). "
          f"발현 {CFG['moran']['n_matched_bins']}분위 안에서의 |상관| 중앙값은 "
          f"{m6['within_bin_spearman_abs_median']:.3f} 로, 상관은 분위 안이 아니라 **분위 사이**에서 생깁니다 — "
          f"분위별 I 중앙값이 -0.003 에서 0.050 까지 단조로 오릅니다. "
          f"처음에는 이것을 '검출 바닥 탓'으로 적었으나, 재어 보니 틀렸습니다. "
          f"발현량 바닥을 올려도 상관이 사라지지 않고 **더 세집니다** — "
          f"바닥 0(전체 19,812개) 0.567, 바닥 1.0(1,453개) 0.592, 바닥 2.0(278개) 0.729. "
          f"전 구간에 걸친 완만한 추세이고, 낮은 쪽을 잘라 없앨 수 있는 것이 아닙니다. "
          f"count 가 많은 유전자가 공간 구조를 덜 잡음 속에 보여 주는 측정 성질로 보입니다. "
          f"다만 상위 목록이 발현량으로 만들어진 것은 아닙니다(V13b). "
          f"순위 자체는 거칠습니다. 발현량을 보정하면 상위 {m6['n_bias_top']}개 중 "
          f"{m6['matched_top_overlap_raw']}개만 남습니다(V13c, `results/moran_expr_matched.csv`). "
          f"두 순위를 모두 남기고, 원래 I 순위만으로 생물학적 중요도를 읽지 않습니다."))
add("V13b", "참고", "상위 SVG가 발현량 때문인지", f"상위 {m6['n_bias_top']}개 가운데 발현량 맞춘 대조군의 중앙값보다 I가 낮은 유전자 {V['max_matched_top_below_half']}개 이하",
    f"{m6['matched_pct_top_below_half']}개 (대조군 대비 백분위 중앙 {m6['matched_pct_top_median']:.1%})",
    m6["matched_pct_top_below_half"] <= V["max_matched_top_below_half"])
add("V13c", "참고", "발현량 보정 순위의 균등성", f"보정 상위 {m6['n_bias_top']}개의 발현 분위별 개수 최대-최소 차이 {V['max_matched_top_bin_spread']} 이하",
    f"차이 {m6['matched_top_bin_spread']} (리보솜 {m6['bias_top_n_ribo']}개 → {m6['matched_top_n_ribo']}개)",
    m6["matched_top_bin_spread"] <= V["max_matched_top_bin_spread"])
add("V14", "참고", "클러스터의 측정량 편향", f"클러스터가 설명하는 log 총 count 분산 비율 {V['max_depth_eta2_by_cluster']} 미만", f"{m4['depth_eta2_by_cluster']:.3f}", m4["depth_eta2_by_cluster"] < V["max_depth_eta2_by_cluster"])

# V15: 재현성 비교가 지금의 코드·설정·결과에 대한 것일 때만 판정합니다
repro_name = "재현성"
repro_crit = f"전체를 두 번 실행해 클러스터 라벨이 같고 Moran's I 최대 차이 {V['repro_moran_abs_tol']:g} 미만"
if repro is None:
    add("V15", "필수", repro_name, repro_crit, "미실행 (python run_all.py --repro 필요)", None)
elif repro.get("code_fingerprint") != code_fingerprint() or repro.get("cluster_labels_sha256") != m4["cluster_labels_sha256"] or repro.get("moran_I_sha256") != m6["moran_I_sha256"]:
    add("V15", "필수", repro_name, repro_crit, "미실행 (저장된 비교 결과가 지금의 코드나 결과와 다름. python run_all.py --repro 필요)", None)
else:
    add("V15", "필수", repro_name, repro_crit,
        f"라벨 {'동일' if repro['cluster_labels_identical'] else '다름'}, I 최대 차이 {repro['moran_max_abs_diff']:.1e}, 달라진 지표 {repro['n_metric_diffs']}개",
        repro["cluster_labels_identical"] and repro["moran_max_abs_diff"] < V["repro_moran_abs_tol"] and repro["n_metric_diffs"] == 0)
lo, hi = V["edge_depth_ratio_range"]
ratio = ma["bias"]["edge_interior_counts_ratio"]
add("V16", "참고", "가장자리 측정량 편향", f"가장자리와 내부의 총 count 중앙값 비가 {lo}~{hi}", f"{ratio:.3f}", lo <= ratio <= hi)

# V17: 손으로 쓴 문서의 핵심 수치를 지표 파일의 값과 대조합니다 (문서에 그 문자열이 있어야 통과)
S, ST, QA, DL = "SUMMARY.md", "STORY.md", "docs/qa_notes.md", "docs/decision_log.md"
n_removed = m2["n_spots_before"] - m2["n_spots_after"]
facts = [
    ("spot 수", f"{m1['n_spots']:,}", [S, ST]),
    ("유전자 수", f"{m1['n_genes']:,}", [S, ST]),
    ("QC로 제거한 spot 수", f"{n_removed}개", [S, ST, QA, DL]),
    ("QC 뒤 spot 수", f"{m2['n_spots_after']:,}", [S, ST]),
    ("QC 뒤 유전자 수", f"{m2['n_genes_after']:,}", [S, ST, DL]),
    ("정규화 전 총합의 최대/최소", f"{m3['raw_total_max_over_min']:.1f}배", [S, ST, DL]),
    ("로그 변환 전 상위 10개 유전자의 분산 몫", f"{m3['top10_var_share_before']:.1%}", [S, ST, DL]),
    ("클러스터 수", f"클러스터 {m4['n_clusters']}개", [S, ST]),
    ("옆 spot이 같은 클러스터일 비율", f"{m5['same_cluster_neighbor_frac']:.1%}", [S, ST, QA]),
    ("라벨을 섞었을 때의 평균 비율", f"{m5['null_mean']:.1%}", [S, ST, QA]),
    ("시드 ARI 평균", f"{m4['seed_ari_mean']:.2f}", [S, ST, QA, DL]),
    ("PC 개수 ARI 최소", f"{m4['pcs_ari_min']:.2f}", [S, ST, QA, DL]),
    ("I > 0.3인 유전자 수", f"{m6['n_I_gt_0.3']}개", [S, ST]),
    ("I와 평균 발현량의 순위 상관", f"{m6['I_mean_expr_spearman']:.2f}", [S, ST, QA, DL]),
    ("상위 유전자 중 리보솜 유전자 수", f"{m6['bias_top_n_ribo']}개", [S, ST, QA, DL]),
    ("발현 구간 안에서의 상관 중앙값", f"{m6['within_bin_spearman_abs_median']:.2f}", [S, QA, DL]),
    ("상위 유전자의 대조군 대비 백분위 중앙값", f"{m6['matched_pct_top_median']:.1%}", [S, QA, DL]),
    ("리보솜 유전자의 대조군 대비 I 차이", f"{m6['ribo_vs_matched_median']:+.2f}", [QA, DL]),
    ("발현량 보정 상위 목록의 리보솜 유전자 수", f"{m6['matched_top_n_ribo']}개", [S, QA, DL]),
    ("원래 상위와 보정 상위의 겹침", f"{m6['matched_top_overlap_raw']}개", [S, QA, DL]),
    ("HVG와 SVG의 겹침", f"{m6['svg_hvg_overlap_top']}개", [ST, QA]),
    ("위치를 섞기 전 상위 유전자의 평균 I", f"{m6['shuffle_real_mean']:.3f}", [S, ST, QA]),
    ("MAD 기준 탈락 spot 수", f"{ma['outliers']['n_mad_low_fail']}개", [S, DL]),
    ("총 count의 Moran's I", f"{ma['bias']['moran_total_counts']:.3f}", [S, DL]),
    ("탈락 spot의 가장 큰 덩어리", f"{ma['bias']['fixed_fail_largest_component']}개", [ST, DL]),
]
texts = {f: (ROOT / f).read_text(encoding="utf-8") for f in [S, ST, QA, DL]}
doc_miss = [f"{name} {val} ({f})" for name, val, files in facts for f in files if val not in texts[f]]
add("V17", "필수", "문서 수치와 지표 파일의 일치", f"핵심 수치 {len(facts)}개가 문서에 지표 파일과 같은 값으로 적혀 있음",
    "모두 일치" if not doc_miss else "불일치: " + "; ".join(doc_miss), not doc_miss)

must_fail = [c for c in checks if c["kind"] == "필수" and c["passed"] is False]
must_pending = [c for c in checks if c["kind"] == "필수" and c["passed"] is None]
ref_fail = [c for c in checks if c["kind"] == "참고" and c["passed"] is False]


def mark(c):
    return "미실행" if c["passed"] is None else ("통과" if c["passed"] else "미달")


lines = [
    "# 검증 보고서",
    "",
    "`scripts/validate.py`가 자동으로 만든 파일. 기준의 정의는 `docs/analysis_plan.md`, 기준값은 `config.toml`, 수치의 원본은 `results/metrics/`.",
    "",
    f"- 필수 기준: {sum(c['kind'] == '필수' for c in checks)}개 중 미달 {len(must_fail)}개, 미실행 {len(must_pending)}개",
    f"- 참고 기준: {sum(c['kind'] == '참고' for c in checks)}개 중 미달 {len(ref_fail)}개",
    "",
    "| ID | 종류 | 항목 | 기준 | 관측값 | 판정 |",
    "|---|---|---|---|---|---|",
]
lines += [f"| {c['id']} | {c['kind']} | {c['name']} | {c['criterion']} | {c['observed']} | {mark(c)} |" for c in checks]
lines += ["", "## 미달 항목의 처리", ""]
if not must_fail and not ref_fail and not must_pending:
    lines.append("미달 항목 없음.")
for c in must_fail:
    lines.append(f"- **{c['id']} {c['name']} (필수 미달)**: 관측값 {c['observed']}. 원인을 확인하기 전에는 결과를 쓰지 않습니다.")
for c in must_pending:
    lines.append(f"- **{c['id']} {c['name']} (필수 미실행)**: {c['observed']}")
for c in ref_fail:
    if c.get("note"):
        lines.append(f"- **{c['id']} {c['name']} (참고 미달)**: {c['note']}")
    else:
        lines.append(f"- **{c['id']} {c['name']} (참고 미달)**: 관측값 {c['observed']}. 결과 해석의 한계로 `docs/decision_log.md`와 `SUMMARY.md`에 기록합니다.")
lines.append("")
(OUT / "validation_report.md").write_text("\n".join(lines), encoding="utf-8", newline="\n")
save_metrics("validation", {"checks": checks, "n_must_fail": len(must_fail), "n_must_pending": len(must_pending), "n_reference_fail": len(ref_fail)})
print("\n".join(lines))
# 필수 기준이 미실행이면 "검증됨" 이라고 말할 수 없습니다. 미달과 뜻이 다르므로 종료 코드를
# 2 로 구분하되, 0 으로 끝내지는 않습니다. 2026-12-07 까지는 미실행을 보고서 글로만 남기고
# 0 으로 끝냈습니다 - 재현성(V15)을 한 번도 안 돌린 상태에서도 통과로 읽혔습니다.
if must_fail:
    print("")
    print(f"필수 미달 {len(must_fail)}개 - 결과를 쓰지 않습니다. (종료 코드 1)")
    sys.exit(1)
if must_pending:
    print("")
    print(f"필수 미실행 {len(must_pending)}개 - 검증을 끝낸 것이 아닙니다. (종료 코드 2)")
    sys.exit(2)
sys.exit(0)
