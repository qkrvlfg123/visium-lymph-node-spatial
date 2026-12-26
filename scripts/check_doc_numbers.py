"""문서 수치 대조: README.md와 SUMMARY.md에 적은 숫자를 결과 파일·설정·재계산과 맞춰 봅니다.

하는 일: 문서에서 항목별로 **같은 자리를 뽑아** 실제 값과 비교합니다. 자리마다 정규식을 두고,
        그 자리가 여러 문서에 적혀 있으면 모두 같아야 합니다.
필요한 이유: 이 저장소의 문서는 results/metrics/*.json과 config.toml의 값을 글로 옮겨 적은 것입니다.
        분석을 다시 돌리거나 기준값을 고치고 문서를 그대로 두면 두 곳이 어긋난 채 남습니다.
        실제로 유닛 테스트 수(문서 18개, 실제 19개)와 참고 기준 수(SUMMARY 5개, 실제 7개)가
        어긋난 채 남아 있었고, 사람이 다시 읽어야 발견됐습니다.
규칙: 어긋난 자리가 하나라도 있으면 종료 코드 1로 끝납니다.
      커밋된 산출물에 출처가 없어 대조할 수 없는 자리는 UNCHECKABLE 에 **근거를 적어 선언하고**
      "대조 불가"로 보고합니다. 통과로 세지 않으므로 "43/43 통과"처럼 읽힐 수 없습니다.
      근거 없이 대조 불가로 끝난 자리가 있으면 종료 코드 2로 끝냅니다 - 그때는 검사를 끝낸 것이 아닙니다.
      선언된 자리의 문장이 문서에서 사라지면 자리를 못 찾은 것이므로 어긋남으로 셉니다.

    python scripts/check_doc_numbers.py
    python scripts/check_doc_numbers.py --selftest   # 일부러 틀리게 바꾸고 이 대조가 실패하는지
"""
import csv
import json
import re
import statistics
import subprocess
import sys
import tomllib
from pathlib import Path

# 출력을 파이프·파일로 넘기면 Windows 가 콘솔 기본 인코딩(cp949)을 잡아 '—'·'−' 를
# 찍다가 UnicodeEncodeError 로 죽습니다. 대조를 끝내지 못한 채 종료 코드 1 로 끝나므로
# "어긋난 자리가 있다" 와 구분되지 않습니다.
# 출력 인코딩을 utf-8 로 고정해 막습니다.
for _stream in (sys.stdout, sys.stderr):
    if hasattr(_stream, "reconfigure"):
        _stream.reconfigure(encoding="utf-8")

ROOT = Path(__file__).resolve().parents[1]


def read_text(rel):
    return (ROOT / rel).read_text(encoding="utf-8")


def read_json(rel):
    return json.loads(read_text(rel))


CFG = tomllib.loads(read_text("config.toml"))
M1 = read_json("results/metrics/step1_load.json")
M2 = read_json("results/metrics/step2_qc.json")
M3 = read_json("results/metrics/step3_normalize.json")
M4 = read_json("results/metrics/step4_cluster.json")
M5 = read_json("results/metrics/step5_spatial.json")
M6 = read_json("results/metrics/step6_moran.json")
VAL = read_json("results/metrics/validation.json")
SWEEP = read_json("results/stability_sweep.json")


def extract(places):
    """문서에서 같은 자리를 뽑습니다. 여러 문서·여러 군데에 적혀 있으면 모두 같아야 합니다.

    places: [(문서, 정규식)] — 같은 수치를 문서마다 다른 문장으로 적었으므로 정규식도 따로 둡니다.
    """
    found = []
    for doc, pattern in places:
        hits = re.findall(pattern, read_text(doc))
        if not hits:
            raise LookupError(f"{doc} 에서 이 자리를 찾지 못했습니다: {pattern}")
        for h in hits:
            found.append("|".join(h) if isinstance(h, tuple) else h)
    uniq = sorted(set(found))
    if len(uniq) > 1:
        raise LookupError(f"같은 자리의 값이 문서 안에서 서로 다릅니다: {' / '.join(uniq)}")
    return uniq[0]


# ---- 재계산 ----------------------------------------------------------------
def load_moran_all():
    """유전자별 Moran's I와 평균 발현량. 커밋된 CSV만 읽습니다(재분석하지 않습니다)."""
    I, expr = [], []
    with (ROOT / "results/moran_all_genes.csv").open(encoding="utf-8") as f:
        for row in csv.DictReader(f):
            I.append(float(row["I"]))
            expr.append(float(row["mean_expr"]))
    return I, expr


def spearman(a, b):
    """순위 상관. 같은 값이 여러 개면 평균 순위를 줍니다."""
    def ranks(xs):
        order = sorted(range(len(xs)), key=lambda i: xs[i])
        out = [0.0] * len(xs)
        i = 0
        while i < len(order):
            j = i
            while j + 1 < len(order) and xs[order[j + 1]] == xs[order[i]]:
                j += 1
            avg = (i + j) / 2 + 1
            for k in range(i, j + 1):
                out[order[k]] = avg
            i = j + 1
        return out

    ra, rb = ranks(a), ranks(b)
    ma, mb = statistics.fmean(ra), statistics.fmean(rb)
    num = sum((x - ma) * (y - mb) for x, y in zip(ra, rb))
    den = (sum((x - ma) ** 2 for x in ra) * sum((y - mb) ** 2 for y in rb)) ** 0.5
    return num / den


def expr_bin_stats():
    """발현량 10분위로 나눠, 분위별 I 중앙값과 분위 안의 순위 상관을 구합니다."""
    I, expr = load_moran_all()
    qs = statistics.quantiles(expr, n=10, method="inclusive")
    edges = [min(expr)] + qs + [max(expr)]
    medians, withins = [], []
    for i in range(10):
        lo, hi = edges[i], edges[i + 1]
        idx = [k for k in range(len(expr)) if (lo <= expr[k] <= hi if i == 9 else lo <= expr[k] < hi)]
        if len(idx) < 3:
            continue
        medians.append(statistics.median(I[k] for k in idx))
        withins.append(spearman([I[k] for k in idx], [expr[k] for k in idx]))
    return min(medians), max(medians), statistics.median(withins)


def spearman_above(floor):
    """평균 발현량이 floor 이상인 유전자만 모아 순위 상관을 구합니다."""
    I, expr = load_moran_all()
    idx = [k for k in range(len(expr)) if expr[k] >= floor]
    return spearman([I[k] for k in idx], [expr[k] for k in idx])


def unit_test_count():
    """유닛 테스트를 실제로 돌려 몇 개가 돌았는지 읽습니다."""
    r = subprocess.run([sys.executable, str(ROOT / "tests/test_stats.py")],
                       capture_output=True, text=True, encoding="utf-8", errors="replace")
    m = re.search(r"Ran (\d+) tests", (r.stdout or "") + (r.stderr or ""))
    if not m:
        raise LookupError("tests/test_stats.py 출력에서 테스트 수를 읽지 못했습니다")
    return m.group(1)


def selftest_counts():
    """역방향 시험의 사례 수와 그중 잡혀야 하는 수를 소스에서 셉니다.

    실제로 돌려 읽지 않는 이유: 그 시험이 사례마다 저장소를 복사해 이 대조를 다시 돌리므로,
    여기서 실행하면 서로를 부르는 꼴이 됩니다. 사례 수가 맞는지만 보면 충분합니다.
    """
    text = read_text("scripts/check_doc_numbers_selftest.py")
    ids = re.findall(r'\("C\d\d"', text)
    declared_false = len(re.findall(r"\), False\),", text))
    if not ids:
        raise LookupError("역방향 시험에서 사례를 세지 못했습니다")
    return len(ids), len(ids) - declared_false


def cluster_of_label(word):
    """config의 추정 이름에서 그 말이 들어간 클러스터 번호를 찾습니다."""
    hits = [k for k, v in CFG["cluster_labels"].items() if word in v]
    if len(hits) != 1:
        raise LookupError(f"'{word}' 가 들어간 클러스터가 {len(hits)}개입니다")
    return hits[0]


def same_frac(word):
    return M5["per_cluster_same_frac"][cluster_of_label(word)]


def kind_counts(kind):
    cs = [c for c in VAL["checks"] if c["kind"] == kind]
    return len(cs), sum(1 for c in cs if c["passed"] is False)


RD, SM = "README.md", "SUMMARY.md"


def both(pattern, summary_pattern=None):
    """같은 수치가 두 문서에 적혀 있을 때. 문장이 다르면 정규식을 따로 줍니다."""
    return [(RD, pattern), (SM, summary_pattern or pattern)]


def only(doc, pattern):
    return [(doc, pattern)]

# (항목, [(문서, 정규식)], 실제 값) — 실제 값은 문서에 적힌 표기까지 맞춘 문자열.
# 같은 수치를 README 와 SUMMARY 가 다른 문장으로 적은 자리가 있어 정규식을 문서마다 따로 둡니다.
CLAIMS = [
    ("spot 수", both(r"spot ([\d,]+)개 × 유전자"), lambda: f"{M1['n_spots']:,}"),
    ("유전자 수", both(r"× 유전자 ([\d,]+)개"), lambda: f"{M1['n_genes']:,}"),
    ("표 크기 표기(다른 형식)", only(SM, r"([\d,]+) spot × ([\d,]+) 유전자"),
     lambda: f"{M1['n_spots']:,}|{M1['n_genes']:,}"),
    ("0 의 비율", only(SM, r"표의 (\d+)%가 0"), lambda: f"{round((1 - M1['nonzero_frac']) * 100)}"),
    ("QC 로 제거한 spot", both(r"spot ([\d,]+)개를? 제거"), lambda: f"{M2['n_spots_before'] - M2['n_spots_after']:,}"),
    ("QC 후 spot", both(r"제거 → ([\d,]+)개", r"제거해 ([\d,]+)개"), lambda: f"{M2['n_spots_after']:,}"),
    ("QC 후 유전자", both(r", 유전자 ([\d,]+)개", r"유전자는 ([\d,]+)개가 남"),
     lambda: f"{M2['n_genes_after']:,}"),
    ("총량 배수", both(r"총량 ([\d.]+)배"), lambda: f"{M3['raw_total_max_over_min']:.1f}"),
    ("분산 몫 전", both(r"분산 몫 \*?\*?([\d.]+)%"), lambda: f"{M3['top10_var_share_before'] * 100:.1f}"),
    ("분산 몫 후", both(r"% → \*?\*?([\d.]+)%"), lambda: f"{M3['top10_var_share_after'] * 100:.1f}"),
    ("HVG 수", both(r"HVG ([\d,]+)"), lambda: f"{CFG['cluster']['n_hvg']:,}"),
    ("주성분 수", both(r"PC (\d+)"), lambda: str(CFG["cluster"]["n_pcs"])),
    ("클러스터 수", both(r"Leiden (?:클러스터 )?\*?\*?(\d+)개"), lambda: str(len(M4["cluster_sizes"]))),
    ("인접 동일 비율", both(r"비율 \*?\*?([\d.]+)%"), lambda: f"{M5['same_cluster_neighbor_frac'] * 100:.1f}"),
    ("무작위 기준선", both(r"무작위(?: 섞음)? ([\d.]+)%"), lambda: f"{M5['null_mean'] * 100:.1f}"),
    ("I > 0.3 유전자 수", both(r"I > 0\.3 ?인 유전자 \*?\*?(\d+)개"), lambda: str(M6["n_I_gt_0.3"])),
    ("최고 I", both(r"최고 \*?\*?([\d.]+) \(IGKC\)"), lambda: f"{M6['I_max']:.2f}"),
    ("최고 I 유전자", both(r"최고 \*?\*?[\d.]+ \((\w+)\)"),
     lambda: max(M6["manual_check"], key=lambda g: M6["manual_check"][g]["squidpy"])),
    ("T세포 구역 뭉침", only(RD, r"뭉침 ([\d.]+)\)"), lambda: f"{same_frac('T세포 구역'):.2f}"),
    ("형질세포 구역 뭉침", only(RD, r"MZB1, ([\d.]+)\)"), lambda: f"{same_frac('형질세포'):.2f}"),
    ("림프동 뭉침", only(RD, r"LYVE1, ([\d.]+)\)"), lambda: f"{same_frac('림프동'):.2f}"),
    ("필수 기준 수", both(r"필수(?: 기준)? ?(\d+)개"), lambda: str(kind_counts("필수")[0])),
    ("필수 미달 수", only(RD, r"필수 \d+개는 미달 (\d+)개"), lambda: str(kind_counts("필수")[1])),
    ("참고 기준 수", both(r"참고 \*?\*?(\d+)개 중", r"참고 기준 (\d+)개:"), lambda: str(kind_counts("참고")[0])),
    ("참고 미달 수", both(r"참고 \*?\*?\d+개 중 (\d+)개는 미달", r"(\d+)개 미달"),
     lambda: str(kind_counts("참고")[1])),
    ("참고 통과 수", only(SM, r"참고 기준 \d+개: (\d+)개 통과"),
     lambda: str(kind_counts("참고")[0] - kind_counts("참고")[1])),
    ("V13 상관", only(RD, r"상관 ([\d.]+)\)"), lambda: f"{M6['I_mean_expr_spearman']:.2f}"),
    ("분위별 I 중앙값", only(RD, r"분위별 I 중앙값 (−[\d.]+) → ([\d.]+)"),
     lambda: "−{:.3f}|{:.3f}".format(abs(expr_bin_stats()[0]), expr_bin_stats()[1])),
    ("분위 안 상관 중앙값", only(RD, r"분위 \*?\*?안\*?\*?의 상관 중앙값은 ([\d.]+)"),
     lambda: f"{expr_bin_stats()[2]:.2f}"),
    ("발현량 바닥별 상관", only(RD, r"전체 ([\d.]+), 바닥 1\.0 에서 ([\d.]+), 바닥 2\.0 에서 ([\d.]+)"),
     lambda: "{:.2f}|{:.2f}|{:.2f}".format(M6["I_mean_expr_spearman"], spearman_above(1.0), spearman_above(2.0))),
    ("대조군 대비 백분위 중앙", only(RD, r"백분위 중앙 ([\d.]+)%"), lambda: f"{M6['matched_pct_top_median'] * 100:.1f}"),
    ("대조군보다 낮은 유전자", only(RD, r"대조군보다 낮은 유전자 (\d+)개"), lambda: str(M6["matched_pct_top_below_half"])),
    ("보정 전 리보솜 수", only(RD, r"리보솜 (\d+)개"), lambda: str(M6["bias_top_n_ribo"])),
    ("보정 후 리보솜 수", only(RD, r"리보솜 \d+개가 \*?\*?(\d+)개"), lambda: str(M6["matched_top_n_ribo"])),
    ("원래 상위와 겹친 수", only(RD, r"\*?\*?(\d+)개만\*?\*? 겹"), lambda: str(M6["matched_top_overlap_raw"])),
    ("해상도 전수 개수", only(RD, r"해상도 (\d+)가지"), lambda: str(len(SWEEP))),
    ("V08 을 넘는 해상도", only(RD, r"해상도 ([\d.]+) 만 V08"),
     lambda: "/".join(str(r["resolution"]) for r in SWEEP if r["V08"])),
    ("그때의 V09 값", only(RD, r"그때도 V09 는 ([\d.]+)"),
     lambda: "{:.3f}".format(next(r["pcs_ari_min"] for r in SWEEP if r["V08"]))),
    ("유닛 테스트 수", only(RD, r"유닛 테스트 (\d+)개"), unit_test_count),
    # 이 대조 자체를 설명하는 수치도 자리로 둡니다. 항목을 늘리고 문서를 안 고치면 어긋나므로.
    ("대조 자리 수", only(RD, r"대조 (\d+)자리"),
     lambda: str(len(CLAIMS) + len(UNCHECKABLE) + len(derived_checks()))),
    ("역방향 사례 수", only(RD, r"역방향 시험 (\d+)가지"), lambda: str(selftest_counts()[0])),
    ("역방향 검출 수", only(RD, r"(\d+)가지 중 (\d+)가지가 잡히고"),
     lambda: "{}|{}".format(*selftest_counts())),
]

# 커밋된 산출물에 출처가 없어 대조할 수 없는 자리. 통과로 세지 않습니다.
UNCHECKABLE = [
    ("백분위로 바꿨을 때의 상관", only(RD, r"상관이 \*?\*?([\d.]+)\*?\*? 이 되어"),
     "step6_moran.py 가 전체 유전자로 계산하지만 지표로 저장하지 않습니다. "
     f"CSV 에 담긴 상위 {CFG['moran']['n_matched_export']}개로 다시 재면 모집단이 달라 다른 값이 나옵니다. "
     "파이프라인을 고쳐 지표로 남기면 대조할 수 있으나, 코드를 바꾸면 재현성(V15)이 미실행이 됩니다."),
    ("데이터 크기", only(RD, r"약 (\d+)MB"),
     "내려받는 파일 크기는 결과 파일에 적히지 않습니다. 실제로 내려받아 봐야 압니다."),
    ("실행 시간", only(RD, r"약 (\d+)분 걸"),
     "실행 시간은 컴퓨터마다 다르고 결과 파일에 적히지 않습니다. 실제로 돌려 봐야 압니다."),
]


def derived_checks():
    """문서가 적은 '만약 이렇게 하면' 주장을 산출물로 다시 계산해 봅니다."""
    out = []
    # "기준값을 0.60 으로 내리면 셋 다 통과한다" (README) — 실제로 그렇게 되는지 셉니다.
    # 이 문장은 README 두 곳에 있으므로 두 곳의 값이 같은지도 함께 봅니다.
    try:
        written = extract(only(RD, r"기준값을 ([\d.]+) 으로 내리면"))
    except LookupError as e:
        out.append(("기준값 주장", str(e), False))
        return out
    t = float(written)
    base = next(r for r in SWEEP if r["resolution"] == CFG["cluster"]["resolution"])
    ok = base["seed_ari_mean"] >= t and base["pcs_ari_min"] >= t and M6["I_mean_expr_spearman"] <= t
    out.append((f"기준값 {written} 로 내리면 V08·V09·V13 통과",
                f"V08 {base['seed_ari_mean']:.3f}, V09 {base['pcs_ari_min']:.3f}, V13 {M6['I_mean_expr_spearman']:.3f}", ok))
    return out


def run():
    rows = []
    for name, places, actual in CLAIMS:
        try:
            written, real = extract(places), actual()
            rows.append((name, "통과" if written == real else "어긋남", f"문서 {written} / 실제 {real}"))
        except Exception as e:  # 자리를 못 찾은 것도 어긋남으로 셉니다(문장이 바뀐 것이므로)
            rows.append((name, "어긋남", str(e)))
    for name, places, reason in UNCHECKABLE:
        try:
            written = extract(places)
            if not (reason or "").strip():  # 근거 없이 대조를 건너뛸 수는 없습니다
                rows.append((name, "미선언", f"문서 {written} — 대조할 수 없는 근거가 적혀 있지 않습니다"))
            else:
                rows.append((name, "대조 불가", f"문서 {written} — {reason}"))
        except Exception as e:
            rows.append((name, "어긋남", str(e)))
    for name, observed, ok in derived_checks():
        rows.append((name, "통과" if ok else "어긋남", observed))

    width = max(len(n) for n, _, _ in rows) + 2
    print("문서 수치 대조 (README.md, SUMMARY.md)")
    for name, mark, detail in rows:
        print(f"  {mark:<6} {name:<{width}} {detail}")
    bad = [r for r in rows if r[1] == "어긋남"]
    pend = [r for r in rows if r[1] == "대조 불가"]
    undecl = [r for r in rows if r[1] == "미선언"]
    print(f"\n{len(rows) - len(bad) - len(pend) - len(undecl)}/{len(rows)} 통과, "
          f"어긋남 {len(bad)}개, 대조 불가 {len(pend)}개(근거를 적어 선언한 자리)")
    if bad:
        print("문서와 실제가 어긋났습니다. 실제 값이 맞으면 문서를 고치고, 문서가 맞으면 결과 파일을 확인합니다. (종료 코드 1)")
        return 1
    if undecl:
        print("근거 없이 대조를 건너뛴 자리가 있습니다. 검사를 끝낸 것이 아닙니다. (종료 코드 2)")
        return 2
    return 0


if __name__ == "__main__":
    if "--selftest" in sys.argv:
        from check_doc_numbers_selftest import main as selftest_main
        sys.exit(selftest_main())
    sys.exit(run())
