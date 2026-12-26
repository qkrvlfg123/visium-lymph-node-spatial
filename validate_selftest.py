"""검증 도구의 역방향 시험.

하는 일: 지표 파일(results/metrics/*.json)과 문서를 임시 폴더로 복사해 값을 하나씩 일부러
        어긋나게 바꾸고, 그 폴더에서 scripts/validate.py를 돌려 판정이 바뀌는지 확인합니다.
필요한 이유: 기준이 통과로 나오는 것만으로는 그 기준이 무언가를 실제로 걸러내는지 알 수 없습니다.
            바꿔도 판정이 그대로인 기준은 아무것도 덮지 못하는 기준입니다.
규칙: 기대한 판정으로 바뀌지 않은 기준이 하나라도 있으면 종료 코드 1로 끝납니다.
      원본 results/와 문서는 바꾸지 않습니다. 데이터를 읽지 않으므로 몇 초 안에 끝납니다.
      이 파일은 scripts/ 밖에 둡니다. scripts/ 안에 두면 코드 지문이 바뀌어 V15가 미실행으로 돌아갑니다.

사용법: .venv\\Scripts\\python.exe validate_selftest.py
"""
import json
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent
DOCS = ["SUMMARY.md", "STORY.md", "docs/qa_notes.md", "docs/decision_log.md", "docs/analysis_plan.md"]


def metric(tmp, name):
    return tmp / "results" / "metrics" / f"{name}.json"


def edit_metric(tmp, name, fn):
    p = metric(tmp, name)
    d = json.loads(p.read_text(encoding="utf-8"))
    fn(d)
    p.write_text(json.dumps(d, ensure_ascii=False, indent=2), encoding="utf-8")


def break_v01(tmp):
    edit_metric(tmp, "step1_load", lambda d: d.update(sha256_matrix_match=False))


def break_v03(tmp):
    def f(d):
        d["missing"]["x_nan"] = 5
    edit_metric(tmp, "step1b_audit", f)


def break_v04(tmp):
    edit_metric(tmp, "step2_qc", lambda d: d.update(removed_frac=0.5))


def break_v05(tmp):
    edit_metric(tmp, "step3_normalize", lambda d: d.update(norm_total_rel_spread=0.5))


def break_v06(tmp):
    edit_metric(tmp, "step5_spatial", lambda d: d.update(same_cluster_neighbor_frac=0.01))


def break_v07(tmp):
    """알려진 표지 묶음들이 모두 같은 클러스터를 가리키게 바꿉니다."""
    def f(d):
        for k in d["marker_set_top_cluster"]:
            d["marker_set_top_cluster"][k] = "0"
    edit_metric(tmp, "step4_cluster", f)


def break_v07b(tmp):
    """이름을 붙인 클러스터의 대표 유전자 목록을 비운다 → 이름표의 근거가 사라져야 합니다."""
    def f(d):
        for k in d["top_markers"]:
            d["top_markers"][k] = []
    edit_metric(tmp, "step4_cluster", f)


def break_v08(tmp):
    """참고 기준이라 지금은 미달입니다. 반대 방향으로(통과 쪽으로) 바꿔 판정이 따라오는지 봅니다."""
    edit_metric(tmp, "step4_cluster", lambda d: d.update(seed_ari_mean=0.95, seed_ari_min=0.93))


def break_v10(tmp):
    edit_metric(tmp, "step6_moran", lambda d: d.update(manual_max_abs_diff=0.1))


def break_v11(tmp):
    edit_metric(tmp, "step6_moran", lambda d: d.update(shuffle_max_abs=0.5))


def break_v12(tmp):
    edit_metric(tmp, "step6_moran", lambda d: d.update(perm_top_sig_frac=0.1))


def break_v13(tmp):
    """참고 기준이라 지금은 미달입니다. 상관을 낮춰 판정이 따라오는지 봅니다."""
    edit_metric(tmp, "step6_moran", lambda d: d.update(I_mean_expr_spearman=0.10))


def break_v13b(tmp):
    """상위 SVG 가운데 발현량 맞춘 대조군보다 I 가 낮은 유전자가 많다고 바꿉니다."""
    edit_metric(tmp, "step6_moran", lambda d: d.update(matched_pct_top_below_half=30,
                                                       matched_pct_top_median=0.42))


def break_v13c(tmp):
    """발현량 보정 상위 목록이 한 분위에 쏠렸다고 바꿉니다 → 보정이 듣지 않는 상태."""
    edit_metric(tmp, "step6_moran", lambda d: d.update(matched_top_bin_spread=60))


def break_v15(tmp):
    """클러스터 라벨 해시를 바꿉니다 → 저장된 2회 실행 비교가 지금 결과와 달라 미실행이 되어야 합니다."""
    edit_metric(tmp, "step4_cluster", lambda d: d.update(cluster_labels_sha256="0" * 64))


def break_v16(tmp):
    def f(d):
        d["bias"]["edge_interior_counts_ratio"] = 2.0
    edit_metric(tmp, "step1b_audit", f)


def break_v17(tmp):
    """문서에 적힌 핵심 수치 하나를 다른 값으로 바꿉니다 → 지표 파일과 어긋나야 합니다."""
    m2 = json.loads(metric(tmp, "step2_qc").read_text(encoding="utf-8"))
    removed = f"{m2['n_spots_before'] - m2['n_spots_after']}개"
    p = tmp / "SUMMARY.md"
    text = p.read_text(encoding="utf-8")
    assert removed in text, f"바꿀 수치를 문서에서 찾지 못함: {removed}"
    p.write_text(text.replace(removed, "9999개"), encoding="utf-8")


CASES = [
    ("V01", "원본 해시 일치를 거짓으로", break_v01, "미달"),
    ("V03", "결측 count 를 5개로", break_v03, "미달"),
    ("V04", "QC 제거 비율을 50%로", break_v04, "미달"),
    ("V05", "정규화 편차를 0.5로", break_v05, "미달"),
    ("V06", "이웃 일치 비율을 0.01로", break_v06, "미달"),
    ("V07", "표지 묶음이 모두 한 클러스터를 가리키게", break_v07, "미달"),
    ("V07b", "대표 유전자 목록을 비움", break_v07b, "미달"),
    ("V08", "시드 ARI 를 0.95로 올림(참고 미달 → 통과)", break_v08, "통과"),
    ("V10", "직접 계산과의 차이를 0.1로", break_v10, "미달"),
    ("V11", "위치 셔플 I 를 0.5로", break_v11, "미달"),
    ("V12", "순열 유의 비율을 10%로", break_v12, "미달"),
    ("V13", "발현량 순위상관을 0.10으로 낮춤(참고 미달 → 통과)", break_v13, "통과"),
    ("V13b", "대조군보다 낮은 상위 유전자를 30개로", break_v13b, "미달"),
    ("V13c", "보정 상위 목록을 한 분위로 쏠리게", break_v13c, "미달"),
    ("V15", "클러스터 라벨 해시를 바꿈", break_v15, "미실행"),
    ("V16", "가장자리 count 비를 2.0으로", break_v16, "미달"),
    ("V17", "문서의 핵심 수치 하나를 바꿈", break_v17, "미달"),
]


def exit_code(tmp):
    """임시 폴더에서 검증을 돌리고 (종료 코드, 크래시 여부) 를 돌려줍니다.

    크래시를 따로 돌려주는 이유: 종료 코드는 기준 미달일 때도 0 이 아니므로, 검증이
    예외로 죽은 것과 미달로 끝난 것이 같은 숫자로 보입니다. 2026-12-26 에 실제로 그랬습니다 -
    validate.py 가 출력 인코딩 때문에 UnicodeEncodeError 로 죽으면서 E00(바꾸지 않은 상태)
    이 1 을 받아 "덮이지 않은 기준" 으로 보고됐고, 원인은 기준이 아니라 크래시였습니다.
    """
    proc = subprocess.run([sys.executable, str(tmp / "scripts" / "validate.py")], cwd=str(tmp),
                          capture_output=True, text=True, encoding="utf-8", errors="replace")
    crashed = "Traceback (most recent call last)" in (proc.stderr or "")
    return proc.returncode, crashed


def exit_code_cases(base, works):
    """종료 코드 자체를 시험합니다.

    기준별 판정(위 CASES)과 전체 종료 코드는 다른 것입니다. 2026-12-07 까지 검증은
    필수 기준이 "미실행" 이어도 종료 코드 0 으로 끝났습니다. 보고서 글에는 미실행이라고
    적히지만, 종료 코드만 보는 쪽에서는 통과로 읽혔습니다. 그래서 종료 코드도 시험합니다.

    대조를 함께 봅니다. 바꾸지 않은 상태가 0 으로 끝나는지도 확인해야 변조를 잡았다는
    말이 성립합니다.
    """
    rows = []
    cases = [
        ("E00 바꾸지 않은 상태", None, 0),
        ("E01 필수 미달(V01 원본 해시 불일치)", break_v01, 1),
        ("E02 필수 미실행(V15 코드 지문 불일치)", break_v15, 2),
    ]
    for name, breaker, want in cases:
        work = Path(tempfile.mkdtemp(prefix="vln_selftest_exit_"))
        works.append(work)
        shutil.copytree(base, work, dirs_exist_ok=True)
        if breaker is not None:
            breaker(work)
        got, crashed = exit_code(work)
        rows.append((name, want, got, got == want and not crashed, crashed))
    return rows

def prepare(dst):
    dst.mkdir(parents=True, exist_ok=True)
    shutil.copy(ROOT / "config.toml", dst / "config.toml")
    shutil.copy(ROOT / "run_all.py", dst / "run_all.py")
    shutil.copytree(ROOT / "scripts", dst / "scripts")
    (dst / "results" / "metrics").mkdir(parents=True)
    for p in (ROOT / "results" / "metrics").glob("*.json"):
        shutil.copy(p, dst / "results" / "metrics" / p.name)
    shutil.copy(ROOT / "results" / "reproducibility.json", dst / "results" / "reproducibility.json")
    (dst / "docs").mkdir()
    for rel in DOCS:
        shutil.copy(ROOT / rel, dst / rel)


def judge(tmp, cid):
    """임시 폴더에서 검증을 돌리고 해당 기준의 판정을 돌려줍니다.

    검증이 판정 파일을 남기지 못하면(불러오기 실패·예외 등) "오류" 를 돌려줍니다.
    돌리기 전에 이전 판정 파일을 지웁니다. 지우지 않으면 검증이 죽어도 직전 판정이
    그대로 읽혀 "통과" 로 오인됩니다.
    종료 코드는 기준 미달일 때도 0 이 아니므로 크래시 판별에 쓰지 않습니다.
    """
    out = metric(tmp, "validation")
    out.unlink(missing_ok=True)
    proc = subprocess.run([sys.executable, str(tmp / "scripts" / "validate.py")], cwd=str(tmp),
                          capture_output=True, text=True, encoding="utf-8", errors="replace")
    if not out.exists():
        tail = [ln for ln in (proc.stderr or proc.stdout or "").splitlines() if ln.strip()]
        print(f"  [오류] {cid}: 검증이 판정 파일을 남기지 못했습니다 (exit {proc.returncode})"
              + (f" — {tail[-1][:120]}" if tail else ""))
        return "오류"
    checks = json.loads(out.read_text(encoding="utf-8"))["checks"]
    for c in checks:
        if c["id"] == cid:
            return "미실행" if c["passed"] is None else ("통과" if c["passed"] else "미달")
    return "기준 없음"


def main():
    base = Path(tempfile.mkdtemp(prefix="vln_selftest_base_"))
    works = []
    try:
        prepare(base)
        rows = []
        for cid, desc, breaker, expect in CASES:
            work = Path(tempfile.mkdtemp(prefix="vln_selftest_"))
            works.append(work)
            shutil.copytree(base, work, dirs_exist_ok=True)
            before = judge(work, cid)
            breaker(work)
            after = judge(work, cid)
            rows.append((cid, desc, before, after, expect, after == expect and after != before))

        width = max(len(d) for _, d, *_ in rows)
        print("검증 도구 역방향 시험: 값을 일부러 어긋나게 바꿨을 때의 판정\n")
        print(f"{'ID':5s} {'바꾼 내용':{width}s} {'원래':5s} {'기대':5s} {'관측':5s} 결과")
        for cid, desc, before, after, expect, ok in rows:
            print(f"{cid:5s} {desc:{width}s} {before:5s} {expect:5s} {after:5s} {'OK' if ok else '덮이지 않음'}")
        exit_rows = exit_code_cases(base, works)
        print("")
        print("전체 종료 코드(기준별 판정과 별개로, 0 이 아니어야 하는 경우)")
        for name, want, got, ok, crashed in exit_rows:
            verdict = "OK" if ok else ("크래시" if crashed else "어긋남")
            print(f"  {name:40s} 기대 {want}  관측 {got}  {verdict}")

        bad = [r[0] for r in rows if not r[5]]
        bad += [n.split()[0] for n, _, _, ok, _ in exit_rows if not ok]
        print(f"\n{len(rows)}개 중 {len(rows) - len(bad)}개가 기대대로 바뀜. 덮이지 않은 기준 {len(bad)}개"
              + (": " + ", ".join(bad) if bad else "."))
        return 1 if bad else 0
    finally:
        shutil.rmtree(base, ignore_errors=True)
        for w in works:
            shutil.rmtree(w, ignore_errors=True)


if __name__ == "__main__":
    sys.exit(main())
