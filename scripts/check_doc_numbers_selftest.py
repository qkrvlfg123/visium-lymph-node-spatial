"""문서 수치 대조의 역방향 시험: 일부러 틀리게 바꾸고 대조가 실패하는지 봅니다.

하는 일: 저장소를 임시 폴더로 복사해 한 군데씩 바꾸고 `check_doc_numbers.py`를 돌려,
        **실패해야 할 때 실패하는지** 확인합니다.
필요한 이유: 통과만 확인하면 대조가 아무것도 보고 있지 않아도 모릅니다. 정규식이 느슨해 엉뚱한
        자리를 집거나, 자리를 아예 못 찾고도 통과로 끝나는 경우를 이 시험이 잡습니다.
        실제로 처음 쓴 정규식 네 개가 여러 자리를 한꺼번에 집었고, 그것을 이 방식으로 찾았습니다.
규칙: 잡혀야 하는 사례가 잡히지 않으면 종료 코드 1로 끝납니다. 잡히지 않는 것이 맞는 사례는
      근거를 적어 둡니다(커밋된 산출물에 출처가 없는 자리).

    python scripts/check_doc_numbers.py --selftest
"""
import json
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
COPY = ["README.md", "SUMMARY.md", "config.toml", "scripts", "results", "tests", "docs"]


def sub(rel, old, new):
    """파일에서 문자열 하나를 바꿉니다. 그 문자열이 정확히 한 번 나와야 합니다."""
    def apply(d):
        f = d / rel
        text = f.read_text(encoding="utf-8")
        n = text.count(old)
        if n != 1:
            raise AssertionError(f"{rel} 에서 '{old[:30]}' 이 {n}번 나옵니다(1번이어야 바꿀 수 있습니다)")
        f.write_text(text.replace(old, new), encoding="utf-8", newline="\n")
    return apply


def edit_json(rel, fn):
    def apply(d):
        f = d / rel
        data = json.loads(f.read_text(encoding="utf-8"))
        fn(data)
        f.write_text(json.dumps(data, ensure_ascii=False), encoding="utf-8", newline="\n")
    return apply


def set_bin_expr(d):
    """재계산이 쓰는 CSV 를 건드립니다. 평균 발현량 열을 뒤집어 상관을 바꿉니다."""
    f = d / "results/moran_all_genes.csv"
    lines = f.read_text(encoding="utf-8").splitlines()
    head, rows = lines[0], lines[1:]
    cols = [r.split(",") for r in rows]
    exprs = [c[-1] for c in cols][::-1]
    for c, e in zip(cols, exprs):
        c[-1] = e
    f.write_text("\n".join([head] + [",".join(c) for c in cols]) + "\n", encoding="utf-8", newline="\n")


# (번호, 무엇을 바꾸는지, 바꾸는 방법, 잡혀야 하는지)
CASES = [
    ("C01", "README 의 spot 수", sub("README.md", "spot 4,035개", "spot 4,000개"), True),
    ("C02", "결과 파일의 spot 수", edit_json("results/metrics/step1_load.json", lambda d: d.update(n_spots=4000)), True),
    ("C03", "SUMMARY 의 유전자 수", sub("SUMMARY.md", "× 유전자 36,601개", "× 유전자 36,000개"), True),
    ("C04", "README 의 QC 후 유전자 수", sub("README.md", ", 유전자 19,812개", ", 유전자 19,000개"), True),
    ("C05", "SUMMARY 의 QC 후 유전자 수", sub("SUMMARY.md", "유전자는 19,812개가 남았습니다", "유전자는 19,000개가 남았습니다"), True),
    ("C06", "결과 파일의 총량 배수", edit_json("results/metrics/step3_normalize.json", lambda d: d.update(raw_total_max_over_min=12.4)), True),
    ("C07", "config 의 HVG 수", sub("config.toml", "n_hvg = 2000", "n_hvg = 3000"), True),
    ("C08", "config 의 주성분 수", sub("config.toml", "n_pcs = 30", "n_pcs = 40"), True),
    ("C09", "클러스터 하나를 지움", edit_json("results/metrics/step4_cluster.json", lambda d: d["cluster_sizes"].pop("9")), True),
    ("C10", "결과 파일의 인접 동일 비율", edit_json("results/metrics/step5_spatial.json", lambda d: d.update(same_cluster_neighbor_frac=0.62)), True),
    ("C11", "결과 파일의 무작위 기준선", edit_json("results/metrics/step5_spatial.json", lambda d: d.update(null_mean=0.2)), True),
    ("C12", "I > 0.3 유전자 수", edit_json("results/metrics/step6_moran.json", lambda d: d.update(**{"n_I_gt_0.3": 200})), True),
    ("C13", "최고 I 값", edit_json("results/metrics/step6_moran.json", lambda d: d.update(I_max=0.81)), True),
    ("C14", "최고 I 유전자(CCL21 을 1 위로)",
     edit_json("results/metrics/step6_moran.json", lambda d: d["manual_check"]["CCL21"].update(squidpy=0.99)), True),
    ("C15", "클러스터별 뭉침 값", edit_json("results/metrics/step5_spatial.json", lambda d: d["per_cluster_same_frac"].update({"1": 0.42})), True),
    ("C16", "config 의 클러스터 이름(T세포 구역을 없앰)",
     sub("config.toml", '"1" = "1 T세포 구역"', '"1" = "1 미정"'), True),
    ("C17", "필수 기준 하나를 참고로 바꿈",
     edit_json("results/metrics/validation.json", lambda d: d["checks"][0].update(kind="참고")), True),
    ("C18", "참고 기준 하나를 미달로 바꿈",
     edit_json("results/metrics/validation.json",
               lambda d: next(c for c in d["checks"] if c["kind"] == "참고" and c["passed"]).update(passed=False)), True),
    ("C19", "V13 상관값", edit_json("results/metrics/step6_moran.json", lambda d: d.update(I_mean_expr_spearman=0.41)), True),
    ("C20", "재계산이 쓰는 CSV 의 발현량 열을 뒤집음", set_bin_expr, True),
    ("C21", "백분위 중앙값", edit_json("results/metrics/step6_moran.json", lambda d: d.update(matched_pct_top_median=0.70)), True),
    ("C22", "리보솜 개수", edit_json("results/metrics/step6_moran.json", lambda d: d.update(bias_top_n_ribo=50)), True),
    ("C23", "해상도 전수에서 한 줄 지움", edit_json("results/stability_sweep.json", lambda d: d.pop()), True),
    ("C24", "해상도 0.6 의 V08 판정을 뒤집음",
     edit_json("results/stability_sweep.json",
               lambda d: next(r for r in d if r["resolution"] == 0.6).update(V08=False)), True),
    ("C25", "유닛 테스트 하나를 지움",
     sub("tests/test_stats.py", "def test_two_nodes_opposite_is_minus_one",
         "def _skipped_two_nodes_opposite_is_minus_one"), True),
    ("C26", "README 의 유닛 테스트 수", sub("README.md", "유닛 테스트 19개 (데이터", "유닛 테스트 20개 (데이터"), True),
    ("C27", "'기준값을 0.60 으로 내리면 통과' 주장을 0.40 으로 바꿈",
     sub("README.md", "기준값을 0.60 으로 내리면 셋 다 통과하지만",
         "기준값을 0.40 으로 내리면 셋 다 통과하지만"), True),
    ("C28", "대조 불가로 선언한 자리의 문장을 바꿈",
     sub("README.md", "이 되어 통과합니다", "가 된다고 봅니다"), True),
    ("C29", "대조 불가로 선언한 값 자체(0.003)",
     sub("README.md", "상관이 **0.003**", "상관이 **0.300**"), False),
    # 출처가 커밋돼 있지 않아 대조할 수 없다고 선언한 자리입니다. 바꿔도 걸리지 않는 것이 맞습니다.
    ("C30", "데이터 크기(약 39MB)", sub("README.md", "약 39MB", "약 80MB"), False),
    # 내려받아 봐야 아는 값이라 결과 파일에 없습니다.
]


def main():
    results = []
    for cid, what, mutate, should in CASES:
        with tempfile.TemporaryDirectory(prefix="visium-doc-") as tmp:
            d = Path(tmp)
            for rel in COPY:
                src = ROOT / rel
                if src.is_dir():
                    shutil.copytree(src, d / rel)
                else:
                    shutil.copy2(src, d / rel)
            try:
                mutate(d)
            except AssertionError as e:
                results.append((cid, f"{what} — 바꾸지 못함: {e}", False, should))
                continue
            r = subprocess.run([sys.executable, str(d / "scripts/check_doc_numbers.py")],
                               capture_output=True, text=True, encoding="utf-8", errors="replace")
            results.append((cid, what, r.returncode != 0, should))

    width = max(len(w) for _, w, _, _ in results) + 2
    print("역방향 시험 — 일부러 바꾸고 문서 수치 대조가 실패하는지 확인\n")
    wrong = 0
    for cid, what, caught, should in results:
        if caught != should:
            wrong += 1
        mark = " " if caught == should else "!"
        note = "" if should else " (잡히지 않는 것이 맞음)"
        print(f"{mark} {cid}  {what:<{width}} {'잡힘' if caught else '안 잡힘'}{note}")

    expected = sum(1 for c in CASES if c[3])
    caught_n = sum(1 for r in results if r[2])
    print(f"\n{len(CASES)}개 중 {caught_n}개를 대조가 잡아냈다(잡혀야 하는 것 {expected}개). 기대와 다른 사례 {wrong}개.")
    if wrong:
        print("기대와 다른 사례가 있습니다. 대조가 보고 있어야 할 것을 놓치고 있습니다. (종료 코드 1)")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
