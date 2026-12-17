#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""직접 구현한 통계 함수의 유닛 테스트.

왜 따로 두는가
--------------
저장소의 다른 검사(`validate.py`, `validate_selftest.py`)는 **분석 결과**가 기준을
넘는지 봅니다. 그건 데이터가 있어야 돌고, 식이 틀렸을 때 어느 함수가 틀렸는지 가리켜
주지 않습니다. 이 파일은 데이터 없이 **함수 단위**로 봅니다.

Moran's I는 작은 격자에서 손으로 계산할 수 있습니다. 기대값을 구현에서 가져오면 아무것도
검증하지 못하므로, 아래 값은 전부 식에 넣어 손으로 구했습니다(주석에 과정을 적어 둠).

실행
  python tests/test_stats.py
  python tests/test_stats.py --reverse   # 검사가 실제로 무엇을 막는지
"""
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

try:
    sys.stdout.reconfigure(encoding="utf-8")
except AttributeError:
    pass

import numpy as np                      # noqa: E402
import common as K                      # noqa: E402


def orig_fingerprint_of(root, mod):
    """같은 파일 묶음을 같은 순서로 다시 해싱해 지문 계산이 결정적인지 봅니다."""
    import hashlib
    files = [root / "config.toml", root / "run_all.py", root / "scripts" / "common.py",
             *sorted((root / "scripts").glob("step*.py"))]
    h = hashlib.sha256()
    for f in files:
        h.update(f.name.encode("utf-8"))
        h.update(f.read_bytes().replace(b"\r\n", b"\n"))
    return h.hexdigest()


def chain_w(n):
    """n개 노드를 한 줄로 이은 뒤 행 정규화한 가중치 행렬."""
    A = np.zeros((n, n))
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = 1.0
    return A / A.sum(axis=1, keepdims=True)


class TestMoranHandComputed(unittest.TestCase):
    """손으로 계산한 값과 맞추는 검사."""

    def test_two_nodes_opposite_is_minus_one(self):
        """노드 2개, x = [1, -1], w = [[0,1],[1,0]].

        z = [1, -1] (평균 0) · W.sum() = 2 · w@z = [-1, 1]
        z@(w@z) = 1(-1) + (-1)(1) = -2 · z@z = 2
        I = (2/2) * (-2/2) = -1
        """
        x = np.array([1.0, -1.0])
        w = np.array([[0.0, 1.0], [1.0, 0.0]])
        self.assertAlmostEqual(K.moran_manual(x, w), -1.0, places=12)

    def test_four_node_chain_two_blocks_is_one_half(self):
        """한 줄 4개, x = [1, 1, -1, -1], 행 정규화.

        W = [[0,1,0,0], [.5,0,.5,0], [0,.5,0,.5], [0,0,1,0]] · W.sum() = 4
        z = [1, 1, -1, -1] · W@z = [1, 0, 0, -1]
        z@(W@z) = 1 + 0 + 0 + 1 = 2 · z@z = 4
        I = (4/4) * (2/4) = 0.5
        """
        x = np.array([1.0, 1.0, -1.0, -1.0])
        self.assertAlmostEqual(K.moran_manual(x, chain_w(4)), 0.5, places=12)

    def test_four_node_chain_checkerboard_is_minus_one(self):
        """같은 격자에 x = [1, -1, 1, -1].

        W@z = [-1, 1, -1, 1] · z@(W@z) = -1 -1 -1 -1 = -4 · z@z = 4
        I = (4/4) * (-4/4) = -1
        """
        x = np.array([1.0, -1.0, 1.0, -1.0])
        self.assertAlmostEqual(K.moran_manual(x, chain_w(4)), -1.0, places=12)

    def test_row_normalised_weight_drops_the_leading_factor(self):
        """행 정규화하면 W.sum() = N 이라 (N / W.sum()) 항이 1이 됩니다."""
        w = chain_w(6)
        self.assertAlmostEqual(w.sum(), 6.0, places=12)
        x = np.array([3.0, 1.0, 4.0, 1.0, 5.0, 9.0])
        z = x - x.mean()
        self.assertAlmostEqual(K.moran_manual(x, w), float(z @ (w @ z) / (z @ z)),
                               places=12)


class TestMoranProperties(unittest.TestCase):
    """식에서 따라 나오는 성질. 구현이 어긋나면 깨짐."""

    def setUp(self):
        self.w = chain_w(8)
        self.x = np.array([2.0, 5.0, 1.0, 7.0, 3.0, 9.0, 4.0, 6.0])

    def test_invariant_under_shift_and_scale(self):
        """I(a·x + b) = I(x) (a ≠ 0). 평균을 빼고 분산으로 나누므로 그래야 함."""
        base = K.moran_manual(self.x, self.w)
        for a, b in ((1.0, 100.0), (7.0, 0.0), (-3.0, 11.0), (0.001, -5.0)):
            self.assertAlmostEqual(K.moran_manual(a * self.x + b, self.w), base,
                                   places=10, msg=f"a={a} b={b}")

    def test_bounded_near_plus_minus_one_on_row_normalised_weights(self):
        rng = np.random.default_rng(0)
        for _ in range(200):
            v = rng.normal(size=8)
            i = K.moran_manual(v, self.w)
            self.assertGreater(i, -1.5)
            self.assertLess(i, 1.5)

    def test_smooth_gradient_is_positive_and_alternating_is_negative(self):
        n = 12
        w = chain_w(n)
        ramp = np.arange(n, dtype=float)
        alt = np.array([1.0 if k % 2 == 0 else -1.0 for k in range(n)])
        self.assertGreater(K.moran_manual(ramp, w), 0.5)
        self.assertLess(K.moran_manual(alt, w), -0.5)

    def test_constant_vector_is_nan_not_a_number(self):
        """분모가 0임. 조용히 0을 돌려주면 상수 유전자가 'I = 0' 으로 섞여 들어감."""
        with np.errstate(invalid="ignore", divide="ignore"):
            out = K.moran_manual(np.full(6, 4.0), chain_w(6))
        self.assertTrue(np.isnan(out), f"상수 벡터에서 {out} 이 나왔습니다")

    def test_permuting_values_changes_the_result(self):
        """위치를 섞으면 값이 바뀌어야 함 — 음성 대조(점검 2)가 성립하는 근거."""
        rng = np.random.default_rng(1)
        base = K.moran_manual(np.sort(self.x), self.w)
        shuffled = [K.moran_manual(rng.permutation(np.sort(self.x)), self.w)
                    for _ in range(50)]
        self.assertTrue(any(abs(s - base) > 1e-6 for s in shuffled))
        self.assertLess(float(np.mean(shuffled)), base)

    def test_weights_actually_enter_the_result(self):
        """다른 이웃 구조를 넣으면 값이 달라야 함."""
        ring = np.zeros((8, 8))
        for i in range(8):
            ring[i, (i + 1) % 8] = ring[i, (i - 1) % 8] = 1.0
        ring /= ring.sum(axis=1, keepdims=True)
        self.assertNotAlmostEqual(K.moran_manual(self.x, self.w),
                                  K.moran_manual(self.x, ring), places=6)


class TestMadBounds(unittest.TestCase):
    def test_hand_computed(self):
        """x = [1,2,3,4,5] · 중앙값 3 · |x-3| = [2,1,0,1,2] · 그 중앙값 1
        MAD = 1 x 1.4826 = 1.4826 · k=3 이면 3 ± 4.4478
        """
        lo, hi = K.mad_bounds(np.array([1.0, 2, 3, 4, 5]), 3)
        self.assertAlmostEqual(lo, 3 - 3 * 1.4826, places=9)
        self.assertAlmostEqual(hi, 3 + 3 * 1.4826, places=9)

    def test_symmetric_around_the_median(self):
        x = np.array([10.0, 2, 7, 4, 100, 3])
        lo, hi = K.mad_bounds(x, 2.5)
        self.assertAlmostEqual((lo + hi) / 2, float(np.median(x)), places=9)

    def test_wider_k_is_wider(self):
        x = np.array([1.0, 2, 3, 4, 5, 6, 7])
        a = K.mad_bounds(x, 2)
        b = K.mad_bounds(x, 4)
        self.assertLess(b[0], a[0])
        self.assertGreater(b[1], a[1])

    def test_robust_to_a_single_extreme_value(self):
        """MAD를 쓰는 이유 — 표준편차와 달리 한 점에 끌려가지 않아야 함."""
        x = np.array([1.0, 2, 3, 4, 5])
        clean = K.mad_bounds(x, 3)
        dirty = K.mad_bounds(np.append(x, 10_000.0), 3)
        self.assertLess(abs(dirty[1] - clean[1]), 3.0)

    def test_constant_input_collapses_to_the_value(self):
        lo, hi = K.mad_bounds(np.full(5, 7.0), 3)
        self.assertEqual((lo, hi), (7.0, 7.0))


class TestSeedAndFingerprint(unittest.TestCase):
    def test_set_seed_makes_numpy_repeat(self):
        K.set_seed()
        a = np.random.rand(5)
        K.set_seed()
        self.assertTrue(np.allclose(a, np.random.rand(5)))

    def test_code_fingerprint_is_stable_and_hex(self):
        f1 = K.code_fingerprint()
        self.assertEqual(f1, K.code_fingerprint())
        self.assertEqual(len(f1), 64)
        int(f1, 16)

    def test_code_fingerprint_covers_result_producing_code_only(self):
        """결과를 만드는 코드가 바뀌면 지문이 바뀌고, 보고만 하는 코드는 안 바꿔야 합니다.

        validate.py 를 고칠 때마다 V15 가 미실행으로 떨어지던 것을 2026-12-06 에
        고침(scripts/*.py 전체 → common.py + step*.py). 범위가 되돌아가면 이 검사가
        어긋남.

        저장소 파일을 직접 고치지 않고 **임시 폴더에 복사해** 거기서 시험합니다. 검사가
        중간에 죽어도 저장소에 찌꺼기가 남지 않습니다.
        """
        import shutil
        import tempfile

        covered = ["config.toml", "run_all.py", "scripts/common.py"]
        covered += [f"scripts/{f.name}" for f in sorted((ROOT / "scripts").glob("step*.py"))]
        uncovered = ["scripts/validate.py", "scripts/stability_sweep.py"]

        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            for rel in covered + uncovered:
                src = ROOT / rel
                if not src.exists():
                    continue
                dst = tmp / rel
                dst.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(src, dst)

            orig_root = K.ROOT
            try:
                K.ROOT = tmp
                base = K.code_fingerprint()
                self.assertEqual(base, orig_fingerprint_of(tmp, K),
                                 "임시 폴더 복사본의 지문이 재현되지 않았습니다")
                for rel, should_change in ([(r, True) for r in covered]
                                           + [(r, False) for r in uncovered]):
                    f = tmp / rel
                    if not f.exists():
                        continue
                    raw = f.read_bytes()
                    f.write_bytes(raw + b"# fingerprint probe\n")
                    changed = K.code_fingerprint() != base
                    f.write_bytes(raw)
                    self.assertEqual(changed, should_change,
                                     f"{rel}: 지문 변경={changed}, 기대={should_change}")
                    self.assertEqual(K.code_fingerprint(), base,
                                     f"{rel} 복원 뒤 지문이 돌아오지 않았습니다")
            finally:
                K.ROOT = orig_root
        # 저장소 쪽 지문은 손대지 않았으므로 그대로여야 함
        self.assertEqual(len(K.code_fingerprint()), 64)

    def test_sha256_text_matches_the_standard(self):
        import hashlib
        self.assertEqual(K.sha256_text("abc"),
                         hashlib.sha256("abc".encode()).hexdigest())


def reverse_check():
    """반대 방향 시험 — 식을 일부러 틀리게 만들면 이 검사가 잡아내는가."""
    import contextlib
    import io

    def run_quiet():
        buf = io.StringIO()
        with contextlib.redirect_stderr(buf), contextlib.redirect_stdout(buf):
            res = unittest.TextTestRunner(stream=buf, verbosity=0).run(
                unittest.defaultTestLoader.loadTestsFromModule(sys.modules[__name__]))
        return res.wasSuccessful()

    print("반대 방향 시험 — 일부러 틀리게 바꾸면 검사가 FAIL 을 내야 함")
    print()
    if not run_quiet():
        print("FAIL  바꾸지 않은 상태에서 이미 실패했습니다")
        return 1
    print("  바꾸지 않은 상태: 통과")

    orig_moran, orig_mad = K.moran_manual, K.mad_bounds
    cases = [
        ("Moran 에서 평균을 빼지 않음",
         lambda: setattr(K, "moran_manual",
                         lambda x, w: float((len(x) / w.sum()) * (x @ (w @ x)) / (x @ x)))),
        ("Moran 의 부호를 뒤집음",
         lambda: setattr(K, "moran_manual", lambda x, w: -orig_moran(x, w))),
        ("Moran 에서 (N / W.sum()) 항을 지움",
         lambda: setattr(K, "moran_manual", lambda x, w: float(
             ((x - x.mean()) @ (w @ (x - x.mean()))) / ((x - x.mean()) @ (x - x.mean()))
         ) * 0.5)),
        ("MAD 의 1.4826 배율을 지움",
         lambda: setattr(K, "mad_bounds", lambda x, k: (
             float(np.median(x)) - k * float(np.median(np.abs(x - np.median(x)))),
             float(np.median(x)) + k * float(np.median(np.abs(x - np.median(x)))),
         ))),
        ("MAD 를 표준편차로 바꿈(강건성을 버림)",
         lambda: setattr(K, "mad_bounds", lambda x, k: (
             float(np.mean(x)) - k * float(np.std(x)),
             float(np.mean(x)) + k * float(np.std(x)),
         ))),
    ]

    caught, missed = 0, []
    for name, mutate in cases:
        K.moran_manual, K.mad_bounds = orig_moran, orig_mad
        mutate()
        if run_quiet():
            missed.append(name)
            print(f"  놓침  {name}")
        else:
            caught += 1
            print(f"  잡음  {name}")
    K.moran_manual, K.mad_bounds = orig_moran, orig_mad

    print()
    print(f"변경 {len(cases)}건 중 {caught}건 탐지")
    if missed:
        print("FAIL  놓친 변경이 있습니다. 그만큼은 이 검사가 보장하지 않습니다:")
        for m in missed:
            print(f"  - {m}")
        return 1
    print("PASS  전부 탐지")
    return 0


if __name__ == "__main__":
    if "--reverse" in sys.argv:
        raise SystemExit(reverse_check())
    raise SystemExit(0 if unittest.main(exit=False, verbosity=2).result.wasSuccessful() else 1)
