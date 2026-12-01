import math
import unittest

import verify


class TestPyranimCollisionLimit(unittest.TestCase):
    def test_direct_matches_gf_up_to_6(self):
        gf = verify.exact_S2_generating_function(6)
        self.assertEqual(gf[1:7], [1, 2, 7, 26, 102, 426])
        for N in range(1, 7):
            paths = verify.gen_dyck_paths(N)
            counts = {}
            for p in paths:
                k = verify.canonical_uuig_key(p)
                counts[k] = counts.get(k, 0) + 1
            self.assertEqual(sum(v * v for v in counts.values()), gf[N])

    def test_catalan_weight_identity_partial_sum(self):
        # 2 * sum_{k=1}^K C_{k-1} 4^{-k} converges monotonically to 1 from below
        s = sum(2 * verify.catalan(k - 1) / (4**k) for k in range(1, 40))
        self.assertLess(s, 1.0)
        self.assertGreater(s, 0.8)

    def test_witness_validity(self):
        verify.verify_asymptotic_witness()


if __name__ == "__main__":
    unittest.main()
