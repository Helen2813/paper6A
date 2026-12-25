"""Boundary tests for the public jointc84.threshold API."""
import unittest

import numpy as np
from jointc84 import threshold


LIMIT = 2**53


class ScoreRange(unittest.TestCase):
    def test_reproducer(self):
        with self.assertRaises(ValueError):
            threshold([1, 2], [1, 1], [0, 0], [LIMIT + 1, LIMIT], 2)

    def test_extremes_in_both_scores(self):
        bad = [
            [LIMIT + 1, 0.0],
            [0.0, -LIMIT - 1],
            np.array([LIMIT + 1, LIMIT], dtype=np.uint64),
            np.array([-LIMIT - 1, 0], dtype=np.int64),
            np.array([-(2**63), 0], dtype=np.int64),
            np.array([2**64 - 1, 0], dtype=np.uint64),
            np.array([np.nextafter(float(LIMIT), np.inf), 0.0]),
            np.array([0.0, np.nextafter(-float(LIMIT), -np.inf)]),
        ]
        for scores in bad:
            for leader, rival in ((scores, [0, 0]), ([0, 0], scores)):
                with self.subTest(leader=leader, rival=rival):
                    with self.assertRaises(ValueError):
                        threshold([1, 2], [1, 1], leader, rival, 2)

    def test_inclusive_endpoints_and_regular_scores(self):
        for scores in ([LIMIT, LIMIT - 1], [-LIMIT + 1, -LIMIT], [1, 0],
                       np.array([LIMIT, 0], dtype=np.uint64), [1.0, -1.0]):
            with self.subTest(scores=scores):
                r = threshold([1, 2], [1, 1], [0, 0], scores, 2)
                self.assertEqual((r.status, r.lower, r.upper, r.witness_delta),
                                 ('exact', 0, 0, 0.5))


if __name__ == '__main__':
    unittest.main()
