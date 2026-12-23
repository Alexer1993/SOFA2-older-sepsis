"""Synthetic, independent pair enumeration, including ties and repeated stays."""
from pathlib import Path
import subprocess
import sys
from io import StringIO
import unittest
import numpy as np
import pandas as pd

folder = Path(__file__).resolve().parents[1] / "R" / "reviewer_analyses"
sys.path.insert(0, str(folder))
from score_auc import paired, weighted_auc


class ScoreTests(unittest.TestCase):
    def setUp(self):
        self.d = pd.DataFrame(dict(id=[4, 1, 4, 2, 3, 7, 6, 8, 9, 10, 7, 5],
                                   time=[1, 3, 28, 6, 28, 12, 24, 28, 28, 28, 28, 28],
                                   status=[1, 1, 0, 1, 0, 1, 1, 0, 0, 0, 1, 0],
                                   sofa2=[9, 5, 2, 6, 5, 7, 4, 6, 3, 8, 8, 6],
                                   sofa=[8, 6, 4, 6, 2, 4, 4, 7, 5, 8, 5, 8]))

    def test_weighted_tie(self):
        self.assertEqual(weighted_auc(np.array([1, 0, 0]), np.array([2, 2, 1]),
                                      np.array([1., 1., 3.])), .875)

    def test_exact_resampling(self):
        d = self.d
        ids = list(dict.fromkeys(d.id))
        clusters = [np.where(d.id.to_numpy() == k)[0] for k in ids]
        days = (3, 7, 14, 28)
        def brute(ix):
            event = d.status.to_numpy()[ix]
            time = d.time.to_numpy()[ix]
            def one(t, score):
                pos = (event == 1) & (time <= t)
                if not pos.any() or pos.all():
                    return np.nan
                dif = score[pos, None] - score[~pos]
                return ((dif > 0) + .5 * (dif == 0)).mean()
            return np.array([[one(t, s[ix]) for s in (d.sofa2.to_numpy(), d.sofa.to_numpy())] for t in days])
        point = brute(np.arange(len(d)))
        rng = np.random.default_rng(20260830)
        bs = []
        for _ in range(2000):
            ix = np.concatenate([clusters[i] for i in rng.integers(0, len(ids), size=len(ids))])
            a = brute(ix)
            bs.append(a[:, 0] - a[:, 1])
        actual = paired(d)
        np.testing.assert_allclose(actual[["SOFA2", "SOFA"]], point)
        np.testing.assert_allclose(actual.delta, point[:, 0] - point[:, 1])
        np.testing.assert_allclose(actual[["lower", "upper"]], np.nanquantile(bs, [.025, .975], axis=0).T)
        np.testing.assert_array_equal(actual.valid, np.isfinite(bs).sum(axis=0))
        self.assertEqual(list(actual.day), list(days))

    def test_stdin(self):
        args = [sys.executable, "-B", str(folder / "score_auc.py"), "--days", "3", "7", "14", "28",
                "--B", "25", "--seed", "20260830"]
        result = subprocess.run(args, input=self.d.to_csv(index=False), text=True, capture_output=True, check=True)
        pd.testing.assert_frame_equal(pd.read_csv(StringIO(result.stdout)), paired(self.d, B=25), check_dtype=False)

    def test_reject_bad_panel(self):
        for col, val in (("id", None), ("sofa", .5), ("status", 2)):
            d = self.d.copy().astype({col: float})
            d.loc[0, col] = val
            with self.assertRaises(ValueError):
                paired(d, B=3)


if __name__ == "__main__":
    unittest.main()
