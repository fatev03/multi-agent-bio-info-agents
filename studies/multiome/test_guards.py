"""Negative regressions for the functions used by the Wave 3A phases."""
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.extend(str(ROOT / k) for k in ("scripts", "studies/single_cell"))

import numpy as np
import pandas as pd
from scipy import sparse

import chromatin as qc


class Guards(unittest.TestCase):
    def setUp(self):
        self.obs = pd.DataFrame({
            "donor": np.repeat(list("abcdefgh"), 2),
            "condition": np.repeat(["C", "T"] * 4, 2),
            "batch": np.repeat(["X", "Y"], 8),
            "fragments_in_peaks": 100, "frip": .5, "tss_enrichment": 6.,
            "nucleosome_signal": 1., "blacklist_fraction": .01,
        })
        self.f = dict(min_fragments_in_peaks=50, min_frip=.25, min_tss_enrichment=3,
                      max_nucleosome_signal=2, max_blacklist_fraction=.1,
                      min_cells_per_peak=2, min_cells_per_donor=1)

    def test_pseudoreplication(self):
        with self.assertRaisesRegex(ValueError, "donor"):
            qc.donor_design(self.obs.iloc[:4], "T")

    def test_confounded_batch(self):
        with self.assertRaisesRegex(ValueError, "rank"):
            qc.donor_design(self.obs.assign(batch=self.obs.condition), "T")

    def test_tss(self):
        self.bad_cell("tss_enrichment", 2.)

    def test_frip(self):
        self.bad_cell("frip", .1)

    def test_nucleosome(self):
        self.bad_cell("nucleosome_signal", 3.)

    def bad_cell(self, metric, value):
        self.obs.loc[0, metric] = value
        audit = qc.cell_filter(self.obs, self.f)
        self.assertEqual(audit.keep.tolist(), [False] + [True] * 15)
        self.assertTrue(audit.loc[0, metric])

    def test_wnn_collapse(self):
        self.assertEqual(qc.collapse(np.array([[.96, .04], [.95, .05], [.02, .98]])).tolist(),
                         [True, False, True])

    def test_label_blind(self):
        # A peak present only in treated cells is retained for the later separation screen.
        x = sparse.csr_matrix(np.column_stack([self.obs.condition == "T", np.ones(16), np.arange(16) == 1]))
        for col in ["peak", "gene"]:
            for frame in [self.obs, self.obs.assign(condition="C"), self.obs.drop(columns="condition")]:
                audit = qc.cell_filter(frame, self.f)
                black = np.array([False, col == "peak", False])
                keep = qc.feature_filter(x[audit.keep.to_numpy()], 2, black)
                self.assertEqual(keep.tolist(), [True, col == "gene", False])

    def test_donor_alias(self):
        disguised = self.obs.assign(donor=[f"unit{i}" for i in self.obs.index])
        with self.assertRaisesRegex(ValueError, "donor"):
            qc.check_units(disguised)

    def test_fragment_ratios(self):
        obs = pd.DataFrame({"tss_center_density": [7., 8.], "tss_flank_density": [1., 2.],
                            "mononucleosomal_fragments": [100, 200], "nfr_fragments": [50, 200]})
        derived = qc.fragment_metrics(obs)
        self.assertEqual(derived.tss_enrichment.tolist(), [7., 4.])
        self.assertEqual(derived.nucleosome_signal.tolist(), [2., 1.])
        with self.assertRaisesRegex(ValueError, "nfr_fragments"):
            qc.fragment_metrics(obs.assign(nfr_fragments=0))

    def test_stratum_separation(self):
        meta, design = qc.donor_design(self.obs, "T")
        counts = pd.DataFrame({"ok": [0, 1, 1, 1, 1, 1, 1, 1],
                               "zero_X_T": [2, 0, 1, 0, 1, 1, 1, 1],
                               "zero_Y": [1, 1, 1, 1, 0, 0, 0, 0]}, index=meta.index)
        self.assertEqual(qc.unsupported(counts, design).tolist(), [False, True, True])


if __name__ == "__main__":
    unittest.main()
