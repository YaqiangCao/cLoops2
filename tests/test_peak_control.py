import csv
import logging
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase

import joblib
import numpy as np

from cLoops2.callPeaks import callPeaks
from cLoops2.io import writeNewJson


class PeakControlTest(TestCase):
    def test_linear_fit_includes_peaks_below_library_ratio_cutoff(self):
        core = [(10000 + 2 * i, 10025 + 2 * i) for i in range(24)]
        # Both immediately adjacent windows have the same target and input depth.
        flanks = [(1, 2), (9933, 9940), (10135, 10140), (100000, 100001)]
        with TemporaryDirectory() as temp:
            root = Path(temp)
            for name, rows in [("target", core), ("control", core[:8])]:
                directory = root / name
                directory.mkdir()
                joblib.dump(np.array(sorted(rows + flanks)), directory / "chr1-chr1.ixy")
                writeNewJson(str(directory))

            for model in ("lf", "ratio"):
                callPeaks(str(root / "target/petMeta.json"), str(root / model),
                          logging.getLogger(__name__), eps=[50], minPts=[5],
                          metabgf=str(root / "control/petMeta.json"), bgm=model, sen=True)
            with (root / "lf_peaks.txt").open() as handle:
                peak, = csv.DictReader(handle, delimiter="\t")
            self.assertAlmostEqual(float(peak["controlScaledCounts"]), 8)
            self.assertAlmostEqual(float(peak["enrichmentScoreVsControl"]), int(peak["counts"]) / 8)
            self.assertEqual((root / "ratio_peaks.bed").read_text(), "")
