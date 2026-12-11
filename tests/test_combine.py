import json
import logging
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase

import joblib
import numpy as np

from cLoops2.io import combineDirs, writeNewJson


class CombineTest(TestCase):
    def test_keep_applies_to_stored_copies_across_cis_and_trans_inputs(self):
        cis, trans = "chr1-chr1", "chr1-chr2"
        samples = [
            {cis: [(10, 20), (10, 20)], trans: [(30, 40)]},
            {cis: [(10, 20), (50, 60)], trans: [(30, 40), (30, 40)]},
        ]
        with TemporaryDirectory() as temp:
            inputs = []
            for i, sample in enumerate(samples):
                directory = Path(temp) / str(i)
                directory.mkdir()
                for pair, rows in sample.items():
                    joblib.dump(np.array(rows), directory / (pair + ".ixy"))
                inputs.append(str(directory))
                writeNewJson(str(directory))

            for keep, copies in [(0, 3), (1, 1), (2, 2)]:
                with self.subTest(keep=keep):
                    output = Path(temp) / ("merged-" + str(keep))
                    combineDirs(inputs, str(output), logging.getLogger(__name__), keep=keep)
                    meta = json.loads((output / "petMeta.json").read_text())
                    for kind, pair, expected in [
                        ("cis", cis, {(10, 20): copies, (50, 60): 1}),
                        ("trans", trans, {(30, 40): copies}),
                    ]:
                        rows = joblib.load(meta["data"][kind][pair]["ixy"])
                        self.assertEqual(Counter(map(tuple, rows)), expected)
                    self.assertEqual(meta["Unique PETs"], 2 * copies + 1)
