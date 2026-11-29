"""Unit tests for Level-1 historical Slurm request reconciliation and elastic anisotropy synthesis."""

import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT / "scripts") not in sys.path:
    sys.path.insert(0, str(ROOT / "scripts"))

from analyze_composite_and_database_synthesis import (
    analyze_all_11_elastic_tensors,
    reconcile_28_level1_requests,
)


class SynthesisAndReconciliationTests(unittest.TestCase):
    def test_all_28_historical_requests_explicitly_reconciled(self):
        ledger = reconcile_28_level1_requests()
        self.assertEqual(ledger["total_reconciled"], 28)
        self.assertEqual(sum(ledger["category_counts"].values()), 28)
        self.assertTrue(all(not k.startswith("unclassified_") for k in ledger["category_counts"]))

    def test_elastic_anisotropy_captures_lif_001_vs_111_split(self):
        rows = analyze_all_11_elastic_tensors()
        self.assertEqual(len(rows), 11)
        lif = next(r for r in rows if r["phase_id"] == "COD:9008667")
        self.assertTrue(lif["passes_100GPa_VRH"])
        self.assertFalse(lif["passes_100GPa_along_001"])
        self.assertTrue(lif["passes_100GPa_along_111"])
        self.assertGreater(lif["E_111_GPa"], 135.0)
        self.assertLess(lif["E_001_GPa"], 90.0)


if __name__ == "__main__":
    unittest.main()
