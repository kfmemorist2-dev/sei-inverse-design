import json
import unittest

from compile_route_A_labels import HERE, compile_record


class RouteALabelTests(unittest.TestCase):
    def setUp(self):
        self.record = json.loads((HERE / "route_A_measurement_template.json").read_bytes())
        self.post = self.record["after_fluorination"]
        self.evidence = {"uri": "fixture://transport", "sha256": "1" * 64}

    def test_blank_is_unknown(self):
        result = compile_record(self.record)
        self.assertTrue(result["pending"])
        self.assertIsNone(result["measured_gate_failure"])
        self.assertIsNone(result["measured_beta_loading_ratio"])
        self.assertFalse(result["gas_observed"])

    def test_high_asr_only_fails_at_the_matched_current(self):
        self.record["evidence"]["transport"] = self.evidence
        self.post.update(film_ASR_ohm_cm2=11, ASR_current_density_mA_cm2=.5)
        self.assertIsNone(compile_record(self.record)["candidate_gates"]["film_ASR_ohm_cm2"])
        self.post["ASR_current_density_mA_cm2"] = 1.
        self.assertTrue(compile_record(self.record)["measured_gate_failure"])
        self.record["control_group"] = "scaffold_only"
        self.assertIsNone(compile_record(self.record)["measured_gate_failure"])

    def test_invalid_gas_total_rejected(self):
        self.post.update(gas_nmol_cm2_by_species={"H2": 1.1, "CO2": .2}, gas_total_nmol_cm2=1.2)
        with self.assertRaisesRegex(ValueError, "exceeds"):
            compile_record(self.record)


if __name__ == "__main__":
    unittest.main()
