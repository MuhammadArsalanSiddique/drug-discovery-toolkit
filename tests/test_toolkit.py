import importlib.util
import unittest

from drug_discovery_toolkit import (
    count_atoms_in_smiles, format_report, lipinski_check, ml_score,
    molecular_weight, parse_formula, rule_based_score, screen_compounds,
    train_demo_model,
)


class FormulaTests(unittest.TestCase):
    def test_aspirin_weight(self):
        self.assertEqual(molecular_weight("C9H8O4"), 180.159)

    def test_parentheses(self):
        self.assertEqual(parse_formula("Ca(OH)2"), {"Ca": 1, "O": 2, "H": 2})

    def test_invalid(self):
        with self.assertRaises(ValueError):
            parse_formula("Xx2")


class SmilesTests(unittest.TestCase):
    def test_ethanol(self):
        self.assertEqual(count_atoms_in_smiles("CCO"), {"C": 2, "O": 1})

    def test_aspirin(self):
        self.assertEqual(count_atoms_in_smiles("CC(=O)Oc1ccccc1C(=O)O"),
                         {"C": 9, "O": 4})

    def test_chlorine(self):
        self.assertEqual(count_atoms_in_smiles("ClCCl"), {"Cl": 2, "C": 1})


class LipinskiAndScoringTests(unittest.TestCase):
    def test_pass(self):
        result = lipinski_check(180.159, 1.19, 1, 4)
        self.assertTrue(result["passes"])
        self.assertEqual(result["violations"], [])

    def test_rule_score(self):
        self.assertEqual(rule_based_score(180.159, 1.19, 1, 4), 1.0)
        self.assertEqual(rule_based_score(732.808, 6.2, 6, 12), 0.0)

    @unittest.skipUnless(importlib.util.find_spec("sklearn"), "scikit-learn not installed")
    def test_ml_score_range(self):
        model = train_demo_model()
        score = ml_score(model, 180.159, 1.19, 1, 4)
        self.assertGreaterEqual(score, 0.0)
        self.assertLessEqual(score, 1.0)


class ScreeningTests(unittest.TestCase):
    def test_ranking_and_reasons(self):
        rows = [
            {"name": "DemoLarge", "formula": "C35H50N5O12", "logp": 6.2, "hbd": 6, "hba": 12},
            {"name": "Aspirin", "smiles": "CC(=O)Oc1ccccc1C(=O)O",
             "formula": "C9H8O4", "logp": 1.19, "hbd": 1, "hba": 4},
        ]
        results = screen_compounds(rows, scorer="rule")
        self.assertEqual(results[0]["name"], "Aspirin")
        self.assertEqual(results[0]["score"], 1.0)
        self.assertEqual(results[1]["score"], 0.0)
        self.assertIn("molecular_weight > 500", results[1]["reject_reasons"])
        self.assertIn("rule-based-fallback", format_report(results, top=1))


if __name__ == "__main__":
    unittest.main()
