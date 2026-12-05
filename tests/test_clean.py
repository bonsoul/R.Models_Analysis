import importlib.util
from pathlib import Path
import unittest

import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
MODULE_PATH = ROOT / "R Scripts" / "01_clean.py"
SPEC = importlib.util.spec_from_file_location("clean_tips", MODULE_PATH)
clean_module = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(clean_module)


class CleanTipsTests(unittest.TestCase):
    def test_duplicates_invalid_rows_and_tip_percentage(self):
        df = pd.DataFrame(
            {
                "total_bill": [20.0, 20.0, -1.0, 10.0],
                "tip": [4.0, 4.0, 1.0, -1.0],
                "sex": [" Male ", " Male ", "Female", "Female"],
                "smoker": ["No", "No", "Yes", "No"],
                "day": ["Sun", "Sun", "Sat", "Fri"],
                "time": ["Dinner", "Dinner", "Lunch", "Dinner"],
                "size": [2, 2, 1, 2],
            }
        )

        cleaned = clean_module.clean_tips(df)

        self.assertEqual(len(cleaned), 1)
        self.assertEqual(cleaned.iloc[0]["sex"], "Male")
        self.assertAlmostEqual(cleaned.iloc[0]["tip_pct"], 20.0)


if __name__ == "__main__":
    unittest.main()
