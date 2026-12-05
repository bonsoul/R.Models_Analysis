"""
Load and clean the tips dataset.
"""
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
INPUT_PATH = ROOT / "tables" / "tips.csv"
OUTPUT_PATH = ROOT / "tables" / "tips_clean.csv"


def clean_tips(df: pd.DataFrame) -> pd.DataFrame:
    """Return a cleaned copy of the tips data."""
    cleaned = df.drop_duplicates().copy()

    cat_cols = ["sex", "smoker", "day", "time"]
    for column in cat_cols:
        cleaned[column] = cleaned[column].astype("string").str.strip()

    cleaned = cleaned[
        (cleaned["total_bill"] > 0)
        & (cleaned["tip"] >= 0)
        & (cleaned["size"] >= 1)
    ].copy()
    cleaned["tip_pct"] = cleaned["tip"] / cleaned["total_bill"] * 100
    return cleaned


def main() -> None:
    df = pd.read_csv(INPUT_PATH)

    print("Shape:", df.shape)
    print("\nDtypes:\n", df.dtypes)
    print("\nMissing values:\n", df.isna().sum())
    print("\nDuplicate rows:", df.duplicated().sum())
    print("\nSummary stats:\n", df.describe(include="all"))

    cleaned = clean_tips(df)
    cleaned.to_csv(OUTPUT_PATH, index=False)
    print("\nCleaned data saved ->", OUTPUT_PATH)
    print("Final shape:", cleaned.shape)


if __name__ == "__main__":
    main()
