from pathlib import Path
import numpy as np
import pandas as pd
import swisseph as swe

# --- CONFIGURATION ---
COW_CSV = Path("../data-sets/Inter-StateWarData_v4.0.csv")
OUTPUT_CSV = Path("barbault_cow_annual.csv")
START_YEAR = 1816
END_YEAR = 2007
MIN_SHIFT_YEARS = 5  # Exclude trivial circular shifts within +/- 5 years

OUTER_PLANETS = [swe.JUPITER, swe.SATURN, swe.URANUS, swe.NEPTUNE, swe.PLUTO]


def compute_barbault_index(jd: float) -> float:
    """Sum of shortest angular separations (deg) across all 10 outer-planet pairs."""
    lons = [swe.calc_ut(jd, p, swe.FLG_MOSEPH)[0][0] % 360.0 for p in OUTER_PLANETS]
    total = 0.0
    for i in range(len(lons)):
        for j in range(i + 1, len(lons)):
            diff = abs(lons[i] - lons[j])
            total += min(diff, 360.0 - diff)
    return total


def build_annual_barbault(start_year: int, end_year: int) -> pd.DataFrame:
    """Compute annual mean Barbault Cyclic Index (averaged over 12 monthly samples/yr)."""
    rows = []
    for y in range(start_year, end_year + 1):
        monthly_vals = [
            compute_barbault_index(swe.julday(y, m, 15, 12.0, swe.GREG_CAL))
            for m in range(1, 13)
        ]
        rows.append({"year": y, "cyclic_index": float(np.mean(monthly_vals))})
    return pd.DataFrame(rows)


def load_cow_annual(csv_path: Path, start_year: int, end_year: int) -> pd.DataFrame:
    """Collapse COW participant rows into unique wars and aggregate by year."""
    raw = pd.read_csv(csv_path, encoding="latin1")

    # COW uses -9 for missing values
    raw["BatDeath"] = pd.to_numeric(raw["BatDeath"], errors="coerce").clip(lower=0).fillna(0)
    raw["StartYear1"] = pd.to_numeric(raw["StartYear1"], errors="coerce")
    raw["EndYear1"] = pd.to_numeric(raw["EndYear1"], errors="coerce")

    # One row per unique war
    wars = raw.groupby("WarNum", as_index=False).agg(
        war_name=("WarName", "first"),
        start_year=("StartYear1", "min"),
        end_year=("EndYear1", "max"),
        total_deaths=("BatDeath", "sum"),
    )
    wars["end_year"] = wars["end_year"].fillna(wars["start_year"])

    years = pd.DataFrame({"year": range(start_year, end_year + 1)})
    onsets = wars.groupby("start_year").agg(
        war_onsets=("WarNum", "count"),
        onset_deaths=("total_deaths", "sum"),
    )
    years = years.merge(onsets, left_on="year", right_index=True, how="left").fillna(0)
    years["war_onsets"] = years["war_onsets"].astype(int)
    years["log_onset_deaths"] = np.log1p(years["onset_deaths"])

    # Count active wars in each year
    active_counts = []
    for y in years["year"]:
        active_counts.append(int(((wars["start_year"] <= y) & (wars["end_year"] >= y)).sum()))
    years["active_wars"] = active_counts

    return years, wars


def exact_circular_shift_corr(x: np.ndarray, y: np.ndarray, min_shift: int) -> tuple[float, float]:
    """Exact Pearson r and two-sided p-value across all non-trivial circular shifts."""
    n = len(x)
    obs_r = float(np.corrcoef(x, y)[0, 1])

    shifts = np.arange(min_shift, n - min_shift + 1)
    null_rs = np.array([np.corrcoef(np.roll(x, s), y)[0, 1] for s in shifts])

    # Barbault predicts NEGATIVE correlation (low index = more war),
    # so we report two-sided p-value and you can check the sign of obs_r.
    p_two_sided = float((np.sum(np.abs(null_rs) >= abs(obs_r)) + 1) / (len(shifts) + 1))
    return obs_r, p_two_sided


def main() -> None:
    barbault = build_annual_barbault(START_YEAR, END_YEAR)
    cow_annual, wars = load_cow_annual(COW_CSV, START_YEAR, END_YEAR)
    df = barbault.merge(cow_annual, on="year", how="inner")
    df.to_csv(OUTPUT_CSV, index=False)

    idx = df["cyclic_index"].to_numpy()

    print(f"=== BARBAULT CYCLIC INDEX vs. CORRELATES OF WAR ({START_YEAR}-{END_YEAR}) ===")
    print(f"Years: {len(df)} | Unique interstate wars: {len(wars)}")
    print(f"Cyclic Index range: {idx.min():.1f}° ({df.loc[df['cyclic_index'].idxmin(), 'year']}) "
          f"to {idx.max():.1f}° ({df.loc[df['cyclic_index'].idxmax(), 'year']})\n")

    print("Note: Barbault predicts NEGATIVE r (lower Cyclic Index = more war/crisis).\n")
    for col, label in [
        ("war_onsets", "War Onsets / Year"),
        ("active_wars", "Active Wars / Year"),
        ("log_onset_deaths", "Log Battle Deaths (Onset Yr)"),
    ]:
        r, p = exact_circular_shift_corr(idx, df[col].to_numpy(), MIN_SHIFT_YEARS)
        print(f"  {label:30s}: r = {r:+.4f} (R^2 = {r**2:.4f}) | circular-shift p = {p:.4f}")

    # Compare bottom quartile (deepest troughs) vs top quartile (highest peaks)
    q25, q75 = np.percentile(idx, [25, 75])
    troughs = df[df["cyclic_index"] <= q25]
    peaks = df[df["cyclic_index"] >= q75]
    print("\n--- TROUGH YEARS (Bottom 25%) vs. PEAK YEARS (Top 25%) ---")
    print(f"  Troughs (<= {q25:.0f}°): mean onsets = {troughs['war_onsets'].mean():.2f}/yr | "
          f"mean active = {troughs['active_wars'].mean():.2f}/yr")
    print(f"  Peaks   (>= {q75:.0f}°): mean onsets = {peaks['war_onsets'].mean():.2f}/yr | "
          f"mean active = {peaks['active_wars'].mean():.2f}/yr")

    print(f"\nSaved annual dataset to {OUTPUT_CSV.resolve()}")


if __name__ == "__main__":
    main()