"""Do surges in organized violence (UCDP GED, 1989-2025) cluster around Mars-Pluto hard aspects?

The primary test is locked in HYPOTHESIS.txt (written before the first run):
mean daily flare-up of log(1 + deaths) on days within +/-3 deg of any Mars-Pluto hard
aspect, using a two-sided circular-shift permutation test. Everything else is
exploratory.
"""
from pathlib import Path
import numpy as np
import pandas as pd
import swisseph as swe

# --- CONFIGURATION ---
HERE = Path(__file__).resolve().parent
GED_CSV = HERE.parent / "data-sets" / "ucdp-ged" / "GEDEvent_v26_1.csv"  # unzip ged261-csv.zip if missing
OUT_DAILY_CSV = HERE / "ged_daily_mars_pluto.csv"

DAILY_BASELINE = 61         # days, centered rolling median
MIN_SHIFT_DAYS = 30         # exclude trivial shifts within +/- 30 days
EXPLOSION_QUANTILE = 0.95   # top 5% of flare-up days = "explosion"
PRIMARY_ORB = 3.0
ORBS = [1.0, 3.0, 5.0]
VIOLENCE_TYPES = {1: "state", 2: "nonstate", 3: "onesided"}


# ---------- helpers ----------

def flareup(series: pd.Series, window: int) -> pd.Series:
    """log(1+x) minus a centered rolling median of itself."""
    logged = np.log1p(series.astype(float))
    baseline = logged.rolling(window, center=True, min_periods=window // 2 + 1).median()
    return logged - baseline


def circular_shift_mask_sum(values: np.ndarray, mask: np.ndarray, min_shift: int) -> tuple[float, float, float]:
    """Sum of `values` on mask days vs. expectation, two-sided circular-shift p-value (via FFT)."""
    n = len(values)
    m = mask.astype(float)
    obs = float(np.dot(values, m))
    exp = float(values.sum() * m.mean())
    all_sums = np.fft.irfft(np.fft.rfft(values) * np.conj(np.fft.rfft(m)), n=n)
    null = all_sums[min_shift: n - min_shift + 1]
    p = float((np.sum(np.abs(null - exp) >= abs(obs - exp)) + 1) / (len(null) + 1))
    return obs, exp, p


# ---------- data ----------

def load_daily_violence() -> tuple[pd.DataFrame, dict]:
    if not GED_CSV.exists():
        raise SystemExit(f"Missing {GED_CSV}. Unzip data-sets/ucdp-ged/ged261-csv.zip first.")
    cols = ["type_of_violence", "date_prec", "date_start", "best"]
    raw = pd.read_csv(GED_CSV, usecols=cols, low_memory=False)
    exact = raw[raw["date_prec"] == 1].copy()
    exact["date"] = pd.to_datetime(exact["date_start"]).dt.normalize()
    stats = {
        "events_total": len(raw), "events_exact": len(exact),
        "deaths_total": int(raw["best"].sum()), "deaths_exact": int(exact["best"].sum()),
    }

    days = pd.date_range(raw["date_start"].min()[:10], raw["date_start"].max()[:10], freq="D")
    df = pd.DataFrame({"date": days})
    g = exact.groupby("date")
    df["deaths"] = df["date"].map(g["best"].sum()).fillna(0)
    df["events"] = df["date"].map(g.size()).fillna(0)
    for code, name in VIOLENCE_TYPES.items():
        sub = exact[exact["type_of_violence"] == code].groupby("date")["best"].sum()
        df[f"deaths_{name}"] = df["date"].map(sub).fillna(0)
    return df, stats


def add_mars_pluto(df: pd.DataFrame) -> pd.DataFrame:
    phase = np.empty(len(df))
    for i, d in enumerate(df["date"]):
        jd = swe.julday(d.year, d.month, d.day, 12.0, swe.GREG_CAL)
        mars = swe.calc_ut(jd, swe.MARS, swe.FLG_MOSEPH)[0][0]
        pluto = swe.calc_ut(jd, swe.PLUTO, swe.FLG_MOSEPH)[0][0]
        phase[i] = (mars - pluto) % 360.0
    df["phase_deg"] = phase
    df["dist_conj"] = np.minimum(phase, 360.0 - phase)
    df["dist_opp"] = np.abs(phase - 180.0)
    df["dist_square"] = np.minimum(np.abs(phase - 90.0), np.abs(phase - 270.0))
    rem = phase % 90.0
    df["dist_hard"] = np.minimum(rem, 90.0 - rem)
    return df


def add_flareups(df: pd.DataFrame) -> pd.DataFrame:
    series = ["deaths", "events"] + [f"deaths_{n}" for n in VIOLENCE_TYPES.values()]
    for col in series:
        df[f"flare_{col}"] = flareup(df[col], DAILY_BASELINE)
    df = df.dropna().reset_index(drop=True)
    for col in series:
        f = df[f"flare_{col}"]
        df[f"explode_{col}"] = (f >= f.quantile(EXPLOSION_QUANTILE)).astype(int)
    return df


# ---------- reporting ----------

def test_row(df: pd.DataFrame, col: str, mask: np.ndarray) -> str:
    n_in = mask.sum()
    obs, exp, p_f = circular_shift_mask_sum(df[f"flare_{col}"].to_numpy(), mask, MIN_SHIFT_DAYS)
    eo, ee, p_e = circular_shift_mask_sum(df[f"explode_{col}"].to_numpy().astype(float), mask, MIN_SHIFT_DAYS)
    return (f"mean flare {obs / n_in:+.3f} vs {exp / n_in:+.3f} (p={p_f:.3f}), "
            f"explosions {eo:3.0f} vs {ee:5.1f} (p={p_e:.3f})")


def main() -> None:
    df, stats = load_daily_violence()
    df = add_flareups(add_mars_pluto(df))
    df.to_csv(OUT_DAILY_CSV, index=False)

    print(f"=== MARS-PLUTO vs. UCDP GED ORGANIZED VIOLENCE "
          f"({df['date'].iloc[0]:%Y-%m-%d} to {df['date'].iloc[-1]:%Y-%m-%d}, {len(df):,} days) ===")
    print(f"Exact-date events: {stats['events_exact']:,} of {stats['events_total']:,} "
          f"({stats['deaths_exact']:,} of {stats['deaths_total']:,} best-estimate deaths)")
    print(f"Days with zero recorded deaths: {(df['deaths'] == 0).sum():,}\n")

    # PRIMARY (locked)
    mask = (df["dist_hard"] <= PRIMARY_ORB).to_numpy()
    flare = df["flare_deaths"].to_numpy()
    obs, exp, p = circular_shift_mask_sum(flare, mask, MIN_SHIFT_DAYS)
    n_in = mask.sum()
    eo, ee, pe = circular_shift_mask_sum(df["explode_deaths"].to_numpy().astype(float), mask, MIN_SHIFT_DAYS)
    supported = p < 0.05 and obs > exp
    print(f"--- PRIMARY: all hard aspects ±{PRIMARY_ORB:.0f}° ({n_in:,} days, {100 * mask.mean():.1f}%) ---")
    print(f"  Mean deaths flare-up: {obs / n_in:+.4f} on aspect days vs {exp / n_in:+.4f} expected (p = {p:.4f})")
    print(f"  Result: {'SUPPORTED' if supported else 'NOT SUPPORTED'}")
    print(f"--- SECONDARY: explosion days (top {100 * (1 - EXPLOSION_QUANTILE):.0f}%) ---")
    print(f"  {eo:.0f} explosion days on aspect days vs {ee:.1f} expected (ratio {eo / ee:.2f}x, p = {pe:.4f})\n")

    # EXPLORATORY
    print("=== EXPLORATORY (no conclusions from these alone) ===\n")
    aspects = [
        ("CONJUNCTION (0°)", "dist_conj"),
        ("OPPOSITION (180°)", "dist_opp"),
        ("SQUARES (90°/270°)", "dist_square"),
        ("ALL HARD ASPECTS", "dist_hard"),
    ]
    for name, dist_col in aspects:
        print(f"--- {name} ---")
        for orb in ORBS:
            m = (df[dist_col] <= orb).to_numpy()
            print(f"  ±{orb:.0f}° ({100 * m.mean():4.1f}% of days)")
            print(f"     deaths: {test_row(df, 'deaths', m)}")
            print(f"     events: {test_row(df, 'events', m)}")
        print()

    print(f"--- BY VIOLENCE TYPE (all hard aspects ±{PRIMARY_ORB:.0f}°) ---")
    for name in VIOLENCE_TYPES.values():
        print(f"  {name:9s}: {test_row(df, f'deaths_{name}', mask)}")

    print(f"\nSaved daily series to {OUT_DAILY_CSV}")


if __name__ == "__main__":
    main()
