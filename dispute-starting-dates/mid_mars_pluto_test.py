"""Do militarized interstate disputes (COW MID v5.0, 1816-2014) start more often near
Mars-Pluto hard aspects?

The primary test is locked in HYPOTHESIS.txt (written before the first run):
number of below-war-level dispute starts on days within +/-3 deg of any Mars-Pluto
hard aspect, using a two-sided circular-shift permutation test. Everything else is
exploratory.
"""
from pathlib import Path
import numpy as np
import pandas as pd
import swisseph as swe

# --- CONFIGURATION ---
HERE = Path(__file__).resolve().parent
MIDA_CSV = HERE.parent / "data-sets" / "cow-mid" / "MIDA 5.0.csv"
OUT_DISPUTES_CSV = HERE / "mid_disputes_mars_pluto.csv"

START_DATE = "1816-01-01"
END_DATE = "2014-12-31"
MIN_SHIFT_DAYS = 30         # exclude trivial shifts within +/- 30 days
PRIMARY_ORB = 3.0
ORBS = [1.0, 3.0, 5.0]
ERA_SPLIT_YEAR = 1946
HOSTLEV = {2: "threat", 3: "display", 4: "use of force", 5: "war"}


# ---------- helpers ----------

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

def load_disputes() -> tuple[pd.DataFrame, int]:
    raw = pd.read_csv(MIDA_CSV)
    known = raw[raw["stday"] > 0].copy()
    known["start_date"] = pd.to_datetime(
        dict(year=known["styear"], month=known["stmon"], day=known["stday"]), errors="coerce"
    )
    known = known.dropna(subset=["start_date"]).reset_index(drop=True)
    return known, len(raw)


def build_daily_mars_pluto() -> pd.DataFrame:
    dates = pd.date_range(START_DATE, END_DATE, freq="D")
    phase = np.empty(len(dates))
    for i, d in enumerate(dates):
        jd = swe.julday(d.year, d.month, d.day, 12.0, swe.GREG_CAL)
        mars = swe.calc_ut(jd, swe.MARS, swe.FLG_MOSEPH)[0][0]
        pluto = swe.calc_ut(jd, swe.PLUTO, swe.FLG_MOSEPH)[0][0]
        phase[i] = (mars - pluto) % 360.0
    rem = phase % 90.0
    return pd.DataFrame({
        "date": dates,
        "phase_deg": np.round(phase, 4),
        "dist_conj": np.minimum(phase, 360.0 - phase),
        "dist_opp": np.abs(phase - 180.0),
        "dist_square": np.minimum(np.abs(phase - 90.0), np.abs(phase - 270.0)),
        "dist_hard": np.minimum(rem, 90.0 - rem),
    })


def daily_counts(daily: pd.DataFrame, disputes: pd.DataFrame) -> np.ndarray:
    counts = disputes.groupby("start_date").size()
    return daily["date"].map(counts).fillna(0).to_numpy(dtype=float)


# ---------- reporting ----------

def fmt(obs: float, exp: float, p: float) -> str:
    ratio = obs / exp if exp else float("nan")
    return f"{obs:4.0f} vs {exp:6.1f} expected ({ratio:.2f}x, p = {p:.4f})"


def main() -> None:
    disputes, n_total = load_disputes()
    daily = build_daily_mars_pluto()

    tags = daily.set_index("date").loc[disputes["start_date"]].reset_index(drop=True)
    out = pd.concat([disputes[["dispnum", "start_date", "hostlev", "fatality", "hiact"]], tags], axis=1)
    out.to_csv(OUT_DISPUTES_CSV, index=False)

    below_war = disputes[disputes["hostlev"].between(2, 4)]
    print(f"=== MARS-PLUTO vs. COW MILITARIZED DISPUTE STARTS ({START_DATE} to {END_DATE}, {len(daily):,} days) ===")
    print(f"Disputes with known start day: {len(disputes):,} of {n_total:,} "
          f"(dropped {n_total - len(disputes)} with unknown day)")
    print(f"Primary sample (below war level, hostlev 2-4): {len(below_war):,}\n")

    hard = (daily["dist_hard"] <= PRIMARY_ORB).to_numpy()

    # PRIMARY (locked)
    obs, exp, p = circular_shift_mask_sum(daily_counts(daily, below_war), hard, MIN_SHIFT_DAYS)
    supported = p < 0.05 and obs > exp
    print(f"--- PRIMARY: all hard aspects ±{PRIMARY_ORB:.0f}° ({100 * hard.mean():.1f}% of days), hostlev 2-4 ---")
    print(f"  Dispute starts: {fmt(obs, exp, p)}")
    print(f"  Result: {'SUPPORTED' if supported else 'NOT SUPPORTED'}")

    # SECONDARY (locked)
    force = disputes[disputes["hostlev"] == 4]
    obs, exp, p = circular_shift_mask_sum(daily_counts(daily, force), hard, MIN_SHIFT_DAYS)
    print(f"--- SECONDARY: uses of force only (hostlev 4, n = {len(force):,}) ---")
    print(f"  Dispute starts: {fmt(obs, exp, p)}\n")

    # EXPLORATORY
    print("=== EXPLORATORY (no conclusions from these alone) ===\n")
    y = daily_counts(daily, below_war)
    print("--- ASPECT TYPES & ORBS (hostlev 2-4) ---")
    for name, col in [("Conjunction", "dist_conj"), ("Opposition", "dist_opp"),
                      ("Squares", "dist_square"), ("All hard", "dist_hard")]:
        for orb in ORBS:
            m = (daily[col] <= orb).to_numpy()
            print(f"  {name:12s} ±{orb:.0f}° ({100 * m.mean():4.1f}% of days): {fmt(*circular_shift_mask_sum(y, m, MIN_SHIFT_DAYS))}")
    print()

    print(f"--- BY HOSTILITY LEVEL (all hard aspects ±{PRIMARY_ORB:.0f}°) ---")
    for lev, label in HOSTLEV.items():
        sub = disputes[disputes["hostlev"] == lev]
        print(f"  {lev} {label:13s} (n = {len(sub):4d}): {fmt(*circular_shift_mask_sum(daily_counts(daily, sub), hard, MIN_SHIFT_DAYS))}")
    fatal = below_war[below_war["fatality"] >= 1]
    print(f"  fatal, below war  (n = {len(fatal):4d}): {fmt(*circular_shift_mask_sum(daily_counts(daily, fatal), hard, MIN_SHIFT_DAYS))}")
    print()

    print(f"--- BY ERA (hostlev 2-4, all hard aspects ±{PRIMARY_ORB:.0f}°) ---")
    for label, sel in [(f"before {ERA_SPLIT_YEAR}", daily["date"].dt.year < ERA_SPLIT_YEAR),
                       (f"{ERA_SPLIT_YEAR} and after", daily["date"].dt.year >= ERA_SPLIT_YEAR)]:
        d = daily[sel].reset_index(drop=True)
        m = (d["dist_hard"] <= PRIMARY_ORB).to_numpy()
        yy = daily_counts(d, below_war)
        print(f"  {label:15s} (n = {int(yy.sum()):4d}): {fmt(*circular_shift_mask_sum(yy, m, MIN_SHIFT_DAYS))}")

    print(f"\nSaved per-dispute table to {OUT_DISPUTES_CSV}")


if __name__ == "__main__":
    main()
