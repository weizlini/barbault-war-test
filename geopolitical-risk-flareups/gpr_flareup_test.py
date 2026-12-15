"""Do flare-ups in the Caldara-Iacoviello Geopolitical Risk (GPR) Index line up with
(A) Barbault's Cyclic Index (monthly, 1900-present) or
(B) Mars-Pluto hard aspects (daily, 1985-present)?

"Flare-up" = log(GPR) minus a centered rolling median, so long wars that keep the
level high for years don't dominate; only sudden upward explosions count.
All p-values come from circular-shift permutation tests, which preserve each
series' own autocorrelation.
"""
from pathlib import Path
import numpy as np
import pandas as pd
import swisseph as swe

# --- CONFIGURATION ---
HERE = Path(__file__).resolve().parent
DATA_DIR = HERE.parent / "data-sets" / "gpr"
MONTHLY_XLS = DATA_DIR / "data_gpr_export.xls"
DAILY_XLS = DATA_DIR / "data_gpr_daily_recent.xls"
OUT_MONTHLY_CSV = HERE / "gpr_monthly_barbault.csv"
OUT_DAILY_CSV = HERE / "gpr_daily_mars_pluto.csv"

MONTHLY_BASELINE = 13       # months, centered rolling median
DAILY_BASELINE = 61         # days, centered rolling median
MIN_SHIFT_MONTHS = 60       # exclude trivial shifts within +/- 5 years
MIN_SHIFT_DAYS = 30         # exclude trivial shifts within +/- 30 days
EXPLOSION_QUANTILE = 0.95   # top 5% of flare-up residuals = "explosion"
SPLIT_YEAR = 1960           # approx. when Barbault's index was developed: before = in-sample, after = out-of-sample
ORBS = [1.0, 3.0, 5.0]

OUTER_PLANETS = [swe.JUPITER, swe.SATURN, swe.URANUS, swe.NEPTUNE, swe.PLUTO]


# ---------- shared helpers ----------

def flareup(series: pd.Series, window: int) -> pd.Series:
    """log(1+x) minus a centered rolling median of itself."""
    logged = np.log1p(series.astype(float))
    baseline = logged.rolling(window, center=True, min_periods=window // 2 + 1).median()
    return logged - baseline


def circular_shift_corr(x: np.ndarray, y: np.ndarray, min_shift: int) -> tuple[float, float]:
    """Pearson r and two-sided p-value across all non-trivial circular shifts of x (via FFT)."""
    n = len(x)
    xz = (x - x.mean()) / x.std()
    yz = (y - y.mean()) / y.std()
    obs_r = float(np.dot(xz, yz) / n)
    # all_r[s] = corr(roll(x, s), y)
    all_r = np.fft.irfft(np.conj(np.fft.rfft(xz)) * np.fft.rfft(yz), n=n) / n
    null_r = all_r[min_shift: n - min_shift + 1]
    p = float((np.sum(np.abs(null_r) >= abs(obs_r)) + 1) / (len(null_r) + 1))
    return obs_r, p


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


# ---------- Part A: Barbault vs monthly GPR ----------

def barbault_index(jd: float) -> float:
    """Sum of shortest angular separations (deg) across all 10 outer-planet pairs."""
    lons = [swe.calc_ut(jd, p, swe.FLG_MOSEPH)[0][0] % 360.0 for p in OUTER_PLANETS]
    total = 0.0
    for i in range(len(lons)):
        for j in range(i + 1, len(lons)):
            d = abs(lons[i] - lons[j])
            total += min(d, 360.0 - d)
    return total


def build_monthly() -> pd.DataFrame:
    raw = pd.read_excel(MONTHLY_XLS)
    # Historical index (3 newspapers) is the only one that reaches back to 1900.
    df = raw[["month", "GPRH", "GPRHT", "GPRHA"]].dropna().reset_index(drop=True)
    df["month"] = pd.to_datetime(df["month"])
    df["cyclic_index"] = [
        barbault_index(swe.julday(d.year, d.month, 15, 12.0, swe.GREG_CAL)) for d in df["month"]
    ]
    df["d_index"] = df["cyclic_index"].diff()  # dI/dt: is the index falling into a trough?
    for col in ("GPRH", "GPRHA", "GPRHT"):
        df[f"log_{col}"] = np.log1p(df[col])
        df[f"flare_{col}"] = flareup(df[col], MONTHLY_BASELINE)
    return df.dropna().reset_index(drop=True)


def run_part_a(df: pd.DataFrame) -> None:
    print(f"=== PART A: BARBAULT CYCLIC INDEX vs. HISTORICAL GPR "
          f"({df['month'].iloc[0]:%Y-%m} to {df['month'].iloc[-1]:%Y-%m}, {len(df)} months) ===")
    print("Barbault predicts NEGATIVE r (lower index = more geopolitical risk).\n")
    idx = df["cyclic_index"].to_numpy()
    d_idx = df["d_index"].to_numpy()
    rows = [
        ("Level  log GPRH (all)", "log_GPRH"),
        ("Level  log GPRHA (acts)", "log_GPRHA"),
        ("Level  log GPRHT (threats)", "log_GPRHT"),
        ("Flare  GPRH (all)", "flare_GPRH"),
        ("Flare  GPRHA (acts)", "flare_GPRHA"),
        ("Flare  GPRHT (threats)", "flare_GPRHT"),
    ]
    for label, col in rows:
        y = df[col].to_numpy()
        r1, p1 = circular_shift_corr(idx, y, MIN_SHIFT_MONTHS)
        r2, p2 = circular_shift_corr(d_idx, y, MIN_SHIFT_MONTHS)
        print(f"  {label:28s}: vs index r = {r1:+.4f} (p = {p1:.4f}) | vs dI/dt r = {r2:+.4f} (p = {p2:.4f})")

    q25, q75 = np.percentile(idx, [25, 75])
    trough, peak = df[df["cyclic_index"] <= q25], df[df["cyclic_index"] >= q75]
    print(f"\n  Trough months (index <= {q25:.0f}°): mean GPRH = {trough['GPRH'].mean():6.1f}")
    print(f"  Peak months   (index >= {q75:.0f}°): mean GPRH = {peak['GPRH'].mean():6.1f}")
    print(f"  (Lowest index: {df.loc[df['cyclic_index'].idxmin(), 'month']:%Y-%m}; "
          f"highest GPRH: {df.loc[df['GPRH'].idxmax(), 'month']:%Y-%m})\n")

    # Barbault built his theory knowing the history before ~1960, so only the later
    # period is a genuine out-of-sample test.
    print(f"--- IN-SAMPLE (< {SPLIT_YEAR}) vs OUT-OF-SAMPLE (>= {SPLIT_YEAR}): level vs index ---")
    periods = [
        (f"{df['month'].dt.year.min()}-{SPLIT_YEAR - 1}", df["month"].dt.year < SPLIT_YEAR),
        (f"{SPLIT_YEAR}-{df['month'].dt.year.max()}", df["month"].dt.year >= SPLIT_YEAR),
    ]
    for label, sel in periods:
        sub = df[sel]
        parts = []
        for col, short in (("log_GPRH", "all"), ("log_GPRHT", "threats"), ("log_GPRHA", "acts")):
            r, p = circular_shift_corr(sub["cyclic_index"].to_numpy(), sub[col].to_numpy(), MIN_SHIFT_MONTHS)
            parts.append(f"{short} r = {r:+.3f} (p = {p:.3f})")
        print(f"  {label} ({len(sub)} months): " + " | ".join(parts))
    print()


# ---------- Part B: Mars-Pluto vs daily GPR ----------

def build_daily() -> pd.DataFrame:
    raw = pd.read_excel(DAILY_XLS)
    df = raw[["date", "GPRD", "GPRD_ACT", "GPRD_THREAT"]].dropna().copy()
    df["date"] = pd.to_datetime(df["date"])
    df = df.sort_values("date").reset_index(drop=True)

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

    for col in ("GPRD", "GPRD_ACT", "GPRD_THREAT"):
        df[f"flare_{col}"] = flareup(df[col], DAILY_BASELINE)
    df = df.dropna().reset_index(drop=True)
    for col in ("GPRD", "GPRD_ACT", "GPRD_THREAT"):
        f = df[f"flare_{col}"]
        df[f"explode_{col}"] = (f >= f.quantile(EXPLOSION_QUANTILE)).astype(int)
    return df


def run_part_b(df: pd.DataFrame) -> None:
    print(f"=== PART B: MARS-PLUTO ASPECTS vs. DAILY GPR "
          f"({df['date'].iloc[0]:%Y-%m-%d} to {df['date'].iloc[-1]:%Y-%m-%d}, {len(df):,} days) ===")
    print(f"Flare = log GPR minus {DAILY_BASELINE}-day centered median; "
          f"explosion = top {100 * (1 - EXPLOSION_QUANTILE):.0f}% of flare days.\n")
    aspects = [
        ("CONJUNCTION (0°)", "dist_conj"),
        ("OPPOSITION (180°)", "dist_opp"),
        ("SQUARES (90°/270°)", "dist_square"),
        ("ALL HARD ASPECTS", "dist_hard"),
    ]
    for name, dist_col in aspects:
        print(f"--- {name} ---")
        for orb in ORBS:
            mask = (df[dist_col] <= orb).to_numpy()
            parts = []
            for col, short in (("GPRD", "all"), ("GPRD_ACT", "acts")):
                flare = df[f"flare_{col}"].to_numpy()
                n_in = mask.sum()
                obs, exp, p_f = circular_shift_mask_sum(flare, mask, MIN_SHIFT_DAYS)
                eo, ee, p_e = circular_shift_mask_sum(df[f"explode_{col}"].to_numpy().astype(float), mask, MIN_SHIFT_DAYS)
                parts.append(
                    f"{short}: mean flare {obs / n_in:+.3f} vs {exp / n_in:+.3f} (p={p_f:.3f}), "
                    f"explosions {eo:3.0f} vs {ee:5.1f} (p={p_e:.3f})"
                )
            print(f"  ±{orb:.0f}° ({100 * mask.mean():4.1f}% of days) | " + " | ".join(parts))
        print()


def main() -> None:
    monthly = build_monthly()
    monthly.to_csv(OUT_MONTHLY_CSV, index=False)
    run_part_a(monthly)

    daily = build_daily()
    daily.to_csv(OUT_DAILY_CSV, index=False)
    run_part_b(daily)

    print("Note: ~30 tests above; at p < 0.05 expect 1-2 'hits' by chance alone.")
    print(f"Saved {OUT_MONTHLY_CSV.name} and {OUT_DAILY_CSV.name} to {HERE}")


if __name__ == "__main__":
    main()
