from pathlib import Path
import numpy as np
import pandas as pd
import swisseph as swe

# --- CONFIGURATION ---
COW_CSV = Path("../data-sets/Inter-StateWarData_v4.0.csv")
OUT_WARS_CSV = Path("mars_pluto_wars.csv")
START_DATE = "1816-01-01"
END_DATE = "2007-12-31"
ORBS = [1.0, 3.0, 5.0]
MIN_SHIFT_DAYS = 30  # Exclude trivial shifts within +/- 30 days


def load_cow_war_starts(csv_path: Path) -> pd.DataFrame:
    """Extract unique interstate wars with exact start dates and total battle deaths."""
    raw = pd.read_csv(csv_path, encoding="latin1")
    raw["BatDeath"] = pd.to_numeric(raw["BatDeath"], errors="coerce").clip(lower=0).fillna(0)

    for col in ("StartYear1", "StartMonth1", "StartDay1"):
        raw[col] = pd.to_numeric(raw[col], errors="coerce")

    wars = (
        raw.sort_values(["WarNum", "StartYear1", "StartMonth1", "StartDay1"])
        .groupby("WarNum", as_index=False)
        .agg(
            war_name=("WarName", "first"),
            year=("StartYear1", "first"),
            month=("StartMonth1", "first"),
            day=("StartDay1", "first"),
            total_deaths=("BatDeath", "sum"),
        )
    )

    valid = (wars["year"] >= 1816) & (wars["month"].between(1, 12)) & (wars["day"].between(1, 31))
    wars = wars[valid].copy()
    wars["start_date"] = pd.to_datetime(
        dict(year=wars["year"].astype(int), month=wars["month"].astype(int), day=wars["day"].astype(int)),
        errors="coerce",
    )
    return wars.dropna(subset=["start_date"]).reset_index(drop=True)


def build_daily_mars_pluto(start_date: str, end_date: str) -> pd.DataFrame:
    """Compute daily 12:00 UT geocentric Mars-Pluto phase angle and aspect distances."""
    dates = pd.date_range(start_date, end_date, freq="D")
    n = len(dates)
    phase = np.empty(n, dtype=float)

    for i, dt in enumerate(dates):
        jd = swe.julday(dt.year, dt.month, dt.day, 12.0, swe.GREG_CAL)
        mars_lon = swe.calc_ut(jd, swe.MARS, swe.FLG_MOSEPH)[0][0] % 360.0
        pluto_lon = swe.calc_ut(jd, swe.PLUTO, swe.FLG_MOSEPH)[0][0] % 360.0
        phase[i] = (mars_lon - pluto_lon) % 360.0

    # Distance to Conjunction (0°) and Opposition (180°)
    dist_conj = np.minimum(phase, 360.0 - phase)
    dist_opp = np.abs(phase - 180.0)

    # Distance to Squares (90° or 270°)
    d90 = np.abs(((phase - 90.0 + 180.0) % 360.0) - 180.0)
    d270 = np.abs(((phase - 270.0 + 180.0) % 360.0) - 180.0)
    dist_square = np.minimum(d90, d270)

    # Distance to any hard aspect (0°, 90°, 180°, 270°)
    rem90 = phase % 90.0
    dist_hard = np.minimum(rem90, 90.0 - rem90)

    return pd.DataFrame({
        "date": dates,
        "phase_deg": np.round(phase, 4),
        "dist_conj": np.round(dist_conj, 4),
        "dist_opp": np.round(dist_opp, 4),
        "dist_square": np.round(dist_square, 4),
        "dist_hard": np.round(dist_hard, 4),
    })


def fft_circular_shift_hits(event_vec: np.ndarray, mask: np.ndarray, min_shift: int) -> tuple[float, float, float]:
    """Exact circular-shift permutation test using FFT cross-correlation."""
    n = len(event_vec)
    m = mask.astype(float)
    obs = float(np.dot(event_vec, m))
    exp = float(event_vec.sum() * m.mean())

    all_sums = np.fft.irfft(np.fft.rfft(event_vec) * np.conj(np.fft.rfft(m)), n=n)
    valid = all_sums[min_shift : n - min_shift + 1]

    p_two = float((np.sum(np.abs(valid - exp) >= abs(obs - exp)) + 1) / (len(valid) + 1))
    return obs, exp, p_two


def main() -> None:
    wars = load_cow_war_starts(COW_CSV)
    daily = build_daily_mars_pluto(START_DATE, END_DATE)

    onsets_by_day = wars.groupby("start_date")["WarNum"].count()
    deaths_by_day = wars.groupby("start_date")["total_deaths"].sum()

    daily["war_onsets"] = daily["date"].map(onsets_by_day).fillna(0).astype(float)
    daily["log_deaths"] = np.log1p(daily["date"].map(deaths_by_day).fillna(0).astype(float))

    # Merge ephemeris onto individual wars and tag any hard aspect within +/-3°
    ephem_cols = ["date", "phase_deg", "dist_conj", "dist_opp", "dist_square", "dist_hard"]
    wars_out = wars.merge(daily[ephem_cols], left_on="start_date", right_on="date", how="left").drop(columns=["date"])
    wars_out["aspect_3deg"] = np.select(
        [
            wars_out["dist_conj"] <= 3.0,
            wars_out["dist_opp"] <= 3.0,
            wars_out["dist_square"] <= 3.0,
        ],
        ["Conjunction (0°)", "Opposition (180°)", "Square (90°/270°)"],
        default="None",
    )
    wars_out.to_csv(OUT_WARS_CSV, index=False)

    print(f"=== MARS-PLUTO ASPECTS vs. COW INTER-STATE WARS ({START_DATE} to {END_DATE}) ===")
    print(f"Total days: {len(daily):,} | Wars with exact start dates: {len(wars)}\n")

    y_onsets = daily["war_onsets"].to_numpy()
    y_deaths = daily["log_deaths"].to_numpy()

    aspect_specs = [
        ("CONJUNCTIONS (0°)", "dist_conj"),
        ("OPPOSITIONS (180°)", "dist_opp"),
        ("SQUARES (90° / 270°)", "dist_square"),
        ("ALL HARD ASPECTS (0/90/180/270°)", "dist_hard"),
    ]

    for aspect_name, dist_col in aspect_specs:
        print(f"--- {aspect_name} ---")
        for orb in ORBS:
            mask = (daily[dist_col] <= orb).to_numpy()
            pct_days = 100.0 * mask.mean()
            obs_w, exp_w, p_w = fft_circular_shift_hits(y_onsets, mask, MIN_SHIFT_DAYS)
            obs_d, exp_d, p_d = fft_circular_shift_hits(y_deaths, mask, MIN_SHIFT_DAYS)
            print(
                f"  Orb +/-{orb:.0f}° ({pct_days:4.1f}% of days): "
                f"Wars = {obs_w:4.0f} vs exp {exp_w:5.2f} (p = {p_w:.4f}) | "
                f"Log-Deaths sum = {obs_d:6.1f} vs exp {exp_d:6.1f} (p = {p_d:.4f})"
            )
        print()

    hits = wars_out[wars_out["aspect_3deg"] != "None"][
        ["start_date", "war_name", "aspect_3deg", "phase_deg", "dist_hard", "total_deaths"]
    ]
    print(f"--- WARS STARTING WITHIN +/-3° OF ANY MARS-PLUTO HARD ASPECT (n={len(hits)}) ---")
    if len(hits):
        print(hits.to_string(index=False))
    else:
        print("  None.")

    print(f"\nSaved per-war Mars-Pluto table to {OUT_WARS_CSV.resolve()}")


if __name__ == "__main__":
    main()