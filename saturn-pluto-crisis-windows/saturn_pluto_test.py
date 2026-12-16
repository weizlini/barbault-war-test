"""Tarnas's Saturn-Pluto "crisis and contraction" windows vs conflict outbreaks.

The primary test is locked in HYPOTHESIS.txt, committed on its own (7cb0914) before
this script existed: Brecke conflict starts 1400-1899 (detrended) vs the annual
share of days within +/-10 deg of a Saturn-Pluto hard aspect. Supported only if
r > 0 and p < 0.0083. Everything else is exploratory.
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import swisseph as swe

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "conflict-starting-years"))
sys.path.insert(0, str(ROOT / "dispute-starting-dates"))
from brecke_barbault_test import load_catalog, detrend, circular_shift_corr, yearly, CATALOG_XLSX  # noqa: E402
from mid_mars_pluto_test import load_disputes, circular_shift_mask_sum  # noqa: E402

# --- CONFIGURATION ---
GPR_XLS = ROOT / "data-sets" / "gpr" / "data_gpr_export.xls"
COW_CSV = ROOT / "data-sets" / "Inter-StateWarData_v4.0.csv"
OUT_ANNUAL_CSV = HERE / "saturn_pluto_annual.csv"

ORB = 10.0
ORBS = [5.0, 10.0, 15.0]
ALPHA = 0.05 / 6            # Bonferroni/Holm across 6 locked primary tests
MIN_SHIFT_YEARS = 10
MIN_SHIFT_DAYS = 365
MIN_SHIFT_MONTHS = 60


# ---------- ephemeris ----------

def daily_saturn_pluto(start: str, end: str) -> pd.DataFrame:
    dates = pd.date_range(start, end, freq="D")
    phase = np.empty(len(dates))
    for i, d in enumerate(dates):
        jd = swe.julday(d.year, d.month, d.day, 12.0, swe.GREG_CAL)
        phase[i] = (swe.calc_ut(jd, swe.SATURN, swe.FLG_MOSEPH)[0][0]
                    - swe.calc_ut(jd, swe.PLUTO, swe.FLG_MOSEPH)[0][0]) % 360.0
    rem = phase % 90.0
    return pd.DataFrame({
        "date": dates,
        "phase": phase,
        "dist_hard": np.minimum(rem, 90.0 - rem),
        "dist_conj": np.minimum(phase, 360.0 - phase),
        "dist_opp": np.abs(phase - 180.0),
        "dist_square": np.minimum(np.abs(phase - 90.0), np.abs(phase - 270.0)),
    })


def share_by(daily: pd.DataFrame, key: pd.Series, col: str, orb: float) -> pd.Series:
    return (daily[col] <= orb).groupby(key).mean()


# ---------- reporting ----------

def verdict(r_or_excess: float, p: float) -> str:
    if r_or_excess > 0 and p < ALPHA:
        return "SUPPORTED"
    if r_or_excess > 0 and p < 0.05:
        return f"NOT SUPPORTED (would pass at uncorrected 0.05, not at {ALPHA:.4f})"
    return "NOT SUPPORTED"


def corr_line(label, x, y, min_shift) -> str:
    r, p = circular_shift_corr(np.asarray(x, float), np.asarray(y, float), min_shift)
    return f"  {label:46s} r = {r:+.4f} (p = {p:.4f})"


def count_line(label, daily, dates, mask, min_shift) -> str:
    y = daily["date"].map(pd.Series(dates).value_counts()).fillna(0).to_numpy(float)
    obs, exp, p = circular_shift_mask_sum(y, mask, min_shift)
    return f"  {label:46s} {obs:5.0f} vs {exp:6.1f} expected ({obs / exp:.2f}x, p = {p:.4f})"


def main() -> None:
    daily = daily_saturn_pluto("1400-01-01", "2026-12-31")
    year = daily["date"].dt.year

    # ----- Brecke annual series 1400-2000 -----
    catalog = load_catalog()
    raw = pd.read_excel(CATALOG_XLSX, engine="calamine")
    deaths = pd.to_numeric(raw["TotalFatalities"], errors="coerce").fillna(pd.to_numeric(raw["MilFatalities"], errors="coerce"))
    catalog = catalog.assign(deaths=deaths.loc[catalog.index].to_numpy())

    annual = pd.DataFrame({"year": range(1400, 2001)})
    for orb in ORBS:
        annual[f"share_{orb:.0f}"] = annual["year"].map(share_by(daily, year, "dist_hard", orb))
    for name, col in [("conj", "dist_conj"), ("opp", "dist_opp"), ("square", "dist_square")]:
        annual[f"share_{name}"] = annual["year"].map(share_by(daily, year, col, ORB))
    for label, sub in [("all", catalog), ("interstate", catalog[catalog["kind"] == "interstate"]),
                       ("big", catalog[catalog["deaths"] >= 10_000])]:
        s, _ = yearly(sub, annual["year"])
        annual[f"starts_{label}"] = s
        annual[f"dt_{label}"] = detrend(s)
    annual.to_csv(OUT_ANNUAL_CSV, index=False)

    pri = annual[annual["year"].between(1400, 1899)]
    ins = annual[annual["year"].between(1900, 2000)]

    print("=== SATURN-PLUTO HARD ASPECTS vs CONFLICT OUTBREAKS ===")
    print(f"In orb (±{ORB:.0f}°) on {100 * (daily['dist_hard'] <= ORB).mean():.1f}% of days, 1400-2026. "
          f"Significance threshold p < {ALPHA:.4f} (0.05 / 6).\n")

    # PRIMARY (locked)
    r, p = circular_shift_corr(pri["share_10"].to_numpy(), pri["dt_all"].to_numpy(), MIN_SHIFT_YEARS)
    print(f"--- PRIMARY: Brecke conflict starts 1400-1899 ({int(pri['starts_all'].sum()):,} conflicts), "
          f"detrended, vs annual in-orb share ---")
    print(f"  r = {r:+.4f} (p = {p:.4f})  ->  {verdict(r, p)}")
    hi, lo = pri[pri["share_10"] > 0.5], pri[pri["share_10"] == 0]
    print(f"  Years mostly in orb (n = {len(hi)}): mean starts {hi['starts_all'].mean():.2f}, detrended {hi['dt_all'].mean():+.3f}")
    print(f"  Years never in orb  (n = {len(lo)}): mean starts {lo['starts_all'].mean():.2f}, detrended {lo['dt_all'].mean():+.3f}")

    # SECONDARY (locked)
    disputes, _ = load_disputes()
    below_war = disputes[disputes["hostlev"].between(2, 4)]
    dm = daily[daily["date"].between("1816-01-01", "2014-12-31")].reset_index(drop=True)
    mask = (dm["dist_hard"] <= ORB).to_numpy()
    y = dm["date"].map(below_war["start_date"].value_counts()).fillna(0).to_numpy(float)
    obs, exp, p2 = circular_shift_mask_sum(y, mask, MIN_SHIFT_DAYS)
    print(f"\n--- SECONDARY: MID dispute starts below war level, 1816-2014 (n = {len(below_war):,}) ---")
    print(f"  On in-orb days: {obs:.0f} vs {exp:.1f} expected ({obs / exp:.2f}x, p = {p2:.4f})  ->  {verdict(obs - exp, p2)}\n")

    # EXPLORATORY
    print("=== EXPLORATORY (no conclusions from these alone) ===\n")
    print("--- Brecke 1400-1899, detrended starts ---")
    for orb in (5, 15):
        print(corr_line(f"orb ±{orb}°", pri[f"share_{orb}"], pri["dt_all"], MIN_SHIFT_YEARS))
    for name in ("conj", "square", "opp"):
        print(corr_line(f"{name} only (±10°)", pri[f"share_{name}"], pri["dt_all"], MIN_SHIFT_YEARS))
    print(corr_line("interstate only", pri["share_10"], pri["dt_interstate"], MIN_SHIFT_YEARS))
    print(corr_line(">= 10,000 deaths (raw counts)", pri["share_10"], pri["starts_big"], MIN_SHIFT_YEARS))

    print("\n--- Brecke 1900-2000 (Tarnas's period) ---")
    print(corr_line("all starts, detrended", ins["share_10"], ins["dt_all"], MIN_SHIFT_YEARS))
    print(corr_line(">= 10,000 deaths (raw counts)", ins["share_10"], ins["starts_big"], MIN_SHIFT_YEARS))

    print("\n--- MID 1816-2014, other orbs ---")
    for orb in (5, 15):
        print(count_line(f"dispute starts, orb ±{orb}°", dm, below_war["start_date"],
                         (dm["dist_hard"] <= orb).to_numpy(), MIN_SHIFT_DAYS))

    cow = pd.read_csv(COW_CSV, encoding="latin1")
    for c in ("StartYear1", "StartMonth1", "StartDay1"):
        cow[c] = pd.to_numeric(cow[c], errors="coerce")
    w = cow.sort_values(["WarNum", "StartYear1", "StartMonth1", "StartDay1"]).groupby("WarNum").first()
    w = w[(w["StartMonth1"].between(1, 12)) & (w["StartDay1"].between(1, 31))]
    starts = pd.to_datetime(dict(year=w["StartYear1"].astype(int), month=w["StartMonth1"].astype(int),
                                 day=w["StartDay1"].astype(int)), errors="coerce").dropna()
    dc = daily[daily["date"].between("1816-01-01", "2007-12-31")].reset_index(drop=True)
    print(count_line(f"COW interstate war starts (n = {len(starts)}), ±10°", dc, starts,
                     (dc["dist_hard"] <= ORB).to_numpy(), MIN_SHIFT_DAYS))

    gpr = pd.read_excel(GPR_XLS)[["month", "GPRH"]].dropna()
    gpr["month"] = pd.to_datetime(gpr["month"])
    ym = daily["date"].dt.to_period("M")
    msh = (daily["dist_hard"] <= ORB).groupby(ym).mean()
    gpr["share"] = gpr["month"].dt.to_period("M").map(msh)
    gpr = gpr.dropna()
    print("\n--- GPR historical index 1900-2026 (monthly) ---")
    print(corr_line("log GPRH vs monthly in-orb share", gpr["share"], np.log1p(gpr["GPRH"]), MIN_SHIFT_MONTHS))

    print(f"\nSaved annual series to {OUT_ANNUAL_CSV}")


if __name__ == "__main__":
    main()
