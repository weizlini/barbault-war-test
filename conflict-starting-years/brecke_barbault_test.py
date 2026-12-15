"""Does Barbault's Cyclic Index track conflict outbreaks over six centuries?
(Brecke Conflict Catalog, 1400-2000, plus the European extension back to 900.)

The primary test is locked in HYPOTHESIS.txt (written before the first run):
correlation between the annual index and detrended conflict starts per year over
1400-1899, using a two-sided circular-shift permutation test. Everything else is
exploratory.
"""
from pathlib import Path
import numpy as np
import pandas as pd
import swisseph as swe

# --- CONFIGURATION ---
HERE = Path(__file__).resolve().parent
DATA_DIR = HERE.parent / "data-sets" / "brecke"
CATALOG_XLSX = DATA_DIR / "Conflict-Catalog-18-vars.xlsx"
PRE1400_XLSX = DATA_DIR / "Brecke-Pre-1400-European-Conflicts.xlsx"
OUT_ANNUAL_CSV = HERE / "brecke_annual_barbault.csv"

PRIMARY_START, PRIMARY_END = 1400, 1899
INSAMPLE_START, INSAMPLE_END = 1900, 2000
EUROPE_START = 900
EUROPE_REGIONS = (3, 4)     # West and East Europe (per Brecke's notes)
TREND_WINDOW = 51           # years, centered rolling mean removed from log counts
MIN_SHIFT_YEARS = 10        # exclude trivial shifts within +/- 10 years

OUTER_PLANETS = [swe.JUPITER, swe.SATURN, swe.URANUS, swe.NEPTUNE, swe.PLUTO]


# ---------- helpers ----------

def barbault_index(jd: float) -> float:
    """Sum of shortest angular separations (deg) across all 10 outer-planet pairs."""
    lons = [swe.calc_ut(jd, p, swe.FLG_MOSEPH)[0][0] % 360.0 for p in OUTER_PLANETS]
    total = 0.0
    for i in range(len(lons)):
        for j in range(i + 1, len(lons)):
            d = abs(lons[i] - lons[j])
            total += min(d, 360.0 - d)
    return total


def annual_index(start: int, end: int) -> pd.DataFrame:
    rows = []
    for y in range(start, end + 1):
        vals = [barbault_index(swe.julday(y, m, 15, 12.0, swe.GREG_CAL)) for m in range(1, 13)]
        rows.append({"year": y, "cyclic_index": float(np.mean(vals))})
    df = pd.DataFrame(rows)
    df["d_index"] = df["cyclic_index"].diff().bfill()
    return df


def detrend(counts: pd.Series) -> pd.Series:
    """log(1 + counts) minus its centered rolling mean."""
    logged = np.log1p(counts.astype(float))
    return logged - logged.rolling(TREND_WINDOW, center=True, min_periods=TREND_WINDOW // 2 + 1).mean()


def circular_shift_corr(x: np.ndarray, y: np.ndarray, min_shift: int) -> tuple[float, float]:
    """Pearson r and two-sided p-value across all non-trivial circular shifts of x (via FFT)."""
    n = len(x)
    xz = (x - x.mean()) / x.std()
    yz = (y - y.mean()) / y.std()
    obs_r = float(np.dot(xz, yz) / n)
    all_r = np.fft.irfft(np.conj(np.fft.rfft(xz)) * np.fft.rfft(yz), n=n) / n
    null_r = all_r[min_shift: n - min_shift + 1]
    p = float((np.sum(np.abs(null_r) >= abs(obs_r)) + 1) / (len(null_r) + 1))
    return obs_r, p


# ---------- data ----------

def classify(name: str) -> str:
    """Brecke's naming: 'A-B, years' = interstate; 'State (rebels), years' = internal."""
    core = str(name).rsplit(",", 1)[0]          # drop trailing ", 1400-02"
    outside = core
    while "(" in outside and ")" in outside:    # strip parenthesised sub-national actors
        a, b = outside.index("("), outside.index(")")
        outside = outside[:a] + outside[b + 1:] if b > a else outside.replace("(", "", 1)
    if "-" in outside:
        return "interstate"
    return "internal" if "(" in core else "other"


def load_catalog() -> pd.DataFrame:
    raw = pd.read_excel(CATALOG_XLSX, engine="calamine")
    df = pd.DataFrame({
        "start": pd.to_numeric(raw["StartYear"], errors="coerce"),
        "end": pd.to_numeric(raw["EndYear"], errors="coerce"),
        "region": raw["Region"],
        "kind": raw["Name"].map(classify),
    }).dropna(subset=["start"])
    df["end"] = df["end"].fillna(df["start"]).clip(lower=df["start"])
    return df.astype({"start": int, "end": int})


def load_pre1400() -> pd.DataFrame:
    raw = pd.read_excel(PRE1400_XLSX, engine="calamine")
    df = pd.DataFrame({
        "start": pd.to_numeric(raw["StartYear"], errors="coerce"),
        "end": pd.to_numeric(raw["EndYear"], errors="coerce"),
    }).dropna(subset=["start"])
    df["end"] = df["end"].fillna(df["start"]).clip(lower=df["start"])
    df = df[df["start"] < 1400]                 # the main catalog takes over at 1400
    return df.astype({"start": int, "end": int})


def yearly(conflicts: pd.DataFrame, years: pd.Series) -> tuple[pd.Series, pd.Series]:
    starts = years.map(conflicts.groupby("start").size()).fillna(0)
    active = pd.Series([((conflicts["start"] <= y) & (conflicts["end"] >= y)).sum() for y in years],
                       index=years.index, dtype=float)
    return starts, active


# ---------- reporting ----------

def corr_line(label: str, frame: pd.DataFrame, col: str, x: str = "cyclic_index") -> str:
    sub = frame.dropna(subset=[col])
    r, p = circular_shift_corr(sub[x].to_numpy(), sub[col].to_numpy(), MIN_SHIFT_YEARS)
    return f"  {label:44s} r = {r:+.4f} (p = {p:.4f}, {len(sub)} yrs)"


def main() -> None:
    catalog = load_catalog()
    pre = load_pre1400()
    idx = annual_index(EUROPE_START, INSAMPLE_END)

    # World series, 1400-2000 (detrend over the whole span, then slice periods)
    world = idx[idx["year"] >= PRIMARY_START].reset_index(drop=True)
    for kind, sub in [("all", catalog), ("interstate", catalog[catalog["kind"] == "interstate"]),
                      ("internal", catalog[catalog["kind"] == "internal"])]:
        s, a = yearly(sub, world["year"])
        world[f"starts_{kind}"], world[f"active_{kind}"] = s, a
        world[f"dt_starts_{kind}"], world[f"dt_active_{kind}"] = detrend(s), detrend(a)

    # Europe series, 900-1899 (pre-1400 file + catalog regions 3-4)
    europe = idx[idx["year"] <= PRIMARY_END].reset_index(drop=True)
    eu_conf = pd.concat([pre, catalog[catalog["region"].isin(EUROPE_REGIONS)][["start", "end"]]])
    s, a = yearly(eu_conf, europe["year"])
    europe["starts_europe"], europe["dt_starts_europe"] = s, detrend(s)

    world.to_csv(OUT_ANNUAL_CSV, index=False)

    primary = world[world["year"].between(PRIMARY_START, PRIMARY_END)]
    insample = world[world["year"].between(INSAMPLE_START, INSAMPLE_END)]
    kinds = catalog["kind"].value_counts().to_dict()

    print(f"=== BARBAULT CYCLIC INDEX vs. BRECKE CONFLICT CATALOG ===")
    print(f"Catalog conflicts: {len(catalog):,} (interstate {kinds.get('interstate', 0):,}, "
          f"internal {kinds.get('internal', 0):,}, unclassified {kinds.get('other', 0):,}); "
          f"pre-1400 European: {len(pre):,}")
    print(f"Detrending: log(1+count) minus {TREND_WINDOW}-yr centered mean | min shift {MIN_SHIFT_YEARS} yrs")
    print("Barbault predicts NEGATIVE r (lower index = more conflict).\n")

    r, p = circular_shift_corr(primary["cyclic_index"].to_numpy(), primary["dt_starts_all"].to_numpy(), MIN_SHIFT_YEARS)
    supported = p < 0.05 and r < 0
    print(f"--- PRIMARY: conflict starts, detrended, {PRIMARY_START}-{PRIMARY_END} "
          f"({int(primary['starts_all'].sum()):,} conflicts) ---")
    print(f"  r = {r:+.4f} (p = {p:.4f})  ->  {'SUPPORTED' if supported else 'NOT SUPPORTED'}")
    print(f"--- SECONDARY: active conflicts, detrended, {PRIMARY_START}-{PRIMARY_END} ---")
    print(corr_line("active conflicts", primary, "dt_active_all").replace("  ", "  ", 1) + "\n")

    print("=== EXPLORATORY (no conclusions from these alone) ===\n")
    print(f"--- {PRIMARY_START}-{PRIMARY_END} ---")
    print(corr_line("starts, RAW (not detrended)", primary, "starts_all"))
    print(corr_line("active, RAW (not detrended)", primary, "active_all"))
    print(corr_line("starts vs dI/dt", primary, "dt_starts_all", x="d_index"))
    print(corr_line("interstate starts", primary, "dt_starts_interstate"))
    print(corr_line("internal starts", primary, "dt_starts_internal"))
    print(corr_line("interstate active", primary, "dt_active_interstate"))
    print()
    print(f"--- {INSAMPLE_START}-{INSAMPLE_END} (in-sample period) ---")
    print(corr_line("starts", insample, "dt_starts_all"))
    print(corr_line("active", insample, "dt_active_all"))
    print(corr_line("interstate starts", insample, "dt_starts_interstate"))
    print()
    print(f"--- EUROPE ONLY, {EUROPE_START}-{PRIMARY_END} (pre-1400 file + regions 3-4) ---")
    print(corr_line(f"starts {EUROPE_START}-{PRIMARY_END}", europe, "dt_starts_europe"))
    print(corr_line(f"starts {EUROPE_START}-1399", europe[europe["year"] < 1400], "dt_starts_europe"))
    print(corr_line(f"starts 1400-{PRIMARY_END}", europe[europe["year"] >= 1400], "dt_starts_europe"))
    print()

    q25, q75 = np.percentile(primary["cyclic_index"], [25, 75])
    lo, hi = primary[primary["cyclic_index"] <= q25], primary[primary["cyclic_index"] >= q75]
    print(f"--- {PRIMARY_START}-{PRIMARY_END}: TROUGH vs PEAK YEARS ---")
    print(f"  Trough years (index <= {q25:.0f}°): mean starts {lo['starts_all'].mean():.2f}/yr, "
          f"mean detrended {lo['dt_starts_all'].mean():+.3f}")
    print(f"  Peak years   (index >= {q75:.0f}°): mean starts {hi['starts_all'].mean():.2f}/yr, "
          f"mean detrended {hi['dt_starts_all'].mean():+.3f}")

    print(f"\nSaved annual series to {OUT_ANNUAL_CSV}")


if __name__ == "__main__":
    main()
