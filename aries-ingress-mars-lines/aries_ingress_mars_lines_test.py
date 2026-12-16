"""Mars angular lines of the Aries ingress vs UCDP GED event locations.

Implements the locked aries-ingress-mars-lines/HYPOTHESIS.txt.

For each ingress year, every event gets Mars's local hour angle H at the ingress
moment. The event is IN ORB if H is within ORB deg of a Mars line (MC H=0, IC H=180,
ASC H=-H0, DSC H=+H0, cos H0 = -tan(phi) tan(dec)). The null rotates each year's
lines by an independent uniform longitude offset. Because only the rotation is
random, each year's share-in-orb is precomputed on a 0.1 deg grid of offsets and
the null draws look it up.
"""
from pathlib import Path

import numpy as np
import pandas as pd
import swisseph as swe

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
GED_CSV = ROOT / "data-sets" / "ucdp-ged" / "GEDEvent_v26_1.csv"

FLAGS = swe.FLG_MOSEPH
FIRST_YEAR, LAST_YEAR = 1989, 2024     # ingress years kept
ALPHA = 0.05 / 7
N_DRAWS = 100_000
GRID = 3600                            # rotation grid: 0.1 deg
SEED = 20261216
ANGLES = ("MC", "IC", "ASC", "DSC")


# ---------------------------------------------------------------- ephemeris
def sun_crossing(year, target):
    """JD (UT) when the Sun's geocentric tropical longitude = target deg."""
    month = {0: 3, 90: 6, 180: 9, 270: 12}[target]
    jd = swe.julday(year, month, 20, 12.0)
    for _ in range(50):
        lon, _, _, speed = swe.calc_ut(jd, swe.SUN, FLAGS | swe.FLG_SPEED)[0][:4]
        diff = ((lon - target + 180) % 360) - 180
        jd -= diff / speed
        if abs(diff) < 1e-8:
            break
    return jd


def chart(jd, body):
    ra, dec = swe.calc_ut(jd, body, FLAGS | swe.FLG_EQUATORIAL)[0][:2]
    gst = swe.sidtime(jd) * 15.0
    return ra, dec, gst


def jd_of_dates(dates):
    """JD at 12:00 UT for a Series of datetimes."""
    epoch = pd.Timestamp("2000-01-01")
    return 2451545.0 + (dates - epoch).dt.days.to_numpy()


# ---------------------------------------------------------------- geometry
def line_positions(lat, dec, angles):
    """(n, k) array of hour angles of the chosen lines for each latitude; NaN where
    Mars does not rise/set."""
    x = -np.tan(np.radians(lat)) * np.tan(np.radians(dec))
    h0 = np.where(np.abs(x) <= 1, np.degrees(np.arccos(np.clip(x, -1, 1))), np.nan)
    cols = {"MC": np.zeros_like(lat), "IC": np.full_like(lat, 180.0),
            "ASC": -h0, "DSC": h0}
    return np.column_stack([cols[a] for a in angles])


def wrapped(d):
    return np.abs(((d + 180) % 360) - 180)


def share_curve(H, lines, w, orb):
    """Weighted share in orb as a function of rotation offset theta on GRID points.
    Rotating the lines by theta is the same as H -> H - theta."""
    if w.sum() <= 0:
        return None
    # group identical (H, lines) cells on the 0.1 deg grid to cut work
    Hi = np.round(H * 10).astype(int) % GRID
    Li = np.where(np.isnan(lines), -1, np.round(lines * 10).astype(int) % GRID)
    key = np.column_stack([Hi, Li])
    uniq, inv = np.unique(key, axis=0, return_inverse=True)
    wsum = np.bincount(inv.ravel(), weights=w, minlength=len(uniq))
    theta = np.arange(GRID) / 10.0
    curve = np.zeros(GRID)
    h = uniq[:, 0] / 10.0
    L = np.where(uniq[:, 1:] >= 0, uniq[:, 1:] / 10.0, np.nan)
    for s in range(0, len(uniq), 400):          # chunked: (rows, GRID, lines)
        d = wrapped(h[s:s+400, None, None] - theta[None, :, None]
                    - L[s:s+400, None, :])
        inside = np.nanmin(d, axis=2) <= orb
        curve += wsum[s:s+400] @ inside
    return curve / w.sum()


def observed_share(H, lines, w, orb):
    d = np.nanmin(wrapped(H[:, None] - lines), axis=1)
    return np.sum(w[d <= orb]) / w.sum()


# ---------------------------------------------------------------- data
def load_ged():
    cols = ["date_start", "latitude", "longitude", "where_prec", "type_of_violence",
            "best", "conflict_new_id"]
    df = pd.read_csv(GED_CSV, usecols=cols)
    df["date_start"] = pd.to_datetime(df["date_start"].str[:10])
    df = df[df["where_prec"] <= 4].copy()
    df["jd"] = jd_of_dates(df["date_start"])
    return df


def periods(target):
    """(label, start_jd, end_jd, chart_jd) for each ingress year 1989-2024."""
    out = []
    for y in range(FIRST_YEAR, LAST_YEAR + 1):
        start = sun_crossing(y, target)
        end = sun_crossing(y + 1, 0) if target in (0, 270) else sun_crossing(y, target + 90)
        out.append((y, start, end, start))
    return out


# ---------------------------------------------------------------- test
def run(df, per, body=swe.MARS, angles=ANGLES, orb=10.0, weight=None,
        pooled=False, rng_seed=SEED):
    """Mean of per-period shares (or pooled share) + per-period-rotation null."""
    obs_parts, curves, totals, rows = [], [], [], []
    for label, a, b, cjd in per:
        sub = df[(df["jd"] >= a) & (df["jd"] < b)]
        w = np.ones(len(sub)) if weight is None else sub[weight].to_numpy(float)
        if len(sub) == 0 or w.sum() <= 0:
            continue
        ra, dec, gst = chart(cjd, body)
        H = (gst + sub["longitude"].to_numpy() - ra) % 360
        lines = line_positions(sub["latitude"].to_numpy(float), dec, angles)
        obs = observed_share(H, lines, w, orb)
        curves.append(share_curve(H, lines, w, orb))
        obs_parts.append(obs)
        totals.append(w.sum())
        rows.append({"period": label, "events": len(sub), "weight": w.sum(),
                     "share_in_orb": obs, "expected": curves[-1].mean()})
    curves = np.array(curves)
    totals = np.array(totals)
    obs_parts = np.array(obs_parts)
    rng = np.random.default_rng(rng_seed)
    idx = rng.integers(0, GRID, size=(N_DRAWS, len(curves)))
    draws = curves[np.arange(len(curves)), idx]          # (N_DRAWS, periods)
    if pooled:
        tw = totals / totals.sum()
        stat, null = obs_parts @ tw, draws @ tw
    else:
        stat, null = obs_parts.mean(), draws.mean(axis=1)
    mu = null.mean()
    p = (np.sum(np.abs(null - mu) >= abs(stat - mu) - 1e-12) + 1) / (N_DRAWS + 1)
    return {"stat": stat, "null_mean": mu, "ratio": stat / mu, "p": p,
            "periods": len(curves)}, pd.DataFrame(rows)


def fmt(name, r):
    return (f"{name:<52} {r['stat']*100:6.2f}% vs {r['null_mean']*100:6.2f}%  "
            f"x{r['ratio']:.2f}  p={r['p']:.4f}  (n={r['periods']})")


def main():
    df = load_ged()
    aries = periods(0)
    lo, hi = aries[0][1], aries[-1][2]
    df = df[(df["jd"] >= lo) & (df["jd"] < hi)].copy()
    print(f"GED events kept (where_prec<=4, ingress 1989..2025): {len(df):,}")

    summary = []

    def rec(kind, name, r):
        summary.append({"kind": kind, "test": name, **r})
        print(fmt(name, r))

    print("\nPRIMARY")
    r, yearly = run(df, aries)
    rec("primary", "Mars lines, orb 10, mean yearly share", r)
    yearly.to_csv(HERE / "yearly_shares_primary.csv", index=False)
    verdict = r["stat"] > r["null_mean"] and r["p"] < ALPHA
    print(f"  Supported (above null AND p < {ALPHA:.4f}): {verdict}")
    print(f"  Would pass uncorrected p < 0.05 with right direction: "
          f"{r['stat'] > r['null_mean'] and r['p'] < 0.05}")

    print("\nSECONDARY")
    r, yearly_d = run(df, aries, weight="best")
    rec("secondary", "Mars lines, orb 10, death-weighted mean yearly share", r)
    yearly_d.to_csv(HERE / "yearly_shares_deaths.csv", index=False)
    print(f"  Supported: {r['stat'] > r['null_mean'] and r['p'] < ALPHA}")

    print("\nEXPLORATORY")
    for orb in (5.0, 15.0):
        rec("exploratory", f"orb {orb:g}", run(df, aries, orb=orb)[0])
    for a in ANGLES:
        rec("exploratory", f"{a} line only", run(df, aries, angles=(a,))[0])
    names = {1: "state-based", 2: "non-state", 3: "one-sided"}
    for t, n in names.items():
        rec("exploratory", f"violence type {n}",
            run(df[df["type_of_violence"] == t], aries)[0])
    rec("exploratory", "event-weighted pooling", run(df, aries, pooled=True)[0])
    onsets = df.sort_values("jd").drop_duplicates("conflict_new_id")
    rec("exploratory", "conflict onsets (first event per conflict)",
        run(onsets, aries)[0])
    rec("exploratory", "Saturn lines (comparison)", run(df, aries, body=swe.SATURN)[0])
    for target, name in ((90, "Cancer"), (180, "Libra"), (270, "Capricorn")):
        rec("exploratory", f"Mars lines, {name} ingress, own quarter",
            run(df, periods(target))[0])

    pd.DataFrame(summary).to_csv(HERE / "results_summary.csv", index=False)
    print("\nWrote results_summary.csv, yearly_shares_primary.csv, "
          "yearly_shares_deaths.csv")


if __name__ == "__main__":
    main()
