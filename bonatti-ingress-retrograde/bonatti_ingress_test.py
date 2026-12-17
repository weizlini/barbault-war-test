"""Bonatti as written: Mars retrograde in the revolution of the year.

Implements the locked bonatti-ingress-retrograde/HYPOTHESIS.txt. In years when Mars
is retrograde at the Aries ingress, wars should not end between the ingress and
Mars's direct station. Null: the same window lengths placed at random other years'
ingresses (without replacement).
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import swisseph as swe

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "aries-ingress-mars-lines"))
sys.path.insert(0, str(ROOT / "war-ending-dates"))
from aries_ingress_mars_lines_test import sun_crossing  # noqa: E402
from mars_retrograde_endings_test import load_cow_wars, load_mid  # noqa: E402
from ucdp_after_direct_test import load_episodes, INTERSTATE  # noqa: E402

FLAGS = swe.FLG_MOSEPH | swe.FLG_SPEED
ALPHA = 0.05 / 10
N_DRAWS = 100_000
SEED = 20261216
J2000 = pd.Timestamp("2000-01-01")


def mars_speed(jd):
    return swe.calc_ut(jd, swe.MARS, FLAGS)[0][3]


def next_direct(jd):
    """Moment Mars's speed turns from negative to positive, after jd (bisection)."""
    a = jd
    while mars_speed(a + 1) < 0:
        a += 1
    b = a + 1
    for _ in range(40):
        m = (a + b) / 2
        if mars_speed(m) < 0:
            a = m
        else:
            b = m
    return (a + b) / 2


def ingress_table(target, y0, y1):
    """Per year: ingress jd, whether Mars is retrograde then, window end (station)."""
    rows = []
    for y in range(y0, y1 + 1):
        jd = sun_crossing(y, target)
        retro = mars_speed(jd) < 0
        rows.append({"year": y, "ingress_jd": jd, "retro": retro,
                     "station_jd": next_direct(jd) if retro else np.nan})
    t = pd.DataFrame(rows)
    t["length"] = t["station_jd"] - t["ingress_jd"]
    return t


def noon_jd(dates):
    return 2451545.0 + (pd.to_datetime(dates) - J2000).dt.days.to_numpy()


def count_in(ends_sorted, starts, lengths):
    lo = np.searchsorted(ends_sorted, starts, side="left")
    hi = np.searchsorted(ends_sorted, starts + lengths, side="left")
    return (hi - lo).sum(axis=-1)


def window_test(end_dates, table, y0, y1, offset=0.0, extra=None, seed=SEED):
    """Endings inside [ingress + offset, ingress + offset + span) for the
    ingress-retrograde years in y0..y1, vs the same spans at random years.
    span = window length (extra=None) or a fixed number of days after the station
    (offset = window length per year, span = extra)."""
    ends = np.sort(noon_jd(end_dates))
    t = table[(table["year"] >= y0) & (table["year"] <= y1)]
    r = t[t["retro"]]
    lengths = r["length"].to_numpy()
    offs = lengths + offset if extra is not None else np.full(len(r), offset)
    spans = np.full(len(r), float(extra)) if extra is not None else lengths
    obs = int(count_in(ends, r["ingress_jd"].to_numpy() + offs, spans))
    rng = np.random.default_rng(seed)
    years_ing = t["ingress_jd"].to_numpy()
    k = len(r)
    pick = np.argsort(rng.random((N_DRAWS, len(t))), axis=1)[:, :k]
    null = count_in(ends, years_ing[pick] + offs, spans)
    mu = null.mean()
    p = (np.sum(np.abs(null - mu) >= abs(obs - mu) - 1e-9) + 1) / (N_DRAWS + 1)
    return {"obs": obs, "expected": mu, "ratio": obs / mu if mu else np.nan, "p": p,
            "n_events": len(ends), "windows": k, "window_days": spans.sum()}


def fmt(name, r):
    return (f"{name:<52} {r['obs']:4d} vs {r['expected']:6.2f}  x{r['ratio']:.2f}  "
            f"p={r['p']:.4f}  (n={r['n_events']}, {r['windows']} windows, "
            f"{r['window_days']:.0f} days)")


def main():
    aries = ingress_table(0, 1816, 2023)
    w = aries[aries["retro"]][["year", "length"]]
    print(f"Ingress-retrograde years 1816-2023: {len(w)}, window days "
          f"{w['length'].sum():.0f}")
    aries.to_csv(HERE / "aries_ingress_years.csv", index=False)

    mid = load_mid()
    force = mid[mid["hostlev"].between(4, 5) & (mid["duration_days"] > 0)]
    alld = mid[mid["duration_days"] > 0]
    ep = load_episodes()
    nonint = ep[ep["type_of_conflict"] != INTERSTATE]
    ucdp1 = nonint[nonint["c_ependprec"] == 1]
    ucdp12 = nonint[nonint["c_ependprec"].isin([1, 2])]
    wars = load_cow_wars()

    summary = []

    def rec(kind, name, r):
        summary.append({"kind": kind, "test": name, **r})
        print(fmt(name, r))

    print("\nPRIMARY")
    r = window_test(force["end_date"], aries, 1816, 2014)
    rec("primary", "MID force-level dispute endings in windows", r)
    print(f"  Supported (fewer AND p < {ALPHA}): {r['obs'] < r['expected'] and r['p'] < ALPHA}")
    print(f"  Uncorrected p < 0.05 with right direction: "
          f"{r['obs'] < r['expected'] and r['p'] < 0.05}")
    t = aries[aries["retro"] & (aries["year"] <= 2014)]
    ends = noon_jd(force["end_date"])
    inwin = force[[any(a <= e < a + L for a, L in zip(t["ingress_jd"], t["length"]))
                   for e in ends]]
    inwin[["dispnum", "start_date", "end_date", "hostlev"]].to_csv(
        HERE / "primary_endings_in_windows.csv", index=False)

    print("\nSECONDARY")
    r = window_test(ucdp1["end_date"], aries, 1946, 2023)
    rec("secondary", "UCDP non-interstate exact-date endings", r)
    print(f"  Supported: {r['obs'] < r['expected'] and r['p'] < ALPHA}")

    print("\nEXPLORATORY")
    rec("exploratory", "COW interstate wars (latest end)",
        window_test(wars["end_date"], aries, 1816, 2007))
    rec("exploratory", "all MID disputes (>= 1 day)",
        window_test(alld["end_date"], aries, 1816, 2014))
    rec("exploratory", "UCDP endings, precision 1-2",
        window_test(ucdp12["end_date"], aries, 1946, 2023))
    rec("exploratory", "MID force endings in 30 days AFTER the station",
        window_test(force["end_date"], aries, 1816, 2014, extra=30))

    # ingress windows vs all other retrograde days (binomial on retro-day endings)
    days = pd.date_range("1816-01-01", "2014-12-31")
    jd = noon_jd(pd.Series(days))
    retro = np.array([mars_speed(j) < 0 for j in jd])
    inw = np.zeros(len(jd), bool)
    for a, L in zip(t["ingress_jd"], t["length"]):
        inw |= (jd >= a) & (jd < a + L)
    endc = pd.Series(force["end_date"].dt.normalize()).value_counts()
    cnt = pd.Series(days).map(endc).fillna(0).to_numpy()
    n_r = cnt[retro].sum()
    f = inw[retro].mean()
    obs = cnt[retro & inw].sum()
    rng = np.random.default_rng(SEED)
    sims = rng.binomial(int(n_r), f, N_DRAWS)
    mu = n_r * f
    p = (np.sum(np.abs(sims - mu) >= abs(obs - mu) - 1e-9) + 1) / (N_DRAWS + 1)
    rec("exploratory", "ingress windows vs other retrograde days (MID force)",
        {"obs": int(obs), "expected": mu, "ratio": obs / mu, "p": p,
         "n_events": int(n_r), "windows": len(t), "window_days": float(inw.sum())})

    for target, name in ((90, "Cancer"), (180, "Libra"), (270, "Capricorn")):
        y1 = 2013 if target == 270 else 2014      # Dec-2014 windows would run past the data
        q = ingress_table(target, 1816, y1)
        rec("exploratory", f"{name} ingress retrograde windows (MID force)",
            window_test(force["end_date"], q, 1816, y1))

    pd.DataFrame(summary).to_csv(HERE / "results_summary.csv", index=False)
    print("\nWrote results_summary.csv, aries_ingress_years.csv, "
          "primary_endings_in_windows.csv")


if __name__ == "__main__":
    main()
