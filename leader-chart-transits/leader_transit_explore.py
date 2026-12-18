"""Exploration: transits to leaders' natal charts vs their countries' MID entries.

Follows EXPLORATION_PLAN.txt. Uses ONLY event dates 1875-01-01 .. 1969-12-31.
The 1970-2014 holdout is never loaded into the analysis (MIDB rows after 1969 are
dropped immediately after reading).

Outputs (this folder):
  cells_<outcome>.csv      every transit/natal/aspect cell, ranked by p
  natal_between.csv        warlike natal aspects, between-leader comparison
  pvalue_summary.csv       how many cells reach p < 0.05 / 0.01 vs chance
  qq_<outcome>.svg         observed vs expected -log10(p)
"""
from pathlib import Path

import numpy as np
import pandas as pd
import swisseph as swe

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
START, END = pd.Timestamp("1875-01-01"), pd.Timestamp("1969-12-31")
ORB = 3.0
NATAL_ORB = 6.0
ECLIPSE_WINDOW = 90
MIN_SHIFT = 30
N_PERM = 2000
RNG = np.random.default_rng(20261217)
FLAG = swe.FLG_MOSEPH

TRANSIT = {"Sun": swe.SUN, "Mars": swe.MARS, "Jupiter": swe.JUPITER, "Saturn": swe.SATURN,
           "Uranus": swe.URANUS, "Neptune": swe.NEPTUNE, "Pluto": swe.PLUTO}
NATAL = {"Sun": swe.SUN, "Moon": swe.MOON, "Mercury": swe.MERCURY, "Venus": swe.VENUS,
         "Mars": swe.MARS, "Jupiter": swe.JUPITER, "Saturn": swe.SATURN,
         "Uranus": swe.URANUS, "Neptune": swe.NEPTUNE, "Pluto": swe.PLUTO}
ASPECTS = {"conjunction": [0], "opposition": [180], "square": [90], "trine": [120],
           "sextile": [60], "hard (conj/sq/opp)": [0, 90, 180]}
MALEFIC_HARD = {("Mars", "hard (conj/sq/opp)"), ("Saturn", "hard (conj/sq/opp)"),
                ("Pluto", "hard (conj/sq/opp)"), ("Uranus", "hard (conj/sq/opp)")}


def jd(ts):
    return swe.julday(ts.year, ts.month, ts.day, 12.0)


def lon(j, body):
    return swe.calc_ut(j, body, FLAG)[0][0]


def sep(a, b):
    """Angular separation in [0, 180]."""
    return np.abs((np.asarray(a) - np.asarray(b) + 180.0) % 360.0 - 180.0)


# ---------------------------------------------------------------- events
def load_events():
    m = pd.read_csv(ROOT / "data-sets" / "cow-mid" / "MIDB 5.0.csv")
    m = m[(m.stday > 0) & (m.stmon > 0)].copy()
    m["date"] = pd.to_datetime(dict(year=m.styear, month=m.stmon, day=m.stday), errors="coerce")
    m = m[m.date.between(START, END)]  # holdout rows dropped here
    out = {
        "initiators": m[(m.sidea == 1) & (m.orig == 1)],
        "all_entries": m,
        "targets": m[(m.sidea == 0) & (m.orig == 1)],
        "force_entries": m[m.hostlev >= 4],
    }
    return {k: v[["ccode", "date"]].drop_duplicates() for k, v in out.items()}


# ---------------------------------------------------------------- leaders
def load_spells():
    a = pd.read_csv(ROOT / "data-sets" / "archigos" / "1March_Archigos_4.1.txt", sep="\t", encoding="latin-1")
    b = pd.read_csv(ROOT / "leader-charts" / "leader_birthdates.csv")[["leadid", "final_borndate"]]
    a = a.merge(b, on="leadid", how="left")
    a["start"] = pd.to_datetime(a.startdate, errors="coerce")
    a["end"] = pd.to_datetime(a.enddate, errors="coerce")
    a["born"] = pd.to_datetime(a.final_borndate, errors="coerce")
    a = a[a.start.notna() & a.end.notna()]
    a["s"] = a.start.clip(lower=START)
    a["e"] = a.end.clip(upper=END)
    a = a[a.s <= a.e].copy()
    a["ndays"] = (a.e - a.s).dt.days + 1
    return a.reset_index(drop=True)


def assign(events, spells):
    """Spell in office for each country-day (the later-starting spell wins on handover days)."""
    sp = spells.sort_values("start")
    ev = events.sort_values(["ccode", "date"]).reset_index(drop=True)
    rows = []
    for c, d in zip(ev.ccode, ev.date):
        cand = sp[(sp.ccode == c) & (sp.s <= d) & (sp.e >= d)]
        rows.append(cand.index[-1] if len(cand) else -1)
    ev["spell"] = rows
    return ev


# ---------------------------------------------------------------- sky
def daily_transits():
    days = pd.date_range(START, END, freq="D")
    j0 = jd(START)
    arr = np.array([[lon(j0 + i, b) for b in TRANSIT.values()] for i in range(len(days))])
    return days, arr


def eclipses():
    out = []
    j = jd(START - pd.Timedelta(days=ECLIPSE_WINDOW + 5))
    end = jd(END)
    t = j
    while True:
        r = swe.sol_eclipse_when_glob(t, FLAG)
        tm = r[1][0]
        if tm > end:
            break
        out.append((tm, lon(tm, swe.SUN), "solar"))
        t = tm + 20
    t = j
    while True:
        r = swe.lun_eclipse_when(t, FLAG)
        tm = r[1][0]
        if tm > end:
            break
        out.append((tm, lon(tm, swe.MOON), "lunar"))
        t = tm + 20
    return out


def natal_positions(born):
    j = jd(born)
    return np.array([lon(j, b) for b in NATAL.values()])


def cell_names():
    names = [(t, n, a) for t in TRANSIT for n in NATAL for a in ASPECTS]
    names += [("Eclipse", "Sun", "conj/opp, 90 days"), ("Eclipse", "Mars", "conj/opp, 90 days")]
    return names


def spell_mask(day_idx, natal, tr, ecl, ecl_day):
    """Boolean matrix (days in spell x cells)."""
    cols = []
    for ti in range(len(TRANSIT)):
        s = sep(tr[day_idx, ti][:, None], natal[None, :])  # days x natal
        for ni in range(len(NATAL)):
            for angs in ASPECTS.values():
                m = np.zeros(len(day_idx), bool)
                for a in angs:
                    m |= np.abs(s[:, ni] - a) <= ORB
                cols.append(m)
    # eclipses: active for ECLIPSE_WINDOW days after an eclipse within ORB of conj/opp
    for ni in (0, 4):  # natal Sun, natal Mars
        hits = [d for d, (_, el, _) in zip(ecl_day, ecl)
                if min(sep(el, natal[ni]), 180 - sep(el, natal[ni])) <= ORB]
        m = np.zeros(len(day_idx), bool)
        for d in hits:
            m |= (day_idx >= d) & (day_idx < d + ECLIPSE_WINDOW)
        cols.append(m)
    return np.column_stack(cols)


# ---------------------------------------------------------------- scan
def scan(ev, spells, days, tr, ecl, ecl_day):
    ncell = len(cell_names())
    obs = np.zeros(ncell)
    perm = np.zeros((N_PERM, ncell))
    base_num = np.zeros(ncell)
    n_ev = 0
    used = 0
    for sid, g in ev[ev.spell >= 0].groupby("spell"):
        sp = spells.loc[sid]
        if pd.isna(sp.born) or sp.ndays < 2 * MIN_SHIFT:
            continue
        d0 = (sp.s - START).days
        day_idx = np.arange(d0, d0 + sp.ndays)
        mask = spell_mask(day_idx, natal_positions(sp.born), tr, ecl, ecl_day)
        e = ((g.date - sp.s).dt.days).to_numpy()
        T = sp.ndays
        obs += mask[e].sum(0)
        shifts = RNG.integers(MIN_SHIFT, T - MIN_SHIFT + 1, size=N_PERM)
        idx = (e[None, :] + shifts[:, None]) % T
        perm += mask[idx].sum(1)
        base_num += mask.mean(0) * len(e)
        n_ev += len(e)
        used += 1
    return obs, perm, base_num / max(n_ev, 1), n_ev, used


def pvalues(obs, perm):
    mu = perm.mean(0)
    dev_obs = np.abs(obs - mu)
    dev = np.abs(perm - mu)
    p = (np.sum(dev >= dev_obs - 1e-9, axis=0) + 1) / (len(perm) + 1)
    # per-permutation p-values (rank of each perm's deviation among all perms)
    order = np.sort(dev, axis=0)
    ranks_ge = len(perm) - np.array([np.searchsorted(order[:, c], dev[:, c] - 1e-9, side="left")
                                     for c in range(dev.shape[1])]).T
    p_perm = ranks_ge / len(perm)
    min_p = p_perm.min(1)
    p_fwer = np.array([(np.sum(min_p <= pc) + 1) / (len(perm) + 1) for pc in p])
    return mu, p, p_fwer


def qq_svg(p, path, title):
    p = np.sort(p)
    n = len(p)
    exp = -np.log10((np.arange(1, n + 1) - 0.5) / n)
    o = -np.log10(p)
    W, H, M = 420, 420, 50
    mx = max(exp.max(), o.max(), 3.5)
    X = lambda v: M + v / mx * (W - 2 * M)  # noqa: E731
    Y = lambda v: H - M - v / mx * (H - 2 * M)  # noqa: E731
    pts = "".join(f'<circle cx="{X(a):.1f}" cy="{Y(b):.1f}" r="2.2" fill="#3b6ea8" fill-opacity="0.6"/>'
                  for a, b in zip(exp, o))
    ticks = "".join(f'<text x="{X(t):.1f}" y="{H - M + 16}" font-size="10" text-anchor="middle">{t}</text>'
                    f'<text x="{M - 8}" y="{Y(t) + 3:.1f}" font-size="10" text-anchor="end">{t}</text>'
                    for t in range(int(mx) + 1))
    svg = (f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" font-family="sans-serif">'
           f'<rect width="{W}" height="{H}" fill="white"/>'
           f'<line x1="{X(0)}" y1="{Y(0)}" x2="{X(mx)}" y2="{Y(mx)}" stroke="#999" stroke-dasharray="4 3"/>'
           f'<line x1="{M}" y1="{H - M}" x2="{W - M}" y2="{H - M}" stroke="#333"/>'
           f'<line x1="{M}" y1="{M}" x2="{M}" y2="{H - M}" stroke="#333"/>{ticks}{pts}'
           f'<text x="{W / 2}" y="20" font-size="13" text-anchor="middle">{title}</text>'
           f'<text x="{W / 2}" y="{H - 12}" font-size="11" text-anchor="middle">expected -log10(p) under chance</text>'
           f'<text x="14" y="{H / 2}" font-size="11" text-anchor="middle" transform="rotate(-90 14 {H / 2})">observed -log10(p)</text>'
           '</svg>')
    path.write_text(svg)


# ---------------------------------------------------------------- between leaders
def natal_between(events, spells):
    sp = spells[spells.born.notna() & (spells.ndays >= 2 * MIN_SHIFT)].copy()
    pos = np.array([natal_positions(b) for b in sp.born])
    names = list(NATAL)
    pairs = {"Sun-Mars hard": ("Sun", "Mars"), "Mars-Saturn hard": ("Mars", "Saturn"),
             "Mars-Pluto hard": ("Mars", "Pluto")}
    rows = []
    for oc, ev in events.items():
        cnt = ev[ev.spell >= 0].groupby("spell").size()
        y = sp.index.map(cnt).fillna(0).to_numpy()
        yrs = sp.ndays.to_numpy() / 365.25
        for lab, (a, b) in pairs.items():
            s = sep(pos[:, names.index(a)], pos[:, names.index(b)])
            flag = np.zeros(len(sp), bool)
            for ang in (0, 90, 180):
                flag |= np.abs(s - ang) <= NATAL_ORB

            def ratio(f):
                r1 = y[f].sum() / yrs[f].sum()
                r0 = y[~f].sum() / yrs[~f].sum()
                return r1 / r0

            obs = ratio(flag)
            # permute flags within country to control each country's own belligerence
            groups = [np.where(sp.ccode.to_numpy() == c)[0] for c in np.unique(sp.ccode)]
            null = []
            for _ in range(N_PERM):
                f = flag.copy()
                for gidx in groups:
                    f[gidx] = RNG.permutation(f[gidx])
                null.append(ratio(f))
            null = np.log(np.array(null))
            p = (np.sum(np.abs(null - null.mean()) >= abs(np.log(obs) - null.mean()) - 1e-12) + 1) / (N_PERM + 1)
            rows.append({"outcome": oc, "natal_aspect": lab, "leaders_with": int(flag.sum()),
                         "leaders_without": int((~flag).sum()), "share_with": round(flag.mean(), 3),
                         "rate_ratio": round(obs, 3), "p": round(p, 4)})
    return pd.DataFrame(rows)


def main():
    events = load_events()
    spells = load_spells()
    print(f"spells overlapping 1875-1969: {len(spells)}; with birth date: {spells.born.notna().sum()}")
    events = {k: assign(v, spells) for k, v in events.items()}
    for k, v in events.items():
        sp = spells.loc[v.spell[v.spell >= 0]]
        print(f"{k:14s} country-days {len(v):5d} | in a spell {int((v.spell >= 0).sum()):5d} | "
              f"leader has birth date {int(sp.born.notna().sum()):5d}")

    days, tr = daily_transits()
    ecl = eclipses()
    j0 = jd(START)
    ecl_day = [int(round(t - j0)) for t, _, _ in ecl]
    print(f"eclipses: {len(ecl)}")

    names = cell_names()
    summ = []
    for oc, ev in events.items():
        obs, perm, base, n_ev, used = scan(ev, spells, days, tr, ecl, ecl_day)
        mu, p, p_fwer = pvalues(obs, perm)
        df = pd.DataFrame(names, columns=["transit", "natal", "aspect"])
        df["base_share"] = base.round(4)
        df["observed"] = obs.astype(int)
        df["expected"] = mu.round(2)
        df["ratio"] = (obs / np.where(mu > 0, mu, np.nan)).round(3)
        df["p"] = p.round(4)
        df["p_fwer"] = p_fwer.round(4)
        df["malefic_hard"] = [(t, a) in MALEFIC_HARD for t, n, a in names]
        df = df.sort_values("p")
        df.to_csv(HERE / f"cells_{oc}.csv", index=False)
        qq_svg(p, HERE / f"qq_{oc}.svg", f"{oc}: {len(p)} cells, {n_ev} events")
        k = len(p)
        summ.append({"outcome": oc, "events_used": n_ev, "leader_spells_used": used, "cells": k,
                     "p<0.05": int((p < 0.05).sum()), "expected_p<0.05": round(0.05 * k, 1),
                     "p<0.01": int((p < 0.01).sum()), "expected_p<0.01": round(0.01 * k, 1),
                     "min_p": p.min(), "min_p_fwer": p_fwer.min()})
        print(f"\n=== {oc}: {n_ev} events in {used} leader spells ===")
        print(df.head(12).to_string(index=False))
        sm = df[(df.transit == "Mars") & (df.natal == "Sun")]
        print("Mars to natal Sun:\n" + sm[["aspect", "base_share", "observed", "expected", "ratio", "p"]].to_string(index=False))
    s = pd.DataFrame(summ)
    s.to_csv(HERE / "pvalue_summary.csv", index=False)
    print("\n" + s.to_string(index=False))

    nb = natal_between(events, spells)
    nb.to_csv(HERE / "natal_between.csv", index=False)
    print("\nNatal 'warlike' aspects, between leaders (within-country permutation):")
    print(nb.to_string(index=False))


if __name__ == "__main__":
    main()
