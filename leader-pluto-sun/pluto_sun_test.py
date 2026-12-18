"""Locked test: transiting Pluto hard to the leader's natal Sun -> country targeted.

Implements HYPOTHESIS.txt exactly (committed ff0995b before this script existed).
Period 1970-01-01 .. 2014-12-31 only.
"""
from pathlib import Path

import numpy as np
import pandas as pd
import swisseph as swe

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
START, END = pd.Timestamp("1970-01-01"), pd.Timestamp("2014-12-31")
MIN_SHIFT, N_PERM, SEED = 30, 10_000, 20261218
THRESHOLD = 0.05 / 11
FLAG = swe.FLG_MOSEPH


def jd(ts):
    return swe.julday(ts.year, ts.month, ts.day, 12.0)


def lon(j, body):
    return swe.calc_ut(j, body, FLAG)[0][0]


def sep(a, b):
    return np.abs((np.asarray(a) - b + 180.0) % 360.0 - 180.0)


def load_spells():
    a = pd.read_csv(ROOT / "data-sets/archigos/1March_Archigos_4.1.txt", sep="\t", encoding="latin-1")
    b = pd.read_csv(ROOT / "leader-charts/leader_birthdates.csv")[["leadid", "final_borndate", "final_source", "flags"]]
    a = a.merge(b, on="leadid", how="left")
    a["start"] = pd.to_datetime(a.startdate, errors="coerce")
    a["end"] = pd.to_datetime(a.enddate, errors="coerce")
    a["born"] = pd.to_datetime(a.final_borndate, errors="coerce")
    a = a[a.start.notna() & a.end.notna()].copy()
    a["s"], a["e"] = a.start.clip(lower=START), a.end.clip(upper=END)
    a = a[a.s <= a.e].copy()
    a["ndays"] = (a.e - a.s).dt.days + 1
    a["clean_date"] = (a.final_source == "wikidata") & a["flags"].isna()
    return a.reset_index(drop=True)


def load_events():
    m = pd.read_csv(ROOT / "data-sets/cow-mid/MIDB 5.0.csv")
    m = m[(m.stday > 0) & (m.stmon > 0)].copy()
    m["date"] = pd.to_datetime(dict(year=m.styear, month=m.stmon, day=m.stday), errors="coerce")
    m = m[m.date.between(START, END)]
    sel = {"targets": m[(m.sidea == 0) & (m.orig == 1)], "all_entries": m,
           "initiators": m[(m.sidea == 1) & (m.orig == 1)], "force_entries": m[m.hostlev >= 4]}
    return {k: v[["ccode", "date"]].drop_duplicates().sort_values(["ccode", "date"]).reset_index(drop=True)
            for k, v in sel.items()}


def assign(ev, spells):
    sp = spells.sort_values("start")
    out = []
    for c, d in zip(ev.ccode, ev.date):
        cand = sp[(sp.ccode == c) & (sp.s <= d) & (sp.e >= d)]
        out.append(cand.index[-1] if len(cand) else -1)
    ev = ev.copy()
    ev["spell"] = out
    return ev


def run(ev, spells, transit, natal_body, angles, orb, rng, keep=None):
    j0 = jd(START)
    n = (END - START).days + 1
    tr = np.array([lon(j0 + i, transit) for i in range(n)])
    obs, perm, n_ev, used = 0, np.zeros(N_PERM), 0, 0
    for sid, g in ev[ev.spell >= 0].groupby("spell"):
        s = spells.loc[sid]
        if pd.isna(s.born) or s.ndays < 2 * MIN_SHIFT or (keep is not None and not keep(s)):
            continue
        d0 = (s.s - START).days
        sd = sep(tr[d0:d0 + s.ndays], lon(jd(s.born), natal_body))
        mask = np.zeros(s.ndays, bool)
        for a in angles:
            mask |= np.abs(sd - a) <= orb
        e = (g.date - s.s).dt.days.to_numpy()
        obs += int(mask[e].sum())
        shifts = rng.integers(MIN_SHIFT, s.ndays - MIN_SHIFT + 1, size=N_PERM)
        perm += mask[(e[None, :] + shifts[:, None]) % s.ndays].sum(1)
        n_ev += len(e)
        used += 1
    exp = perm.mean()
    p = (np.sum(perm >= obs) + 1) / (N_PERM + 1)
    return {"events": n_ev, "spells": used, "observed": obs, "expected": round(exp, 2),
            "ratio": round(obs / exp, 3) if exp else np.nan, "p_one_sided": round(p, 5)}


def main():
    spells = load_spells()
    events = {k: assign(v, spells) for k, v in load_events().items()}
    for k, v in events.items():
        print(f"{k:14s} country-days {len(v):5d}, in a spell {int((v.spell >= 0).sum()):5d}")
    rng = np.random.default_rng(SEED)
    P, S, SUN, MARS = swe.PLUTO, swe.SATURN, swe.SUN, swe.MARS
    hard = (0, 90, 180)
    plan = [
        ("PRIMARY", "targets", "Pluto hard natal Sun, orb 3", P, SUN, hard, 3, None),
        ("SECONDARY", "all_entries", "Pluto hard natal Sun, orb 3", P, SUN, hard, 3, None),
        ("R1", "targets", "orb 2", P, SUN, hard, 2, None),
        ("R2", "targets", "unflagged Wikidata dates only", P, SUN, hard, 3, lambda s: bool(s.clean_date)),
        ("R1", "all_entries", "orb 2", P, SUN, hard, 2, None),
        ("R2", "all_entries", "unflagged Wikidata dates only", P, SUN, hard, 3, lambda s: bool(s.clean_date)),
        ("E1", "initiators", "Pluto hard natal Sun", P, SUN, hard, 3, None),
        ("E2", "force_entries", "Pluto hard natal Sun", P, SUN, hard, 3, None),
        ("E3", "targets", "Pluto conjunct natal Sun", P, SUN, (0,), 3, None),
        ("E4", "targets", "Pluto square natal Sun", P, SUN, (90,), 3, None),
        ("E5", "targets", "Pluto opposite natal Sun", P, SUN, (180,), 3, None),
        ("E6", "targets", "Saturn hard natal Sun", S, SUN, hard, 3, None),
        ("E7", "targets", "Saturn hard natal Mars", S, MARS, hard, 3, None),
    ]
    rows = []
    for tag, oc, label, t, nb, ang, orb, keep in plan:
        r = run(events[oc], spells, t, nb, ang, orb, rng, keep)
        rows.append({"test": tag, "outcome": oc, "definition": label, **r})
        print(f"{tag:9s} {oc:13s} {label:32s} {r['observed']:4d} vs {r['expected']:7.2f} "
              f"({r['ratio']:.3f}x) p = {r['p_one_sided']:.5f}  [{r['events']} events, {r['spells']} spells]")
    df = pd.DataFrame(rows)
    df.to_csv(HERE / "results_summary.csv", index=False)
    pr = df.iloc[0]
    verdict = "SUPPORTED" if (pr.ratio > 1 and pr.p_one_sided < THRESHOLD) else "NOT SUPPORTED"
    print(f"\nPRIMARY verdict (ratio > 1 and p < {THRESHOLD:.4f}): {verdict}")


if __name__ == "__main__":
    main()
