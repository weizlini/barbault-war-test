"""Enemy in the 7th or 12th house of a national chart.

Implements the locked national-chart-enemy-houses/HYPOTHESIS.txt with the charts in
national-charts/charts.csv (rules in national-charts/CHART_RULE.txt).

Unit: directed pairs of charts (host H, guest G). Hit = G's point (Ascendant by
default) in H's 7th or 12th house. Null: within each host, the "fought" label is
shuffled among the host's plausible guests (contiguous or major-power pairs, plus
every fought pair), keeping the number of fought guests per host. For a hit count
that is a sum of independent hypergeometric draws, one per host.
"""
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
import swisseph as swe

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
CHARTS = ROOT / "national-charts" / "charts.csv"
MIDB = ROOT / "data-sets" / "cow-mid" / "MIDB 5.0.csv"
MIDA = ROOT / "data-sets" / "cow-mid" / "MIDA 5.0.csv"
CONTIG = ROOT / "data-sets" / "cow-contiguity" / "DirectContiguity320" / "contdird.csv"
MAJORS = ROOT / "data-sets" / "cow-system" / "majors2016.csv"

FLAGS = swe.FLG_MOSEPH
USABLE = ("explicit", "start_of_day", "astrological_standard")
FLAG_WORDS = ("CONFLICT", "APPROX", "SESSION_START", "TZ_UNCERTAIN")
ALPHA = 0.05 / 8
N_DRAWS = 100_000
SEED = 20261216
LAST_DAY = pd.Timestamp("2014-12-31")       # end of MID coverage
FAR = pd.Timestamp("2100-01-01")


# ------------------------------------------------------------------ charts
def load_charts():
    c = pd.read_csv(CHARTS, dtype=str)
    c = c[c["time_basis"].isin(USABLE)].reset_index(drop=True)
    c["ccode"] = c["ccode"].astype(int)
    c["start"] = pd.to_datetime(c["effective_from"])
    c["end"] = pd.to_datetime(c["valid_to"], errors="coerce").fillna(FAR)
    c["flagged"] = c["notes"].fillna("").str.contains("|".join(FLAG_WORDS))
    c["explicit"] = c["time_basis"].isin(("explicit", "astrological_standard"))
    pts = [chart_points(r) for r in c.itertuples()]
    return pd.concat([c, pd.DataFrame(pts)], axis=1)


def chart_points(r):
    lat, lon = float(r.lat), float(r.lon)
    off = lon / 15.0 if r.utc_offset.strip().upper() == "LMT" else float(r.utc_offset)
    y, m, d = (int(x) for x in r.date_local.split("-"))
    hh, mm = (int(x) for x in r.time_local.split(":")[:2])
    jd = swe.julday(y, m, d, hh + mm / 60.0) - off / 24.0
    cusps, ascmc = swe.houses_ex(jd, lat, lon, b"P")
    out = {"jd_ut": jd, "asc": ascmc[0], "mc": ascmc[1]}
    for i, cu in enumerate(cusps[:12], 1):
        out[f"c{i}"] = cu
    for name, body in (("sun", swe.SUN), ("mars", swe.MARS)):
        out[name] = swe.calc_ut(jd, body, FLAGS)[0][0]
    return out


def house_placidus(x, cusps):
    """House (1-12) of ecliptic longitude x for 12 cusps."""
    for i in range(12):
        a, b = cusps[i], cusps[(i + 1) % 12]
        if (x - a) % 360 < (b - a) % 360:
            return i + 1
    raise ValueError("no house")


def house_wholesign(x, asc):
    return int((x // 30 - asc // 30) % 12) + 1


# ------------------------------------------------------------------ disputes
def mid_pairs():
    """Opposite-side participant pairs: ccode_a, ccode_b, date, war, both_orig."""
    b = pd.read_csv(MIDB)
    a = pd.read_csv(MIDA)[["dispnum", "hostlev"]].rename(columns={"hostlev": "dlev"})
    b = b.merge(a, on="dispnum")
    day = b["stday"].where(b["stday"] > 0, 15)
    mon = b["stmon"].where(b["stmon"] > 0, 7)
    b["date"] = pd.to_datetime(dict(year=b["styear"], month=mon, day=day))
    rows = []
    for dn, g in b.groupby("dispnum"):
        A, B = g[g["sidea"] == 1], g[g["sidea"] == 0]
        for ra in A.itertuples():
            for rb in B.itertuples():
                rows.append((dn, ra.ccode, rb.ccode, max(ra.date, rb.date),
                             ra.dlev == 5, ra.orig == 1 and rb.orig == 1))
    return pd.DataFrame(rows, columns=["dispnum", "c1", "c2", "date", "war", "orig"])


def chart_at(charts, ccode, date):
    m = charts[(charts["ccode"] == ccode) & (charts["start"] <= date)
               & (date < charts["end"])]
    return None if m.empty else m.sort_values("start").index[-1]


# ------------------------------------------------------------------ pairs
def plausible_chart_pairs(charts):
    cont = pd.read_csv(CONTIG, usecols=["state1no", "state2no", "year"])
    cont_years = {}
    for s1, s2, y in cont.itertuples(index=False):
        cont_years.setdefault(frozenset((s1, s2)), set()).add(y)
    maj = pd.read_csv(MAJORS)
    major_years = {}
    for r in maj.itertuples():
        major_years.setdefault(r.ccode, set()).update(range(r.styear, r.endyear + 1))
    out = set()
    for i, j in combinations(charts.index, 2):
        ci, cj = charts.at[i, "ccode"], charts.at[j, "ccode"]
        if ci == cj:
            continue
        lo = max(charts.at[i, "start"], charts.at[j, "start"], pd.Timestamp("1816-01-01"))
        hi = min(charts.at[i, "end"], charts.at[j, "end"], LAST_DAY + pd.Timedelta(days=1))
        if lo >= hi:
            continue
        years = set(range(lo.year, (hi - pd.Timedelta(days=1)).year + 1))
        if (years & cont_years.get(frozenset((ci, cj)), set())
                or years & major_years.get(ci, set())
                or years & major_years.get(cj, set())):
            out.add(frozenset((i, j)))
    return out


def fought_chart_pairs(charts, mp):
    """dict frozenset(chart_i, chart_j) -> number of disputes."""
    cache, out = {}, {}
    for r in mp.itertuples():
        key_i, key_j = (r.c1, r.date), (r.c2, r.date)
        for k in (key_i, key_j):
            if k not in cache:
                cache[k] = chart_at(charts, *k)
        i, j = cache[key_i], cache[key_j]
        if i is None or j is None or i == j:
            continue
        p = frozenset((i, j))
        out.setdefault(p, set()).add(r.dispnum)
    return {p: len(s) for p, s in out.items()}


def directed(charts, plausible, fought):
    rows = []
    for p in plausible | set(fought):
        i, j = tuple(p)
        n = fought.get(p, 0)
        for h, g in ((i, j), (j, i)):
            rows.append((h, g, n > 0, n))
    return pd.DataFrame(rows, columns=["host", "guest", "fought", "n_disputes"])


def add_houses(d, charts, point="asc"):
    cusps = charts[[f"c{k}" for k in range(1, 13)]].to_numpy()
    d = d.copy()
    x = charts[point].to_numpy()[d["guest"].to_numpy()]
    d["house"] = [house_placidus(xx, cusps[h]) for xx, h in zip(x, d["host"])]
    d["house_ws"] = [house_wholesign(xx, charts.at[h, "asc"]) for xx, h in
                     zip(x, d["host"])]
    return d


# ------------------------------------------------------------------ test
def per_host_test(d, hit, rng_seed=SEED):
    d = d.assign(hit=hit)
    g = d.groupby("host").agg(n=("hit", "size"), h=("hit", "sum"),
                              k=("fought", "sum"))
    g = g[(g["k"] > 0) & (g["k"] < g["n"])]       # others contribute a constant
    obs = int(d.loc[d["fought"] & d["host"].isin(g.index), "hit"].sum())
    const = int(d.loc[d["fought"] & ~d["host"].isin(g.index), "hit"].sum())
    rng = np.random.default_rng(rng_seed)
    n, h, k = g["n"].to_numpy(), g["h"].to_numpy(), g["k"].to_numpy()
    draws = rng.hypergeometric(h, n - h, k, size=(N_DRAWS, len(g))).sum(axis=1)
    mu = (k * h / n).sum()
    p = (np.sum(np.abs(draws - mu) >= abs(obs - mu) - 1e-9) + 1) / (N_DRAWS + 1)
    fought = d[d["fought"]]
    other = d[~d["fought"]]
    return {"hits": obs + const, "expected": mu + const,
            "ratio": (obs + const) / (mu + const), "p": p,
            "fought_pairs": len(fought), "hit_rate_fought": fought["hit"].mean(),
            "hit_rate_not_fought": other["hit"].mean() if len(other) else np.nan,
            "directed_pairs": len(d)}


def per_host_weighted(d, hit, n_draws=N_DRAWS, rng_seed=SEED):
    """Disputes counted: statistic = sum of n_disputes over hits; null permutes the
    n_disputes values among each host's plausible guests."""
    d = d.assign(hit=hit)
    rng = np.random.default_rng(rng_seed)
    obs = float((d["n_disputes"] * d["hit"]).sum())
    total = np.zeros(n_draws)
    for _, g in d.groupby("host"):
        w = g["n_disputes"].to_numpy(float)
        x = g["hit"].to_numpy(float)
        if w.sum() == 0 or x.sum() in (0, len(x)):
            total += (w * x).sum()
            continue
        for s in range(0, n_draws, 20_000):
            m = min(20_000, n_draws - s)
            perm = np.argsort(rng.random((m, len(w))), axis=1)
            total[s:s + m] += w[perm] @ x
    mu = total.mean()
    p = (np.sum(np.abs(total - mu) >= abs(obs - mu) - 1e-9) + 1) / (n_draws + 1)
    return {"hits": obs, "expected": mu, "ratio": obs / mu, "p": p,
            "fought_pairs": int(d["fought"].sum()), "directed_pairs": len(d)}


def build(charts, mp, keep=None):
    """Directed pairs for the charts in `keep` (index subset)."""
    ch = charts if keep is None else charts.loc[keep]
    plaus = plausible_chart_pairs(ch)
    fought = fought_chart_pairs(ch, mp)
    return directed(ch, plaus, fought)


def fmt(name, r):
    return (f"{name:<44} hits {r['hits']:7.1f} vs {r['expected']:7.1f}  "
            f"x{r['ratio']:.2f}  p={r['p']:.4f}  (fought directed pairs "
            f"{r['fought_pairs']}, all {r['directed_pairs']})")


def main():
    charts = load_charts()
    charts.drop(columns=["source", "notes"]).to_csv(HERE / "chart_points.csv",
                                                    index_label="chart_id")
    print(f"usable charts: {len(charts)} ({charts['ccode'].nunique()} countries)")
    mp = mid_pairs()

    d = build(charts, mp)
    d = add_houses(d, charts, "asc")
    summary = []

    def rec(kind, name, r):
        summary.append({"kind": kind, "test": name, **r})
        print(fmt(name, r))

    print("\nPRIMARY")
    hit = d["house"].isin((7, 12))
    r = per_host_test(d, hit)
    rec("primary", "guest Asc in host 7th/12th (Placidus)", r)
    print(f"  hit rate fought {r['hit_rate_fought']:.3f} vs not fought "
          f"{r['hit_rate_not_fought']:.3f}")
    print(f"  Supported (more hits AND p < {ALPHA:.5f}): "
          f"{r['hits'] > r['expected'] and r['p'] < ALPHA}")
    print(f"  Uncorrected p < 0.05 with right direction: "
          f"{r['hits'] > r['expected'] and r['p'] < 0.05}")
    d.assign(hit=hit).merge(
        charts[["country", "regime"]], left_on="host", right_index=True).merge(
        charts[["country", "regime"]], left_on="guest", right_index=True,
        suffixes=("_host", "_guest")).to_csv(HERE / "directed_pairs.csv", index=False)

    print("\nSECONDARY")
    ds = add_houses(d[["host", "guest", "fought", "n_disputes"]], charts, "sun")
    r = per_host_test(ds, ds["house"].isin((7, 12)))
    rec("secondary", "guest Sun in host 7th/12th (Placidus)", r)
    print(f"  Supported: {r['hits'] > r['expected'] and r['p'] < ALPHA}")

    print("\nROBUSTNESS (primary statistic)")
    for name, keep in (("explicit times only (+USA)", charts.index[charts["explicit"]]),
                       ("flagged rows dropped", charts.index[~charts["flagged"]])):
        dd = add_houses(build(charts, mp, keep), charts, "asc")
        rec("robustness", name, per_host_test(dd, dd["house"].isin((7, 12))))

    print("\nEXPLORATORY")
    rec("exploratory", "7th house only", per_host_test(d, d["house"] == 7))
    rec("exploratory", "12th house only", per_host_test(d, d["house"] == 12))
    rec("exploratory", "whole-sign 7th/12th",
        per_host_test(d, d["house_ws"].isin((7, 12))))
    for name, sub in (("war-level disputes only", mp[mp["war"]]),
                      ("originators only", mp[mp["orig"]])):
        f = fought_chart_pairs(charts, sub)
        dd = d.copy()
        dd["fought"] = [frozenset((h, g)) in f for h, g in zip(dd["host"], dd["guest"])]
        rec("exploratory", name, per_host_test(dd, dd["house"].isin((7, 12))))
    dm = add_houses(d[["host", "guest", "fought", "n_disputes"]], charts, "mars")
    rec("exploratory", "guest Mars in host 7th/12th",
        per_host_test(dm, dm["house"].isin((7, 12))))
    rec("exploratory", "disputes counted (not pairs)",
        per_host_weighted(d, d["house"].isin((7, 12)).astype(int)))

    pd.DataFrame(summary).to_csv(HERE / "results_summary.csv", index=False)
    print("\nWrote chart_points.csv, directed_pairs.csv, results_summary.csv")


if __name__ == "__main__":
    main()
