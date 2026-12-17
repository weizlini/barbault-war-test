"""Transits to national charts and dispute onsets: country-month panel.

Implements the locked national-chart-transits/HYPOTHESIS_v2.txt (which supersedes
HYPOTHESIS.txt). Charts: national-charts/charts.csv (USABLE rows).

Does adding transits to a country's OWN founding chart improve out-of-sample
prediction (train 1816-1969, test 1970-2014) of the months it enters a MID, beyond
a conflict-history baseline, compared with transits to other charts (chart-swap
permutation null)?
"""
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import swisseph as swe

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "national-chart-enemy-houses"))
import enemy_houses_test as eh  # noqa: E402  (chart loading, same as that test)

MIDB = ROOT / "data-sets" / "cow-mid" / "MIDB 5.0.csv"
CONTIG = ROOT / "data-sets" / "cow-contiguity" / "DirectContiguity320" / "contdird.csv"
MAJORS = ROOT / "data-sets" / "cow-system" / "majors2016.csv"

FLAGS = swe.FLG_MOSEPH
ALPHA = 0.05 / 9
L2 = 1.0
N_PERM = 1000
N_PERM_EXPLORATORY = 200
SEED = 20261216
FIRST, LAST = pd.Period("1816-01", "M"), pd.Period("2014-12", "M")
SPLIT = pd.Period("1970-01", "M")
MONTHS = pd.period_range(FIRST, LAST, freq="M")
NM = len(MONTHS)

TRANSITING = {"mars": swe.MARS, "saturn": swe.SATURN, "pluto": swe.PLUTO,
              "jupiter": swe.JUPITER, "venus": swe.VENUS}
NATAL = ("asc", "mc", "sun", "moon", "mars")
MALEFICS = ("mars", "saturn", "pluto")


# ------------------------------------------------------------------ charts
def load_charts():
    c = eh.load_charts()
    extra = []
    for jd in c["jd_ut"]:
        extra.append({"moon": swe.calc_ut(jd, swe.MOON, FLAGS)[0][0],
                      "venus": swe.calc_ut(jd, swe.VENUS, FLAGS)[0][0]})
    return pd.concat([c, pd.DataFrame(extra)], axis=1)


# ------------------------------------------------------------------ sky
def daily_sky():
    days = pd.date_range(FIRST.start_time, LAST.end_time.normalize(), freq="D")
    jd0 = swe.julday(1816, 1, 1, 12.0)
    lon = {p: np.empty(len(days)) for p in TRANSITING}
    for i in range(len(days)):
        jd = jd0 + i
        for p, b in TRANSITING.items():
            lon[p][i] = swe.calc_ut(jd, b, FLAGS)[0][0]
    month_idx = ((days.year - 1816) * 12 + days.month - 1).to_numpy()
    return lon, month_idx


def monthly_mean(daily_bool, month_idx):
    """(..., days) -> (..., months) fraction of days true."""
    counts = np.bincount(month_idx, minlength=NM)
    out = np.zeros(daily_bool.shape[:-1] + (NM,))
    flat = daily_bool.reshape(-1, daily_bool.shape[-1])
    of = out.reshape(-1, NM)
    for r in range(flat.shape[0]):
        of[r] = np.bincount(month_idx, weights=flat[r], minlength=NM) / counts
    return out


def hard_dist(x, n):
    d = (x - n) % 90.0
    return np.minimum(d, 90.0 - d)


def transit_features(charts, lon, month_idx, orb=3.0):
    """F[chart, month, 51]: 15 aspect features then 36 house features."""
    names = [f"{p}_hard_{n}" for p in MALEFICS for n in NATAL]
    names += [f"{p}_house{h}" for p in MALEFICS for h in range(1, 13)]
    F = np.zeros((len(charts), NM, len(names)), dtype=np.float32)
    for k, r in enumerate(charts.itertuples()):
        cols = []
        for p in MALEFICS:
            for n in NATAL:
                cols.append(hard_dist(lon[p], getattr(r, n)) <= orb)
        cusps = np.array([getattr(r, f"c{i}") for i in range(1, 13)])
        rel_c = (cusps - cusps[0]) % 360.0
        for p in MALEFICS:
            house = np.searchsorted(rel_c, (lon[p] - cusps[0]) % 360.0, side="right")
            for h in range(1, 13):
                cols.append(house == h)
        F[k] = monthly_mean(np.array(cols, dtype=float), month_idx).T
    return F, names


def benefic_features(charts, lon, month_idx, orb=3.0):
    names = [f"{p}_hard_{n}" for p in ("jupiter", "venus") for n in ("sun", "venus")]
    F = np.zeros((len(charts), NM, 4), dtype=np.float32)
    for k, r in enumerate(charts.itertuples()):
        cols = [hard_dist(lon[p], getattr(r, n)) <= orb
                for p in ("jupiter", "venus") for n in ("sun", "venus")]
        F[k] = monthly_mean(np.array(cols, dtype=float), month_idx).T
    return F, names


# ------------------------------------------------------------------ disputes
def month_of(y, m):
    return (np.asarray(y) - 1816) * 12 + np.asarray(m) - 1


def mid_arrays():
    """Per-ccode monthly outcome arrays and the baseline features."""
    b = pd.read_csv(MIDB)
    b["sm"] = month_of(b["styear"], b["stmon"])
    b["em"] = month_of(b["endyear"], b["endmon"])
    ccodes = np.sort(b["ccode"].unique())
    cix = {c: i for i, c in enumerate(ccodes)}
    nc = len(ccodes)

    def onset(mask):
        a = np.zeros((nc, NM))
        s = b[mask & (b["sm"] >= 0) & (b["sm"] < NM)]
        np.add.at(a, (s["ccode"].map(cix).to_numpy(), s["sm"].to_numpy()), 1)
        return a

    y = {"any": onset(np.ones(len(b), bool)),
         "force": onset(b["hostlev"] >= 4),
         "war": onset(b["hostlev"] == 5),
         "orig": onset(b["orig"] == 1)}
    end = np.zeros((nc, NM))
    s = b[(b["em"] >= 0) & (b["em"] < NM)]
    np.add.at(end, (s["ccode"].map(cix).to_numpy(), s["em"].to_numpy()), 1)
    y["end"] = end

    on = y["any"]
    cs = np.concatenate([np.zeros((nc, 1)), np.cumsum(on, axis=1)], axis=1)
    m = np.arange(NM)

    def window(lo, hi):            # onsets in months [m-hi, m-lo]
        a = np.clip(m - lo + 1, 0, NM)
        z = np.clip(m - hi, 0, NM)
        return cs[:, a] - cs[:, z]

    prev12 = window(1, 12)
    prev13_60 = window(13, 60)
    since = np.full((nc, NM), 600.0)
    for i in range(nc):
        last = -10 ** 6
        for t in range(NM):
            since[i, t] = min(600, t - last) if last > -10 ** 6 else 600
            if on[i, t] > 0:
                last = t
    # ongoing at start of month: started before m and not ended before m
    ongoing = np.zeros((nc, NM + 1))
    for r in b.itertuples():
        i = cix[r.ccode]
        lo, hi = max(r.sm + 1, 0), min(r.em + 1, NM)
        if lo < hi:
            ongoing[i, lo] += 1
            ongoing[i, hi] -= 1
    ongoing = np.cumsum(ongoing, axis=1)[:, :NM]

    major = np.zeros((nc, NM))
    for r in pd.read_csv(MAJORS).itertuples():
        if r.ccode in cix:
            lo = max(month_of(r.styear, r.stmonth), 0)
            hi = min(month_of(r.endyear, r.endmonth) + 1, NM)
            major[cix[r.ccode], lo:hi] = 1

    cont = pd.read_csv(CONTIG, usecols=["state1no", "state2no", "year", "conttype"])
    cont = cont[cont["state1no"].isin(cix) & cont["year"].between(1816, 2014)]
    land = np.zeros((nc, NM))
    nbr_active = np.zeros((nc, NM))
    active = (prev12 > 0).astype(float)
    for (s1, s2, yr, ct) in cont.itertuples(index=False):
        ms = slice((yr - 1816) * 12, (yr - 1816) * 12 + 12)
        if ct == 1:
            land[cix[s1], ms] += 1
        if s2 in cix:
            nbr_active[cix[s1], ms] += active[cix[s2], ms]
    world = window(1, 12).sum(axis=0, keepdims=True).repeat(nc, axis=0)

    base = np.stack([np.log1p(prev12), np.log1p(prev13_60), np.log1p(since),
                     np.log1p(ongoing), major, np.log1p(land),
                     np.log1p(nbr_active), np.log1p(world)], axis=-1)
    base_names = ["prev12", "prev13_60", "since_last", "ongoing", "major",
                  "land_neighbours", "neighbours_active", "world_prev12"]
    return cix, y, base.astype(np.float32), base_names


# ------------------------------------------------------------------ panel
def panel_rows(charts, keep):
    """Rows (chart, month): the chart in force on the 15th, one per country-month."""
    rows = []
    mid15 = MONTHS.to_timestamp() + pd.Timedelta(days=14)
    for cc, g in charts.loc[keep].groupby("ccode"):
        best = np.full(NM, -1)
        start_best = np.full(NM, np.datetime64("NaT"), dtype="datetime64[ns]")
        for k, r in g.iterrows():
            ok = (mid15 >= r["start"]) & (mid15 < r["end"])
            newer = ok & ((best < 0) | (r["start"] > start_best))
            best[newer] = k
            start_best[newer] = np.datetime64(r["start"])
        m = np.where(best >= 0)[0]
        rows.append(pd.DataFrame({"chart": best[m], "month": m, "ccode": cc}))
    return pd.concat(rows, ignore_index=True)


# ------------------------------------------------------------------ model
def fit_logit(X, y, beta0=None, iters=25):
    """L2-penalised logistic regression (intercept unpenalised), Newton/IRLS."""
    n, p = X.shape
    Xb = np.hstack([np.ones((n, 1), X.dtype), X])
    beta = np.zeros(p + 1) if beta0 is None else beta0.copy()
    pen = np.full(p + 1, L2)
    pen[0] = 0.0
    for _ in range(iters):
        eta = Xb @ beta
        mu = 1.0 / (1.0 + np.exp(-eta))
        w = mu * (1 - mu)
        grad = Xb.T @ (y - mu) - pen * beta
        H = (Xb * w[:, None]).T @ Xb + np.diag(pen)
        step = np.linalg.solve(H, grad)
        beta += step
        if np.max(np.abs(step)) < 1e-6:
            break
    return beta


def logloss(X, y, beta):
    eta = beta[0] + X @ beta[1:]
    return float(np.mean(np.logaddexp(0, eta) - y * eta))


class Design:
    """Holds standardized baseline + transit features for a panel."""

    def __init__(self, rows, base, cix, F, train_mask):
        self.rows, self.train = rows, train_mask
        ci = rows["ccode"].map(cix).to_numpy()
        self.B = base[ci, rows["month"].to_numpy()].astype(np.float64)
        self.F = F
        self.chart = rows["chart"].to_numpy()
        self.month = rows["month"].to_numpy()
        self.mu_b = self.B[train_mask].mean(0)
        self.sd_b = self.B[train_mask].std(0) + 1e-12
        self.Bz = (self.B - self.mu_b) / self.sd_b

    def transit(self, perm=None, cols=None):
        ch = self.chart if perm is None else perm[self.chart]
        T = self.F[ch, self.month].astype(np.float64)
        if cols is not None:
            T = T[:, cols]
        mu, sd = T[self.train].mean(0), T[self.train].std(0) + 1e-12
        return (T - mu) / sd


def delta(design, y, perm=None, cols=None, beta_base=None, warm=None,
          train=None, test=None):
    train = design.train if train is None else train
    test = ~design.train if test is None else test
    Bz = design.Bz
    if beta_base is None:
        beta_base = fit_logit(Bz[train], y[train])
    ll_base = logloss(Bz[test], y[test], beta_base)
    X = np.hstack([Bz, design.transit(perm, cols)])
    beta = fit_logit(X[train], y[train], beta0=warm)
    return ll_base - logloss(X[test], y[test], beta), beta, beta_base


def perm_test(design, y, n_perm, cols=None, train=None, test=None, seed=SEED,
              label=""):
    d_own, beta, bb = delta(design, y, cols=cols, train=train, test=test)
    charts_used = np.unique(design.chart)
    rng = np.random.default_rng(seed)
    null = np.empty(n_perm)
    t0 = time.time()
    for i in range(n_perm):
        perm = np.arange(design.F.shape[0])
        perm[charts_used] = rng.permutation(charts_used)
        null[i] = delta(design, y, perm=perm, cols=cols, beta_base=bb,
                        warm=beta, train=train, test=test)[0]
    p = (1 + np.sum(null >= d_own)) / (1 + n_perm)
    print(f"   [{label}: {n_perm} perms in {time.time() - t0:.0f}s]", flush=True)
    return {"D_own": d_own, "null_mean": null.mean(), "null_sd": null.std(),
            "p": p, "n_perm": n_perm}, beta


def fmt(name, r):
    return (f"{name:<46} D_own={r['D_own']*1e4:+8.3f}e-4  null "
            f"{r['null_mean']*1e4:+7.3f}±{r['null_sd']*1e4:.3f}e-4  p={r['p']:.4f}")


def main():
    t0 = time.time()
    charts = load_charts()
    lon, month_idx = daily_sky()
    print(f"sky + charts ready ({time.time() - t0:.0f}s); usable charts {len(charts)}",
          flush=True)
    F, fnames = transit_features(charts, lon, month_idx, 3.0)
    cix, Y, base, bnames = mid_arrays()
    print(f"features ready ({time.time() - t0:.0f}s)", flush=True)

    def setup(keep, Fm=F):
        rows = panel_rows(charts, keep)
        rows = rows[rows["ccode"].isin(cix)].reset_index(drop=True)
        train = (rows["month"] < (SPLIT - FIRST).n).to_numpy()
        d = Design(rows, base, cix, Fm, train)
        ys = {k: (v[rows["ccode"].map(cix).to_numpy(), rows["month"].to_numpy()] > 0)
              .astype(float) for k, v in Y.items()}
        return d, ys

    design, ys = setup(charts.index)
    r = design.rows
    print(f"panel: {len(r):,} chart-months, {r['ccode'].nunique()} countries; "
          f"train {design.train.sum():,} / test {(~design.train).sum():,}; "
          f"onset months train {ys['any'][design.train].sum():.0f} / "
          f"test {ys['any'][~design.train].sum():.0f}", flush=True)

    summary = []

    def rec(kind, name, res):
        summary.append({"kind": kind, "test": name, **res})
        print(fmt(name, res), flush=True)

    print("\nPRIMARY")
    res, beta = perm_test(design, ys["any"], N_PERM, label="primary")
    rec("primary", "any MID onset, own-chart transits (51)", res)
    sup = res["D_own"] > 0 and res["p"] < ALPHA
    print(f"  D_own > 0: {res['D_own'] > 0};  Supported (D_own>0 AND p<{ALPHA:.4f}): "
          f"{sup};  uncorrected p<0.05: {res['D_own'] > 0 and res['p'] < 0.05}")
    coef = pd.DataFrame({"feature": bnames + fnames, "coef_std": beta[1:]})
    coef.to_csv(HERE / "coefficients_primary.csv", index=False)
    asp = coef.iloc[len(bnames):len(bnames) + 15]
    print(f"  aspect coefficients positive: {(asp['coef_std'] > 0).sum()} of 15")

    print("\nSECONDARY")
    res, _ = perm_test(design, ys["force"], N_PERM, label="secondary")
    rec("secondary", "use-of-force onset (hostlev>=4)", res)
    print(f"  Supported: {res['D_own'] > 0 and res['p'] < ALPHA}")

    print("\nROBUSTNESS (primary statistic)")
    for name, keep in (("explicit times only (+USA)", charts.index[charts["explicit"]]),
                       ("flagged rows dropped", charts.index[~charts["flagged"]])):
        dd, yy = setup(keep)
        rec("robustness", name, perm_test(dd, yy["any"], N_PERM, label=name)[0])

    print(f"\nEXPLORATORY ({N_PERM_EXPLORATORY} permutations each)")
    NE = N_PERM_EXPLORATORY
    idx = {n: i for i, n in enumerate(fnames)}
    for p in MALEFICS:
        cols = [i for n, i in idx.items() if n.startswith(p + "_")]
        rec("exploratory", f"{p} features only",
            perm_test(design, ys["any"], NE, cols=cols, label=p)[0])
    for n in NATAL:
        cols = [i for k, i in idx.items() if k.endswith("_hard_" + n)]
        rec("exploratory", f"aspects to natal {n} only",
            perm_test(design, ys["any"], NE, cols=cols, label=n)[0])
    rec("exploratory", "house features only (36)",
        perm_test(design, ys["any"], NE, cols=list(range(15, 51)), label="houses")[0])
    rec("exploratory", "aspect features only (15)",
        perm_test(design, ys["any"], NE, cols=list(range(15)), label="aspects")[0])
    for orb in (1.0, 5.0):
        Fo, _ = transit_features(charts, lon, month_idx, orb)
        do, yo = setup(charts.index, Fo)
        rec("exploratory", f"orb {orb:g} deg",
            perm_test(do, yo["any"], NE, label=f"orb {orb}")[0])
    rec("exploratory", "war-level onsets (hostlev 5)",
        perm_test(design, ys["war"], NE, label="war")[0])
    rec("exploratory", "originator onsets (orig=1)",
        perm_test(design, ys["orig"], NE, label="orig")[0])
    rec("exploratory", "reverse split (train 1970-2014, test 1816-1969)",
        perm_test(design, ys["any"], NE, train=~design.train, test=design.train,
                  label="reverse")[0])
    Fb, _ = benefic_features(charts, lon, month_idx)
    db, yb = setup(charts.index, Fb)
    rec("exploratory", "benefics (Jup/Ven to Sun/Ven) vs dispute endings",
        perm_test(db, yb["end"], NE, label="benefic")[0])

    hc = coef.iloc[len(bnames) + 15:].sort_values("coef_std", ascending=False)
    hc.to_csv(HERE / "house_coefficients_ranked.csv", index=False)
    print("\nTop 5 planet-house coefficients (exploratory lead only):")
    print(hc.head(5).to_string(index=False))
    pd.DataFrame(summary).to_csv(HERE / "results_summary.csv", index=False)
    print(f"\nWrote results_summary.csv, coefficients_primary.csv, "
          f"house_coefficients_ranked.csv  (total {time.time() - t0:.0f}s)")


if __name__ == "__main__":
    main()
