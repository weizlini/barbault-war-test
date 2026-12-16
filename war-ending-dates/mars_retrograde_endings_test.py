"""Bonatti's rule: a war "will not come to an end until Mars goes direct".
Do wars (COW, 1816-2007) and militarized disputes (MID, 1816-2014) avoid ending while
Mars is retrograde?

The primary test is locked in HYPOTHESIS.txt (written before the first run): number of
COW war end dates on Mars-retrograde days vs expected, using a two-sided circular-shift
permutation test. Everything else is exploratory.
"""
from pathlib import Path
import numpy as np
import pandas as pd
import swisseph as swe

# --- CONFIGURATION ---
HERE = Path(__file__).resolve().parent
COW_CSV = HERE.parent / "data-sets" / "Inter-StateWarData_v4.0.csv"
MIDA_CSV = HERE.parent / "data-sets" / "cow-mid" / "MIDA 5.0.csv"
OUT_WARS_CSV = HERE / "cow_war_endings_mars.csv"
OUT_MID_CSV = HERE / "mid_endings_mars.csv"

START_DATE = "1816-01-01"
COW_END_DATE = "2007-12-31"
MID_END_DATE = "2014-12-31"
MIN_SHIFT_DAYS = 30
WINDOW_DAYS = 30            # for the "just after direct station" / "before retrograde station" windows


# ---------- helpers ----------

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


def build_mars(start: str, end: str) -> pd.DataFrame:
    dates = pd.date_range(start, end, freq="D")
    speed = np.empty(len(dates))
    for i, d in enumerate(dates):
        jd = swe.julday(d.year, d.month, d.day, 12.0, swe.GREG_CAL)
        speed[i] = swe.calc_ut(jd, swe.MARS, swe.FLG_MOSEPH | swe.FLG_SPEED)[0][3]
    retro = speed < 0
    # number each retrograde period; -1 when direct
    starts = retro & ~np.r_[False, retro[:-1]]
    period_id = np.where(retro, np.cumsum(starts) - 1, -1)
    # windows around stations
    station_direct = ~retro & np.r_[False, retro[:-1]]       # first direct day
    station_retro = starts                                   # first retrograde day
    after_direct = np.zeros(len(dates), bool)
    before_retro = np.zeros(len(dates), bool)
    for i in np.flatnonzero(station_direct):
        after_direct[i: i + WINDOW_DAYS] = True
    for i in np.flatnonzero(station_retro):
        before_retro[max(0, i - WINDOW_DAYS): i] = True
    return pd.DataFrame({"date": dates, "mars_speed": speed, "retro": retro, "period_id": period_id,
                         "after_direct": after_direct, "before_retro": before_retro})


# ---------- data ----------

def _date(y, m, d) -> pd.Series:
    ok = (y > 0) & (m.between(1, 12)) & (d.between(1, 31))
    out = pd.to_datetime(dict(year=y.where(ok, 2000), month=m.where(ok, 1), day=d.where(ok, 1)), errors="coerce")
    return out.where(ok)


def load_cow_wars() -> pd.DataFrame:
    raw = pd.read_csv(COW_CSV, encoding="latin1")
    num = lambda c: pd.to_numeric(raw[c], errors="coerce").fillna(-9)
    raw["start1"] = _date(num("StartYear1"), num("StartMonth1"), num("StartDay1"))
    raw["end1"] = _date(num("EndYear1"), num("EndMonth1"), num("EndDay1"))
    raw["end2"] = _date(num("EndYear2"), num("EndMonth2"), num("EndDay2"))
    raw["end_any"] = raw[["end1", "end2"]].max(axis=1)
    wars = raw.groupby("WarNum", as_index=False).agg(
        war_name=("WarName", "first"), start_date=("start1", "min"), end_date=("end_any", "max"))
    return wars.dropna(subset=["end_date"]).reset_index(drop=True)


def load_mid() -> pd.DataFrame:
    raw = pd.read_csv(MIDA_CSV)
    raw["start_date"] = _date(raw["styear"], raw["stmon"], raw["stday"])
    raw["end_date"] = _date(raw["endyear"], raw["endmon"], raw["endday"])
    raw = raw.dropna(subset=["start_date", "end_date"])
    raw = raw[raw["ongo2014"] == 0]
    raw["duration_days"] = (raw["end_date"] - raw["start_date"]).dt.days
    return raw.reset_index(drop=True)


# ---------- tests ----------

def counts_on(daily: pd.DataFrame, dates: pd.Series) -> np.ndarray:
    c = dates.value_counts()
    return daily["date"].map(c).fillna(0).to_numpy(dtype=float)


def fmt(obs, exp, p) -> str:
    return f"{obs:4.0f} vs {exp:6.1f} expected ({obs / exp:.2f}x, p = {p:.4f})"


def same_period_test(daily: pd.DataFrame, events: pd.DataFrame, min_shift: int) -> tuple[int, int, float, float]:
    """Literal reading: events that start AND end inside the same retrograde period.
    Null: circularly shift the retrograde-period labels against the fixed event dates."""
    idx = pd.Series(np.arange(len(daily)), index=daily["date"])
    ev = events[(events["start_date"] >= daily["date"].iloc[0]) & (events["end_date"] <= daily["date"].iloc[-1])]
    s_idx = idx.loc[ev["start_date"]].to_numpy()
    e_idx = idx.loc[ev["end_date"]].to_numpy()
    pid = daily["period_id"].to_numpy()
    n = len(pid)

    def stats(labels):
        st, en = labels[s_idx], labels[e_idx]
        started_retro = st >= 0
        return int((started_retro & (st == en)).sum()), int(started_retro.sum())

    obs, n_started = stats(pid)
    null = []
    for s in range(min_shift, n - min_shift + 1, 7):   # weekly steps keep it fast
        o, k = stats(np.roll(pid, s))
        null.append(o / k if k else np.nan)
    null = np.array(null)
    null = null[~np.isnan(null)]
    obs_rate = obs / n_started if n_started else np.nan
    exp_rate = float(null.mean())
    p = float((np.sum(np.abs(null - exp_rate) >= abs(obs_rate - exp_rate)) + 1) / (len(null) + 1))
    return obs, n_started, exp_rate, p


def main() -> None:
    wars = load_cow_wars()
    mid = load_mid()
    daily_cow = build_mars(START_DATE, COW_END_DATE)
    daily_mid = build_mars(START_DATE, MID_END_DATE)
    rmask_cow = daily_cow["retro"].to_numpy()
    rmask_mid = daily_mid["retro"].to_numpy()

    tag = lambda df, daily: df.merge(daily[["date", "retro", "mars_speed"]], left_on="end_date", right_on="date",
                                     how="left").drop(columns="date").rename(columns={"retro": "mars_retro_at_end"})
    tag(wars, daily_cow).to_csv(OUT_WARS_CSV, index=False)

    force = mid[mid["hostlev"].between(4, 5) & (mid["duration_days"] > 0)]
    tag(force[["dispnum", "start_date", "end_date", "duration_days", "hostlev"]], daily_mid).to_csv(OUT_MID_CSV, index=False)

    print("=== BONATTI: DO WARS AVOID ENDING WHILE MARS IS RETROGRADE? ===")
    print(f"Mars retrograde on {100 * rmask_cow.mean():.1f}% of days ({START_DATE} to {COW_END_DATE})\n")

    # PRIMARY (locked)
    obs, exp, p = circular_shift_mask_sum(counts_on(daily_cow, wars["end_date"]), rmask_cow, MIN_SHIFT_DAYS)
    supported = p < 0.05 and obs < exp
    print(f"--- PRIMARY: COW interstate war END dates (n = {len(wars)}) ---")
    print(f"  Ending on a retrograde day: {fmt(obs, exp, p)}")
    print(f"  Result: {'SUPPORTED' if supported else 'NOT SUPPORTED'}")

    # SECONDARY (locked)
    obs, exp, p = circular_shift_mask_sum(counts_on(daily_mid, force["end_date"]), rmask_mid, MIN_SHIFT_DAYS)
    supported2 = p < 0.05 and obs < exp
    print(f"--- SECONDARY: MID use-of-force/war disputes lasting >= 1 day (n = {len(force):,}) ---")
    print(f"  Ending on a retrograde day: {fmt(obs, exp, p)}")
    print(f"  Result: {'SUPPORTED' if supported2 else 'NOT SUPPORTED'}\n")

    # EXPLORATORY
    print("=== EXPLORATORY (no conclusions from these alone) ===\n")
    print("--- Literal reading: started while retrograde, ended BEFORE Mars went direct ---")
    for label, daily, ev in [("COW wars", daily_cow, wars), ("MID force >= 1 day", daily_mid, force)]:
        o, k, er, p = same_period_test(daily, ev, MIN_SHIFT_DAYS)
        print(f"  {label:20s}: {o} of {k} started-in-retrograde ended inside it "
              f"({o / k:.1%} vs {er:.1%} expected, p = {p:.4f})" if k else f"  {label}: none started in retrograde")

    print(f"\n--- Windows around stations (endings) ---")
    for label, daily, ev in [("COW wars", daily_cow, wars), ("MID force >= 1 day", daily_mid, force)]:
        y = counts_on(daily, ev["end_date"])
        a = circular_shift_mask_sum(y, daily["after_direct"].to_numpy(), MIN_SHIFT_DAYS)
        b = circular_shift_mask_sum(y, daily["before_retro"].to_numpy(), MIN_SHIFT_DAYS)
        print(f"  {label:20s}: {WINDOW_DAYS}d after direct station {fmt(*a)}")
        print(f"  {'':20s}  {WINDOW_DAYS}d before retro station {fmt(*b)}")

    print("\n--- All MID disputes (any hostility level, incl. single-day) ---")
    y = counts_on(daily_mid, mid["end_date"])
    print(f"  n = {len(mid):,}: ending on a retrograde day {fmt(*circular_shift_mask_sum(y, rmask_mid, MIN_SHIFT_DAYS))}")

    print(f"\nSaved {OUT_WARS_CSV.name} and {OUT_MID_CSV.name} to {HERE}")


if __name__ == "__main__":
    main()
