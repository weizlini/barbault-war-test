"""Replication of the COW lead: do conflict endings pile up in the 30 days after Mars
stations direct? Independent data: UCDP Conflict Termination Dataset v4-2024,
non-interstate episodes with exactly coded end dates (1946-2023).

The primary test is locked in HYPOTHESIS_2_ucdp_after_direct.txt (written before the
first run). Everything else is exploratory.
"""
from pathlib import Path
import numpy as np
import pandas as pd

from mars_retrograde_endings_test import build_mars, circular_shift_mask_sum, counts_on, fmt

# --- CONFIGURATION ---
HERE = Path(__file__).resolve().parent
UCDP_CSV = HERE.parent / "data-sets" / "ucdp-termination" / "UCDPConflictTerminationDataset_v4_2024_Conflict.csv"
OUT_CSV = HERE / "ucdp_endings_mars.csv"

START_DATE = "1946-01-01"
END_DATE = "2023-12-31"
MIN_SHIFT_DAYS = 30
INTERSTATE = 2
DELIBERATE_OUTCOMES = (1, 2, 3, 4)   # peace agreement, ceasefire, victory A, victory B


def load_episodes() -> pd.DataFrame:
    raw = pd.read_csv(UCDP_CSV)
    ep = raw[raw["c_epterm"] == 1].drop_duplicates("c_epid").copy()
    ep["end_date"] = pd.to_datetime(ep["c_ependdate"], errors="coerce")
    ep = ep.dropna(subset=["end_date"])
    ep = ep[(ep["end_date"] >= START_DATE) & (ep["end_date"] <= END_DATE)]
    return ep[["c_epid", "conflict_id", "location", "side_b", "type_of_conflict",
               "c_outcome", "c_ependprec", "end_date"]].reset_index(drop=True)


def after_direct_mask(daily: pd.DataFrame, window: int) -> np.ndarray:
    retro = daily["retro"].to_numpy()
    first_direct = ~retro & np.r_[False, retro[:-1]]
    m = np.zeros(len(daily), bool)
    for i in np.flatnonzero(first_direct):
        m[i: i + window] = True
    return m


def main() -> None:
    ep = load_episodes()
    daily = build_mars(START_DATE, END_DATE)
    win30 = daily["after_direct"].to_numpy()          # first direct day + 29 days
    win60 = after_direct_mask(daily, 60)
    retro = daily["retro"].to_numpy()

    ep = ep.merge(daily[["date", "retro", "after_direct"]], left_on="end_date", right_on="date",
                  how="left").drop(columns="date")
    ep.to_csv(OUT_CSV, index=False)

    nonint = ep[ep["type_of_conflict"] != INTERSTATE]
    primary = nonint[nonint["c_ependprec"] == 1]
    secondary = nonint[nonint["c_ependprec"].isin([1, 2])]

    print("=== REPLICATION: CONFLICT ENDINGS IN THE 30 DAYS AFTER MARS STATIONS DIRECT (UCDP) ===")
    print(f"{START_DATE} to {END_DATE}: after-direct window covers {100 * win30.mean():.1f}% of days; "
          f"retrograde {100 * retro.mean():.1f}%\n")

    obs, exp, p = circular_shift_mask_sum(counts_on(daily, primary["end_date"]), win30, MIN_SHIFT_DAYS)
    supported = p < 0.05 and obs > exp
    print(f"--- PRIMARY: non-interstate episodes, exact end date (n = {len(primary)}) ---")
    print(f"  Endings in after-direct window: {fmt(obs, exp, p)}")
    print(f"  Result: {'SUPPORTED' if supported else 'NOT SUPPORTED'}")

    obs, exp, p = circular_shift_mask_sum(counts_on(daily, secondary["end_date"]), win30, MIN_SHIFT_DAYS)
    supported2 = p < 0.05 and obs > exp
    print(f"--- SECONDARY: non-interstate, end date exact or day-assigned (n = {len(secondary)}) ---")
    print(f"  Endings in after-direct window: {fmt(obs, exp, p)}")
    print(f"  Result: {'SUPPORTED' if supported2 else 'NOT SUPPORTED'}\n")

    print("=== EXPLORATORY (no conclusions from these alone) ===")
    y = counts_on(daily, primary["end_date"])
    print(f"  Primary sample, endings on RETROGRADE days:      {fmt(*circular_shift_mask_sum(y, retro, MIN_SHIFT_DAYS))}")
    print(f"  Primary sample, 60-day after-direct window:      {fmt(*circular_shift_mask_sum(y, win60, MIN_SHIFT_DAYS))}")
    delib = primary[primary["c_outcome"].isin(DELIBERATE_OUTCOMES)]
    print(f"  Deliberate endings only (n = {len(delib):3d}), 30d window: "
          f"{fmt(*circular_shift_mask_sum(counts_on(daily, delib['end_date']), win30, MIN_SHIFT_DAYS))}")
    inter = ep[(ep["type_of_conflict"] == INTERSTATE) & (ep["c_ependprec"] == 1)]
    print(f"  Interstate only (n = {len(inter):3d}, overlaps COW), 30d:  "
          f"{fmt(*circular_shift_mask_sum(counts_on(daily, inter['end_date']), win30, MIN_SHIFT_DAYS))}")

    print(f"\nSaved per-episode table to {OUT_CSV}")


if __name__ == "__main__":
    main()
