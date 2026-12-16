"""Build national-charts/charts.csv from the first-pass regional files and the
second-pass replacements.

- First pass: regions/*_charts.csv (one file per region).
- Second pass: second_pass/*.csv. A second-pass row replaces the first-pass row
  with the same ccode and regime; a row whose regime is "<original> [part: ...]"
  replaces the original row too (the original is split into parts).
- effective_from = the later of valid_from and the chart's own date, so no chart is
  ever applied to a dispute that starts before the chart existed (CHART_RULE.txt
  rule 6).
"""
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
COLS = ("ccode,country,regime,valid_from,valid_to,date_local,time_local,utc_offset,"
        "place,lat,lon,tier,time_basis,source,notes").split(",")


def read(files, label):
    parts = []
    for f in sorted(files):
        d = pd.read_csv(f, dtype=str)
        assert list(d.columns) == COLS, f"{f}: unexpected columns"
        d["pass"] = label
        parts.append(d)
    return pd.concat(parts, ignore_index=True)


def main():
    first = read((HERE / "regions").glob("*_charts.csv"), "first")
    second = read((HERE / "second_pass").glob("*.csv"), "second")
    second["base_regime"] = second["regime"].str.replace(r"\s*\[part:.*\]$", "",
                                                         regex=True)
    key = set(zip(second["ccode"], second["base_regime"]))
    missing = key - set(zip(first["ccode"], first["regime"]))
    assert not missing, f"second-pass rows match no first-pass row: {missing}"
    keep = [k not in key for k in zip(first["ccode"], first["regime"])]
    out = pd.concat([first[keep], second.drop(columns="base_regime")],
                    ignore_index=True)
    out["time_basis"] = out["time_basis"].str.strip()
    vf = pd.to_datetime(out["valid_from"], errors="coerce")
    dl = pd.to_datetime(out["date_local"], errors="coerce")
    out["effective_from"] = vf.where(dl.isna() | (vf >= dl), dl).dt.strftime("%Y-%m-%d")
    out = out.sort_values(["ccode", "effective_from"],
                          key=lambda s: pd.to_numeric(s, errors="coerce")
                          if s.name == "ccode" else s)
    out.to_csv(HERE / "charts.csv", index=False)
    print(f"{len(out)} rows ({(out['pass'] == 'second').sum()} from second pass)")
    print(out["time_basis"].value_counts().to_string())


if __name__ == "__main__":
    main()
