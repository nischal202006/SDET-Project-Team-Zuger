"""Build the 5-minute temperature + voltage table for Part 13.3 from the Intel Berkeley Lab download.

Usage (from notebooks/data):  python3 -I make_intel_full.py
Input : data.txt.gz  (columns: date time epoch moteid temperature humidity light voltage)
Output: intel_temp_volt_5min_full.csv  (columns: time, T28 T29 T3 T9 T44 T41 T48 T31, V28 ... V31)

Unlike intel_temp_5min.csv (Part 13.2), readings above 45 degC are KEPT: they are the real battery-death
faults. Only physically meaningless temperatures (< 5 or > 130 degC) are dropped. Runs of up to 3 missing
bins are interpolated; longer gaps stay empty (NaN).
"""
import numpy as np
import pandas as pd

MOTES = [28, 29, 3, 9, 44, 41, 48, 31]
START, END = "2004-02-28 01:05:00", "2004-04-05 00:00:00"

df = pd.read_csv("data.txt.gz", sep=" ", header=None,
                 names=["date", "time", "epoch", "mote", "temp", "hum", "light", "volt"],
                 usecols=["date", "time", "mote", "temp", "volt"], on_bad_lines="skip")
df = df.dropna()
df = df[df["mote"].isin(MOTES)]
df["mote"] = df["mote"].astype(int)
df["t"] = pd.to_datetime(df["date"] + " " + df["time"], errors="coerce")
df = df.dropna(subset=["t"])
df = df[(df["temp"] >= 5) & (df["temp"] <= 130)]
df["bin"] = df["t"].dt.ceil("5min")                      # a bin is labelled by its end time

grid = pd.date_range(START, END, freq="5min")
out = pd.DataFrame(index=grid)


def fill_short_gaps(s, max_len=3):
    """Linear interpolation inside runs of at most max_len consecutive NaNs; longer runs stay NaN."""
    isna = s.isna().to_numpy()
    run_id = np.cumsum(np.r_[True, isna[1:] != isna[:-1]])
    run_len = pd.Series(isna).groupby(run_id).transform("size").to_numpy()
    short = isna & (run_len <= max_len)
    filled = s.interpolate(limit_area="inside")
    return s.where(~short, filled)


for m in MOTES:
    g = df[df["mote"] == m].groupby("bin")[["temp", "volt"]].mean().reindex(grid)
    out[f"T{m}"] = fill_short_gaps(g["temp"])
    out[f"V{m}"] = fill_short_gaps(g["volt"])

cols = [f"T{m}" for m in MOTES] + [f"V{m}" for m in MOTES]
out = out[cols]
out.index.name = "time"
out.to_csv("intel_temp_volt_5min_full.csv", float_format="%.4f")

print("rows:", len(out), "| first:", out.index[0], "| last:", out.index[-1])
for m in MOTES:
    T = out[f"T{m}"]
    hot = T[T > 50]
    first = hot.index[0] if len(hot) else None
    healthy = T[:first].iloc[:-1] if first is not None else T
    print(f"mote {m:2d}: NaN fraction {T.isna().mean():.3f} | healthy max before failure "
          f"{healthy.max():.1f} degC | first reading > 50 degC: {first}")
