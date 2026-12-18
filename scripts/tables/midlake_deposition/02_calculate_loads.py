"""Allocate each collection's nutrient loads to the 16-day and 69-day study windows."""
import csv
from datetime import datetime
import hashlib
import math
from pathlib import Path

SOURCE = Path("data/lake_environmental_data/deposition/WY2025_TERC_Midlake_AD_Data_FINAL_edit3.csv")
OUT = Path("midlake_mg_rates")
ANALYTES = ("NO3", "NH4", "DIN", "TKN", "TN", "SRP", "TP")
WINDOWS = (
    ("table_S1_16_day", "2021-08-26", "2021-09-11"),
    ("fire_period_69_day", "2021-08-14", "2021-10-22"),
)


def timestamp(value):
    # Both study windows begin and end during Pacific daylight time.
    if "T" not in value:
        value += "T00:00:00-07:00"
    return datetime.fromisoformat(value)


def elapsed_days(start, end):
    return (end.timestamp() - start.timestamp()) / 86400


def source_load(row, nutrient):
    def load(name):
        value = row[name + "_Load"]
        return float(value) if value not in ("", "NA", "NaN") else math.nan

    if nutrient == "DIN":
        return load("NO3") + load("NH4")
    if nutrient == "TN":
        return load("NO3") + load("TKN")
    return load(nutrient)


def write(name, rows):
    with (OUT / name).open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


with (OUT / "collection_timestamps.csv").open() as stream:
    dates = {row["sample_id"]: row for row in csv.DictReader(stream)}

intervals = []
with SOURCE.open(encoding="utf-8-sig", newline="") as stream:
    for sample in csv.DictReader(stream):
        times = dates[sample["Sample_ID"]]
        start, end = timestamp(times["start"]), timestamp(times["end"])
        duration = elapsed_days(start, end)
        if duration <= 0:
            continue
        for nutrient in ANALYTES:
            load = source_load(sample, nutrient)
            intervals.append(dict(
                sample_id=sample["Sample_ID"], start=start.isoformat(), end=end.isoformat(),
                collection_days=duration, nutrient=nutrient, element="N" if nutrient in ANALYTES[:5] else "P",
                qa_code=sample["QA_Code"], source_load_g_ha=load, interval_load_mg_m2=load * 0.1,
                rate_mg_m2_day=load * 0.1 / duration,
            ))
write("all_collection_interval_rates.csv", intervals)

summaries, audit = [], []
for window, start_date, end_date in WINDOWS:
    start, end = timestamp(start_date), timestamp(end_date)
    duration = elapsed_days(start, end)
    rows = []
    for nutrient in ANALYTES:
        overlaps = []
        for record in intervals:
            if record["nutrient"] != nutrient:
                continue
            first = max(start, timestamp(record["start"]))
            last = min(end, timestamp(record["end"]))
            if last <= first:
                continue
            assert record["qa_code"] == "OK", "Collection failed quality control."
            assert math.isfinite(record["rate_mg_m2_day"]), "Missing collection load."
            days = elapsed_days(first, last)
            mass = record["rate_mg_m2_day"] * days
            overlaps.append(dict(window=window, **record, overlap_days=days, allocated_load_mg_m2=mass))
        audit.extend(overlaps)
        coverage = sum(row["overlap_days"] for row in overlaps)
        assert abs(coverage - duration) < 1e-9
        load = sum(row["allocated_load_mg_m2"] for row in overlaps)
        peak = max(overlaps, key=lambda row: row["rate_mg_m2_day"])
        rows.append(dict(
            window=window, start_inclusive=start_date, end_exclusive=end_date, collection_days=duration,
            nutrient=nutrient, element=peak["element"], mean_rate_mg_m2_day=load / duration,
            integrated_load_mg_m2=load, total_deposition_metric_tonnes=load * 490e6 / 1e9,
            added_concentration_13m_ug_L=load / 13, max_overlapping_interval_rate_mg_m2_day=peak["rate_mg_m2_day"],
            peak_interval_start=peak["start"], peak_interval_end=peak["end"], observed_coverage_days=coverage,
        ))
    loads = {row["nutrient"]: row["integrated_load_mg_m2"] for row in rows}
    assert abs(loads["DIN"] - loads["NO3"] - loads["NH4"]) < 1e-9
    assert abs(loads["TN"] - loads["NO3"] - loads["TKN"]) < 1e-9
    write(window + "_summary.csv", rows)
    summaries.extend(rows)

write("window_summaries.csv", summaries)
write("window_overlap_audit.csv", audit)
# The 69-day DIN load was independently checked against the nitrogen budget.
assert abs(loads["DIN"] - 320.4892701540417) < 1e-8
lines=['Midlake bulk-deposition rates (mg element m^-2 day^-1)',
       'N species expressed as N; SRP and TP expressed as P. DIN is included in total N.', '']
for window in ('table_S1_16_day','fire_period_69_day'):
    lines += [window,'Nutrient | Mean rate (mg m^-2 day^-1) | Total loading (tonnes) | Added concentration, 13 m (ug/L)',
              '--- | ---: | ---: | ---:']
    for r in summaries:
        if r['window']==window:
            lines.append(f"{r['nutrient']} | {r['mean_rate_mg_m2_day']:.6f} | {r['total_deposition_metric_tonnes']:.3f} | {r['added_concentration_13m_ug_L']:.4f}")
    lines.append('')
(OUT/'tables.txt').write_text('\n'.join(lines),encoding='utf-8')
(OUT/'methods.txt').write_text('''Source: unmodified midlake bulk-deposition CSV, Box file 2249346184707.
Interval source loads in g element/ha multiplied by 0.1 yield mg element/m2.
Divide by actual elapsed collection days for interval mean rates. Allocate
mass by exact interval overlap, assuming constant flux within each collection.
Compute window mean as total allocated mass divided by full window duration.
All overlapping intervals are QA OK and cover all 16/69 days; no gap filling.
The maximum interval mean is not an instantaneous or resolved daily peak.
DIN=NO3+NH4; operational TN=NO3+TKN. Do not sum DIN and TN.
16-day window: August 26-September 10 inclusive; 69-day window: August 14-
October 21 inclusive, 2021. These include background and are not source-apportioned.
Optional total tonnes assume uniform extrapolation across 490 km2; optional
added concentrations assume complete retention and uniform mixing through
13 m (volume=6.37 km3). Area/volume are not used for the measured mean rates.
The rate conversion matches the prior Table S1 companion ug/m2/day /1000.
The 69-day DIN total matches the independently verified N budget.
'''+f'Source SHA256: {hashlib.sha256(SOURCE.read_bytes()).hexdigest()}\n',encoding='utf-8')
print('\n'.join(lines))
