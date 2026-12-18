"""Integrate taxon counts and biovolume over the upper and lower sampled depths."""
import csv
from collections import defaultdict
from datetime import date
from decimal import Decimal
from pathlib import Path

from openpyxl import Workbook
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter

source = Path("data/lake_environmental_data/phytoplankton/caldor_fire_phytoplankton_LTP_2005_2025_selected_depths.csv")
ignition = date(2021, 8, 14)

groups = {"Cyanobacteria": "other_cyanobacteria", "Bacillariophyta": "diatoms",
          "Chlorophyta": "green_algae"}

# Combine source names harmonized to the same taxon within one counted sample.
samples = defaultdict(Decimal)
volume = defaultdict(Decimal)
bottles = defaultdict(set)
excluded = set()
with source.open(encoding="utf-8-sig", newline="") as stream:
    for row in csv.DictReader(stream):
        day = date.fromisoformat(row["date"])
        if row["station_id"] != "LTP" or not 2005 <= day.year <= 2025:
            continue
        depth = int(row["depth_num"])
        if depth not in (5, 20, 40, 60, 75, 90):
            continue
        bottles[day, depth].add((row["sample_id"], row["event_id"]))
        taxon = " ".join(row["taxon"].split())
        if "non-phytoplankton" in row["notes"].lower():
            excluded.add(taxon)
            continue
        phylum = "Dinophyta" if taxon == "Peridinium spp." else row["phylum"]
        group = ("leptolyngbya" if taxon.lower().startswith("leptolyngbya")
                 else groups.get(phylum, "other_phytoplankton" if phylum not in ("", "NA") else "Unassigned"))
        unit = row["counting_unit"] if row["counting_unit"] not in ("NA", "") else "Unreported"
        count = Decimal(row["abundance"])
        assert count.is_finite() and count >= 0 and row["sample_id"] not in ("", "NA")
        sample_key = (day, float(row["depth_num"]), row["sample_id"], row["event_id"])
        key = (taxon, group, unit, *sample_key)
        bv = Decimal(row["biovolume"])
        assert bv.is_finite() and bv >= 0
        samples[key] += count
        volume[key] += bv

# At an enumerated depth, average replicate samples including nondetections.
# Form inventories only when all three fixed depths were sampled on the date.
profiles = defaultdict(dict)
for key, count in samples.items():
    taxon, group, unit, day, depth, sample, event = key
    per_taxon = profiles[day, depth]
    old_count, old_volume = per_taxon.get((taxon, group, unit), (0, 0))
    per_taxon[taxon, group, unit] = (old_count + count, old_volume + volume[key])

series = defaultdict(list)
for day in sorted({day for day, depth in bottles}):
    for zone, depths in [("5-40 m", (5, 20, 40)), ("60-90 m", (60, 75, 90))]:
        if not all((day, d) in bottles for d in depths):
            continue
        top, mid, bottom = depths
        weights = [Decimal(mid-top)/2, Decimal(bottom-top)/2, Decimal(bottom-mid)/2]
        counts, volumes = defaultdict(Decimal), defaultdict(Decimal)
        for d, weight in zip(depths, weights):
            for key, (count, bv) in profiles[day, d].items():
                counts[key] += 1000 * weight * count / len(bottles[day, d])
                volumes[key] += weight * bv / len(bottles[day, d])
        total_count, total_volume = sum(counts.values()), sum(volumes.values())
        if total_count <= 0 or total_volume <= 0:
            raise ValueError(f"Undefined community share on {day} at {zone}")
        for key in counts:
            series[(*key, zone)].append((day, counts[key], 100 * counts[key]/total_count,
                                         100 * volumes[key]/total_volume))

book = Workbook()
table = book.active
table.title = "Zone maxima"
table.append(["Taxon", "Phytoplankton group", "Depth zone", "Count unit per m\u00b2", "Overall maximum",
              "Pre-fire maximum", "Pre-fire peak date", "Post-ignition maximum",
              "Post-ignition peak date", "Post-ignition max % abundance", "Abundance share peak date",
              "Post-ignition max % biovolume", "Biovolume share peak date"])
details = book.create_sheet("Peak visits")
details.append(["Taxon", "Depth zone", "Count unit", "Metric", "Peak value", "Date"])
highlighted = 0
for key in sorted(series, key=lambda k: (-max(v[1] for v in series[k]), k)):
    taxon, group, unit, zone = key
    records = series[key]
    post = [r for r in records if r[0] >= ignition]
    if not post or max(r[1] for r in post) <= 0:
        continue
    maximum = max(r[1] for r in records)
    early = any(r[1] == maximum and ignition <= r[0] < date(2022, 2, 14) for r in records)
    summary = [taxon, group, zone, unit, float(maximum)]
    for metric, subset, column in [
        ("Pre-fire abundance", [r for r in records if r[0] < ignition], 1),
        ("Post-ignition abundance", post, 1),
        ("Post-ignition % abundance", post, 2), ("Post-ignition % biovolume", post, 3)
    ]:
        if not subset:
            summary.extend([None, None])
            continue
        peak = max(r[column] for r in subset)
        tied_days = sorted(r[0] for r in subset if r[column] == peak)
        summary.extend([float(peak), tied_days[0]])
        for day in tied_days:
            details.append([taxon, zone, unit, metric, float(peak), day])
    table.append(summary)
    for col in (10, 12):
        table.cell(table.max_row, col).number_format = '0.0000'
    if early:
        highlighted += 1
        for cell in table[table.max_row]:
            cell.font = Font(bold=True, color="154B50")

notes = book.create_sheet("Definitions")
notes.append(["Item", "Definition"])
for label, definition in [
    ("Source", str(source)),
    ("Scope", "LTP, 2005-2025. Keep taxon/unit/zone combinations detected on at least one complete post-ignition visit."),
    ("Depth integration", "Average replicate bottles by depth, counting an unlisted taxon as zero within an enumerated bottle. Require 5, 20, 40 m or 60, 75, 90 m on the same date. Integrate by linear trapezoids across those depths. A missing depth makes the zone unavailable."),
    ("Units", "Multiply counts per litre by 1000 before depth integration to obtain counting units per square metre. Integrate biovolume in mm3 per cubic metre to obtain mm3 per square metre."),
    ("Percentages", "Divide each taxon/unit inventory by the whole included community inventory from the same date and zone. Abundance shares sum reported counting units across types. Biovolume shares use a common volume basis. Maximize each percentage independently after ignition."),
    ("Timing", "Post-ignition starts 14 August 2021. Bold indicates an overall abundance maximum in that zone from 14 August 2021 through 13 February 2022 inclusive."),
    ("Ordering and ties", "Rows are ordered by overall maximum integrated abundance. Summary dates give the earliest tied peak. Peak visits lists all ties."),
    ("Missing pre-fire peak", "Blank when no pre-fire record for the taxon and counting unit contributed to a complete profile in this zone."),
    ("Phytoplankton groups", "Leptolyngbya is grouped separately from other cyanobacteria. Other groups follow phylum. Excluded non-phytoplankton records: " + ", ".join(sorted(excluded))),
]:
    notes.append([label, definition])

for sheet, widths in [(table, [42, 25, 15, 20, 19, 20, 21, 24, 24, 32, 28, 32, 28]),
                      (details, [42, 15, 19, 30, 20, 16]), (notes, [22, 110])]:
    sheet.freeze_panes = "C2" if sheet == table else "A2"
    for cell in sheet[1]:
        cell.font = Font(bold=True, color="FFFFFF")
        cell.fill = PatternFill("solid", fgColor="23565C")
    for index, width in enumerate(widths, 1):
        sheet.column_dimensions[get_column_letter(index)].width = width
    if sheet != notes:
        sheet.auto_filter.ref = sheet.dimensions
for row in list(notes.rows)[1:]:
    row[1].alignment = Alignment(wrap_text=True, vertical="center")
    notes.row_dimensions[row[0].row].height = 38
output = Path("tables/phytoplankton_taxa_by_depth_zone.xlsx")
output.parent.mkdir(exist_ok=True)
book.save(output)
from word_table import save_word_table
save_word_table(table, output.with_suffix(".docx"))
print(f"{table.max_row - 1} taxon/unit rows, {highlighted} bold rows")
