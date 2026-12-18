"""Build the top-20 depth-zone supplement from the saved taxon and recovery results."""
import csv
from collections import defaultdict
from datetime import date
from pathlib import Path
from zipfile import ZipFile

from lxml import etree
from openpyxl import load_workbook
from openpyxl.styles import Font


TABLES = Path("tables")
SOURCE = TABLES / "phytoplankton_taxa_by_depth_zone"
OUTPUT = TABLES / "phytoplankton_top20_by_depth_zone"
BRAY_SOURCE = Path("figures/supplemental/figure_5/figure_s7_community_departure.csv")
IGNITION = date(2021, 8, 14)
RANK_NOTE = (
    "The 20 taxa are ranked by their highest recorded depth-integrated abundance "
    "in either zone, using the reported counting units. Each selected taxon's "
    "eligible depth-zone rows are retained."
)
BRAY_NOTE = (
    "Community-wide Bray-Curtis dissimilarity (unitless), 2019-2025. The seasonal recovery analysis "
    "compares Hellinger-transformed abundances of all included taxa with fixed "
    "season-specific pre-fire centroids, excluding 2011, 2012, 2020 and 2021 "
    "from the reference. Each displayed visit has at least three sampled depths "
    "in its zone. Pre-ignition visits precede 14 August 2021. Dates give the "
    "earliest tied maximum."
)


def bray_summary():
    by_zone = defaultdict(list)
    with BRAY_SOURCE.open(newline="", encoding="utf-8") as file:
        for row in csv.DictReader(file):
            by_zone[row["zone"]].append((float(row["value"]), date.fromisoformat(row["date"])))

    def peak(records):
        return sorted(records, key=lambda record: (-record[0], record[1]))[0]

    return [
        (zone, *peak(records), *peak([r for r in records if r[1] < IGNITION]),
         *peak([r for r in records if r[1] >= IGNITION]))
        for zone, records in sorted(by_zone.items(), key=lambda pair: int(pair[0].split("-")[0]))
    ]


def update_workbook(workbook, selected_taxa, community):
    for name in ("Zone maxima", "Peak visits"):
        sheet = workbook[name]
        for row in range(sheet.max_row, 1, -1):
            if sheet.cell(row, 1).value not in selected_taxa:
                sheet.delete_rows(row)
        sheet.auto_filter.ref = sheet.dimensions
    definitions = workbook["Definitions"]
    definitions.append(("Top 20", RANK_NOTE))
    definitions.append(("Bray-Curtis", BRAY_NOTE))
    definitions.append(("Bray-Curtis source", str(BRAY_SOURCE)))
    sheet = workbook.create_sheet("Bray-Curtis")
    sheet.append(("Depth zone", "Overall maximum", "Date", "Pre-ignition maximum", "Date",
                  "Post-ignition maximum", "Date"))
    for row in community:
        sheet.append(row)
        for index in (2, 4, 6):
            sheet.cell(sheet.max_row, index).number_format = "0.000"
        for index in (3, 5, 7):
            sheet.cell(sheet.max_row, index).number_format = "yyyy-mm-dd"
    for cell in sheet[1]:
        cell.font = Font(bold=True)
        sheet.column_dimensions[cell.column_letter].width = max(13, len(cell.value) + 3)
    sheet.freeze_panes = "B2"
    workbook.save(OUTPUT.with_suffix(".xlsx"))


W = "{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"


def add(parent, name, **attributes):
    return etree.SubElement(parent, W + name, {W + key: val for key, val in attributes.items()})


def paragraph(parent, text, bold=False):
    p = add(parent, "p")
    run = add(p, "r")
    if bold:
        add(add(run, "rPr"), "b")
    add(run, "t").text = text
    return p


def update_document(selected_taxa, community):
    with ZipFile(SOURCE.with_suffix(".docx")) as template:
        root = etree.fromstring(template.read("word/document.xml"))
        body = root.find(W + "body")
        title = body.find(W + "p")
        title.find(".//" + W + "t").text = (
            "Top 20 phytoplankton taxa by peak abundance and community dissimilarity at Lake Tahoe"
        )
        body.insert(body.index(title) + 1, paragraph(body, RANK_NOTE))
        taxa_table = body.find(W + "tbl")
        for row in taxa_table.findall(W + "tr")[1:]:
            name = "".join(row.find(W + "tc").itertext()).strip()
            if name not in selected_taxa:
                taxa_table.remove(row)
        end = body.find(W + "sectPr")
        body.insert(body.index(end), paragraph(body, "Community Bray-Curtis dissimilarity", bold=True))
        table = add(body, "tbl")
        body.insert(body.index(end), table)
        properties = add(table, "tblPr")
        add(properties, "tblW", w="0", type="auto")
        borders = add(properties, "tblBorders")
        for side in ("top", "left", "bottom", "right", "insideH", "insideV"):
            add(borders, side, val="single", sz="4", color="BFBFBF")
        grid = add(table, "tblGrid")
        widths = (1600, 2400, 2400, 2400)
        for width in widths:
            add(grid, "gridCol", w=str(width))
        headers = ("Depth zone", "Overall maximum (date)", "Pre-ignition maximum (date)",
                   "Post-ignition maximum (date)")
        rows = [
            (zone, f"{overall:.3f} ({overall_date})", f"{pre:.3f} ({pre_date})",
             f"{post:.3f} ({post_date})")
            for zone, overall, overall_date, pre, pre_date, post, post_date in community
        ]
        for index, values in enumerate([headers, *rows]):
            row = add(table, "tr")
            for value, width in zip(values, widths):
                cell = add(row, "tc")
                add(add(cell, "tcPr"), "tcW", w=str(width), type="dxa")
                paragraph(cell, value, bold=index == 0)
        body.insert(body.index(end), paragraph(body, BRAY_NOTE))
        with ZipFile(OUTPUT.with_suffix(".docx"), "w") as result:
            for item in template.infolist():
                content = etree.tostring(root, encoding="UTF-8", xml_declaration=True) if (
                    item.filename == "word/document.xml"
                ) else template.read(item)
                result.writestr(item, content)


def main():
    import os, subprocess, sys
    subprocess.run([os.environ.get("RSCRIPT", "Rscript"), "--vanilla", "scripts/tables/phytoplankton_taxa/01_estimate_community_departure.R"], check=True)
    subprocess.run([sys.executable, "scripts/tables/phytoplankton_taxa/02_integrate_taxa_by_depth.py"], check=True)
    workbook = load_workbook(SOURCE.with_suffix(".xlsx"))
    taxa_rows = list(workbook["Zone maxima"].values)[1:]
    ranked = sorted(taxa_rows, key=lambda row: (-row[4], row[0]))
    selected = set(list(dict.fromkeys(row[0] for row in ranked))[:20])
    community = bray_summary()

    assert len(selected) == 20
    assert len(community) == 2
    update_workbook(workbook, selected, community)
    update_document(selected, community)


if __name__ == "__main__":
    main()
