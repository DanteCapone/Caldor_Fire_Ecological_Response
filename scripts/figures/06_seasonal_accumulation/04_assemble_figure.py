"""Assemble manuscript Figure 6 from the rendered calendar and schematics."""

import os
from pathlib import Path
import subprocess

from PIL import Image


def main():
    subprocess.run([os.environ.get("RSCRIPT", "Rscript"), "--vanilla",
                    "scripts/figures/06_seasonal_accumulation/run.R"], check=True)
    figures = Path("figures_v2")
    with Image.open(figures / "figure_6_calendar.png") as source:
        calendar = source.convert("RGB")
    with Image.open(figures / "Caldor_Fig6bc_final.png") as source:
        if source.size != (4110, 2826):
            raise ValueError("Check the b-c artwork margins after the source layout changes.")
        schematics = source.convert("RGBA").crop((0, 65, source.width, source.height - 22))

    schematic_left = (calendar.width - schematics.width) // 2
    top_margin, panel_gap, bottom_margin = 35, 65, 65
    schematic_top = top_margin + calendar.height + panel_gap
    composite = Image.new("RGB", (calendar.width, schematic_top + schematics.height + bottom_margin), "white")
    composite.paste(calendar, (0, top_margin))
    composite.paste(schematics, (schematic_left, schematic_top), schematics.getchannel("A"))
    composite.save(figures / "figure_6_final.png", dpi=(600, 600), optimize=True)


if __name__ == "__main__":
    main()
