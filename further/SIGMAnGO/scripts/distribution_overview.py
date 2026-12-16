"""Summarise per-grid medians and pixel-weighted spatial quality on separate axes."""

import numpy as np

from .distribution_maps import INK, MUTED, PAPER
from .spatial_metrics import percent


def overview(doc):
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FuncFormatter

    rows = list(doc["survey"].values())
    totals = doc["totals"]
    fig = plt.figure(figsize=(13, 9), facecolor=PAPER)
    teal, purple = "#00786f", "#603b98"
    fig.text(.052, .947, "Inherited 7000 Å maps", fontsize=23, weight="bold", color=INK)
    fig.text(.052, .901, f"{len(rows)} grids    /    {totals['pixels']:,} footprint pixels    /    "
             f"{totals['bins']:,} spatial bins    /    NGC4567_8 counts once", color=MUTED, size=12)

    def panel(bounds, title):
        ax = fig.add_axes(bounds, facecolor=PAPER)
        ax.set_title(title, loc="left", weight="bold", color=INK, size=13, pad=12)
        ax.tick_params(labelsize=10, colors=INK, length=0, pad=7)
        ax.grid(axis="x", which="major", color="#d6dfe1", lw=.7)
        ax.set_axisbelow(True)
        for spine in ax.spines.values():
            spine.set_visible(False)
        return ax

    lines = {"HA6562": "Hα", "HB4861": "Hβ", "OIII5006": "[O III] 5007",
             "NII6583": "[N II] 6584", "SII6716": "[S II] 6717", "SII6730": "[S II] 6731"}
    for j, field in enumerate(("flux", "error")):
        ax = panel([.148 + .463*j, .57, .32, .248],
                   ("Line flux", "Reported uncertainty")[j] + "    ·    median per grid")
        ax.set_xscale("log")
        ax.xaxis.set_major_formatter(FuncFormatter(lambda x, _: f"{x:g}"))
        ax.set_yticks(range(len(lines)), lines.values())
        ax.set_ylim(len(lines)-.47, -.6)
        for i, name in enumerate(lines):
            for step, y, color in (("raw_stored", i-.14, purple), ("corrected", i+.14, teal)):
                values = [v["fluxes"][name][step][field]["quantiles"][3] for v in rows]
                if not all(x > 0 for x in values):
                    raise ValueError(f"Check log scale for {field} {name}")
                ax.scatter(values, [y]*len(values), color=color, s=10, alpha=.4, linewidths=0)
                ax.scatter(np.median(values), y, color=color, s=55, edgecolors=PAPER, linewidths=.8, marker="D")
    fig.text(.052, .495, "Raw", color=purple, weight="bold", size=11)
    fig.text(.092, .495, "Corrected", color=teal, weight="bold", size=11)
    fig.text(.18, .495, "Each dot represents one grid. Diamonds give the median across grids. Both axes use "
             "10⁻²⁰ erg s⁻¹ cm⁻² on a log scale.", color=MUTED, size=10)

    ax = panel([.19, .149, .31, .236], "Spatial fits    ·    fraction of selected pixels")
    keys = ("pyqz_valid", "NB_all", "JY22_fit_ok")
    ax.set_yticks(range(3), ["pyqz valid", "NB reliable for all 3", "JY22 χ² ≤ 25"])
    ax.set_xlim(0, 103)
    ax.set_xticks([0, 25, 50, 75, 100], ["0", "25", "50", "75", "100%"])
    ax.set_ylim(2.5, -.58)
    for i, key in enumerate(keys):
        for region, y, color in (("HII", i-.155, purple), ("SF", i+.155, teal)):
            n = totals[region][key]["pixels"]
            pct = percent(n, totals[region]["pixels"])
            ax.barh(y, pct, height=.265, color=color)
            inside = pct > 50
            ax.text(pct - 2 if inside else pct + 2, y, f"{region}   {n:,}   ({pct:.1f}%)",
                    color="white" if inside else color, fontsize=9, weight="bold", va="center",
                    ha="right" if inside else "left")
    fig.text(.052, .071, f"HII    {totals['HII']['pixels']:,} pixels", color=purple, weight="bold", fontsize=10)
    fig.text(.218, .071, f"SF    {totals['SF']['pixels']:,} pixels", color=teal, weight="bold", fontsize=10)
    fig.text(.052, .037, "The selections overlap. Spatial pixels can repeat a single bin.", color=MUTED, size=10)

    fig.text(.565, .405, "Coverage within the footprint", color=INK, weight="bold", size=13)
    for i, (label, n, grids) in enumerate((
        ("Missing corrected Hα error", totals["missing"]["footprint"]["pixels"], totals["missing"]["cubes"]),
        ("Negative EW sample count", totals["negative"]["footprint"]["pixels"], totals["negative"]["cubes"]),
        *[(label, totals["pixels"] - sum(v["fluxes"][key]["corrected"]["flux"]["finite"] for v in rows),
           sum(not v["fluxes"][key]["corrected"]["flux"]["finite"] for v in rows))
          for key, label in (("NII5754", "Missing [N II] 5755"), ("OI6300", "Missing [O I] 6300"),
                             ("SIII6312", "Missing [S III] 6312"))])):
        y = .35 - .047 * i
        fig.text(.565, y, label, color=INK, fontsize=10)
        fig.text(.827, y, f"{n:,}", ha="right", color=INK, fontsize=10, weight="bold")
        fig.text(.889, y, f"{percent(n, totals['pixels']):.2f}%", ha="right", color=INK, fontsize=10)
        fig.text(.96, y, f"{grids} grids", ha="right", color=INK, fontsize=10)
    fig.text(.565, .091, "Line counts refer to corrected flux. The grid count gives the", size=10, color=MUTED)
    fig.text(.565, .063, "number of maps affected or wholly empty for that line.", size=10, color=MUTED)
    fig.text(.565, .035, "Blank raw flux units use the archive convention.", size=10, color=MUTED)
    return fig
