"""P7.3 per-family unions and signed residual maps on the original pixel grids."""

import numpy as np

from .spatial_metrics import zone_counts


def family(module, key):
    if module == "stellar":
        if "FLUX_R" in key:
            return "R photometry"
        return "Stellar mass"
    if module == "ewha":
        return "Optional R equivalent width" if "R_" in key or "RBAND" in key or "PSEUDO" in key else "Continuum EW"
    for token, name in (("PYQZ", "pyqz"), ("JY22", "JY22"), ("NEBULABAYES", "NebulaBayes"),
                        ("NB_", "NebulaBayes"), ("FLUX_ERR_CORR", "Corrected line errors"),
                        ("FLUX_CORR", "Corrected line fluxes"), ("E_BV", "Balmer reddening"),
                        ("LUMINOSITY", "Hα luminosity"), ("SFR", "Star formation rate"),
                        ("NE_SII", "[S II] density"), ("TE_NII", "[N II] temperature"),
                        ("OII7325", "Red [O II] chain"), ("K25", "K25"),
                        ("C20", "Curti et al. (2020)"), ("O_H_", "Other strong lines")):
        if token in key:
            return name
    return "Selections and codes"


class Families:
    """A pixel belongs to the union once. Never combine amplitudes from different fields."""

    def __init__(self, bins, areas):
        self.bins = bins
        self.areas = areas
        self.groups = {}

    def add(self, group, key, unit, changed, signed):
        n = int(changed.sum())
        if not n:
            return
        item = self.groups.setdefault(group, dict(union=np.zeros_like(changed), members=[], n=0))
        item["members"].append(key)
        item["union"] |= changed
        if n > item["n"] or (n == item["n"] and key < item["representative"]):
            item.update(representative=key, unit=unit, n=n, signed=signed.copy(), changed=changed.copy())

    def records(self):
        return {k: dict(members=sorted(v["members"]), representative=v["representative"], unit=v["unit"],
                        representative_pixels=v["n"], zones=zone_counts(v["union"], self.bins, self.areas))
                for k, v in sorted(self.groups.items())}

    def images(self, tag, destination):
        for key in ("footprint", "low_sn", "hb_low", "perimeter", "bin_edge", "HII_edge", "SF_edge"):
            if key in self.areas:
                destination[tag + "/" + key] = self.areas[key]
        for group, item in sorted(self.groups.items()):
            for k in ("union", "signed", "changed"):
                destination[tag + "/" + group + "/" + k] = item[k]


INK = "#142e41"
MUTED = "#456073"
PAPER = "#f9faf9"
PALETTE = ("#edf1f3", "#c7d1d8", "#55398d", "#e0692c", "#00786f", "#b0144e")


def _title(fig, label, title, note):
    fig.text(.05, .955, label, color="#00786f", weight="bold", size=10)
    fig.text(.05, .895, title, color=INK, weight="bold", size=20)
    fig.text(.05, .852, note, color=MUTED, size=10)


def _image(ax, values, **kwargs):
    ax.imshow(values, origin="lower", interpolation="nearest", **kwargs)
    ax.tick_params(length=2, labelsize=7, colors=MUTED)
    for s in ax.spines.values():
        s.set_visible(False)


def _overlay(ax, footprint, changed, low, boundary):
    from matplotlib.colors import ListedColormap
    data = np.select((changed & low & boundary, changed & boundary, changed & low, changed, footprint),
                     (5, 4, 3, 2, 1), default=0)
    _image(ax, data, cmap=ListedColormap(PALETTE), vmin=0, vmax=5)


def family_page(tag, group, info, maps):
    import matplotlib.pyplot as plt
    from matplotlib.colors import SymLogNorm
    from matplotlib.patches import Patch

    name = tag + "/" + group
    signed = maps[name + "/signed"]
    changed = maps[name + "/union"]
    low_key = "hb_low" if tag.endswith(".gas") else "low_sn"
    footprint, low = (maps[tag + "/" + k] for k in ("footprint", low_key))
    perimeter = maps[tag + "/perimeter"]
    for key in ("HII_edge", "SF_edge"):
        if tag + "/" + key in maps:
            perimeter = perimeter | maps[tag + "/" + key]
    values = np.abs(signed[np.isfinite(signed) & (signed != 0)])
    peak = float(values.max()) if values.size else 1.
    threshold = max(peak * 1.e-8, float(values.min())) if values.size else 1.
    norm = SymLogNorm(linthresh=threshold, vmin=-peak, vmax=peak)
    fig = plt.figure(figsize=(13, 7.5), facecolor=PAPER)
    direction = "current minus historical" if group.startswith("Recipe change") else "replay minus reference"
    fit, module = tag.split(".")
    run = fit.split("_")[0] + " Å" + ("   SFH16" if fit.endswith("_SFH16") else "")
    _title(fig, f"SIGMAnGO     /     IC3392     /     {run}   ·   {module}",
           group, f"Left panel     {info['representative']}     ·     {direction}     ·     "
           f"{info['unit']}     ·     {info['representative_pixels']:,} differing pixels")
    for i, title in enumerate(("Signed difference", "Footprint and region edges", "Spatial bin edges")):
        x = .05 + i * .317
        ax = fig.add_axes((x, .318, .275, .46))
        ax.set_title(title, color=INK, size=11, weight="bold", pad=9)
        if i == 0:
            _image(ax, signed, cmap="RdBu_r", norm=norm)
            ax.set_facecolor(PALETTE[0])
            bar = fig.colorbar(ax.images[0], cax=fig.add_axes((x+.005, .253, .265, .012)),
                               orientation="horizontal", ticks=[-peak, 0, peak], format="%.2g")
            bar.ax.tick_params(labelsize=8, colors=INK, length=2)
            bar.outline.set_visible(False)
        else:
            _overlay(ax, footprint, changed, low, perimeter if i == 1 else maps[tag + "/bin_edge"])
        # Mark sparse locations without resampling or expanding the underlying pixels.
        sparse = maps[name + "/changed"] if i == 0 else changed
        if sparse.sum() <= 32:
            y, x = np.where(sparse)
            ax.scatter(x, y, facecolor="none", edgecolor=INK, s=44, linewidths=.45)
    handles = [Patch(color=c, label=s) for c, s in zip(PALETTE[1:],
               ("Footprint", "Changed", "Changed, low S/N", "Changed, edge", "Changed, both"), strict=True)]
    fig.legend(handles=handles, loc="center", bbox_to_anchor=(.663, .238), ncol=5, fontsize=8,
               handlelength=1, columnspacing=1.1, frameon=False)
    areas = info["zones"]
    n, bins = len(info["members"]), areas["grid"]["different"]["bins"]
    label = f"Union of {n} discrepant fields" if n > 1 else "One discrepant field"
    fig.text(.05, .157, f"{label}     ·     {areas['grid']['different']['pixels']:,} pixels "
             f"across {bins:,} valid {'bins' if bins != 1 else 'bin'}",
             color=INK, size=12, weight="bold")
    def fraction(key):
        part = areas[key]
        rate = part["different"]["percent"]
        pct = "—" if rate is None else f"{rate:.2f}%"
        return f"{part['different']['pixels']:,} / {part['pixels']:,} ({pct})"
    fig.text(.05, .103, "Low S/N   " + fraction(low_key) + "       Perimeter   " + fraction("perimeter")
             + "       Bin edges   " + fraction("bin_edge"), size=10, color=INK)
    signal = "stellar SNR_POSTFIT ≤ 25" if tag.endswith(".stellar") else "raw binned Hα S/N < 3"
    if low_key == "hb_low":
        signal = "raw binned Hβ S/N < 3"
    fig.text(.05, .044, f"Pixel coordinates, origin at lower left. Signed scale linear inside ±{threshold:.2g}, "
             f"logarithmic beyond. Low S/N uses {signal}.", size=9, color=MUTED)
    return fig


def count_page(survey, bad_maps):
    import matplotlib.pyplot as plt
    from matplotlib.colors import ListedColormap

    names = sorted(bad_maps)
    nrows = (len(names) + 4) // 5
    fig = plt.figure(figsize=(13, 2.5 * nrows + 2.5), facecolor=PAPER)
    fig.text(.05, .964, "SIGMAnGO     /     INHERITED 7000 Å     /     CONT_HA_NPIX", color="#00786f",
             size=11, weight="bold")
    fig.text(.05, .924, "Negative continuum sample counts", color=INK, size=21, weight="bold")
    fig.text(.05, .891, "Orange marks negative counts on the inherited grid. Grey marks the valid footprint. "
             "Each label reports pixels and distinct bins.", color=MUTED, size=10)
    for i, name in enumerate(names):
        a = bad_maps[name]
        ax = fig.add_axes((.043 + (i % 5) * .19, .052 + (nrows-1-i//5)*.82/nrows, .155, .682/nrows))
        _image(ax, a, cmap=ListedColormap((PAPER, PALETTE[1], "#d14412")), vmin=0, vmax=2)
        diff = survey[name]["negative_counts"]["grid"]["different"]
        ax.set_title(f"{name}    {diff['pixels']:,} / {diff['bins']}", fontsize=9, weight="bold", color=INK)
        ax.set_axis_off()
    fig.text(.05, .025, "Each panel spans its own image. No deprojection, interpolation or repair. "
             "A nonnegative count alone cannot exclude overflow.", size=9, color=MUTED)
    return fig


def render(folder, data, maps, bad_maps):
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages

    with PdfPages(folder / "residuals.pdf", metadata={"Title": "SIGMAnGO spatial validation",
                                                    "CreationDate": None, "ModDate": None}) as pdf:
        for tag, item in sorted(data["paired"].items()):
            for group, record in sorted(item["families"].items()):
                fig = family_page(tag, group, record, maps)
                pdf.savefig(fig, dpi=160)
                plt.close(fig)
        fig = count_page(data["survey"], bad_maps)
        fig.savefig(folder / "continuum-counts.png", dpi=160)
        pdf.savefig(fig, dpi=175)
        plt.close(fig)
