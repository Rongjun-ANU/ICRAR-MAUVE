"""Readable tables derived from the saved pixel statistics (no science files opened)."""

from collections import Counter
import csv
from io import StringIO

from .spatial_metrics import PERCENTILES, percent


def csv_text(rows):
    stream = StringIO()
    data = list(rows)
    writer = csv.DictWriter(stream, fieldnames=list(dict.fromkeys(k for row in data for k in row)),
                            lineterminator="\n")
    writer.writeheader()
    writer.writerows(data)
    return stream.getvalue()


def comparisons(doc):
    for run, item in sorted(doc["paired"].items()):
        for lane in ("fields", "recipe"):
            for name, field in sorted(item[lane].items()):
                c = field["comparison"]
                row = dict(run=run, comparison=lane, reference=field.get("reference_origin", "historical recipe"),
                           field=name, family=field["family"], unit=field["unit"], dtype=c["dtype"],
                           status=c["status"], joint_finite=c["finite"] - field["finite_lost"],
                           different=c["different"], finite_changed=field["finite_changed"],
                           finite_changed_percent=field["finite_changed_percent"],
                           gained=field["finite_gained"], lost=field["finite_lost"],
                           coverage_changes=c["coverage_changes"], signed_zero=field["signed_zero"],
                           max_abs=c["max_abs"], p95_abs=c["p95_abs"])
                for label in ("reference", "candidate", "delta", "fractional_abs"):
                    values = field[label]["quantiles"]
                    if values:
                        for q, value in zip(PERCENTILES, values, strict=True):
                            row[f"{label}_p{q}"] = value
                for zone, area in sorted(field["zones"].items()):
                    row[zone + "_size"] = area["pixels"]
                    row.update({zone + "_changed_" + k: v for k, v in area["different"].items()})
                yield row


def families(doc):
    page = 0
    for tag, item in sorted(doc["paired"].items()):
        for group, record in sorted(item["families"].items()):
            page += 1
            for key, zone in sorted(record["zones"].items()):
                yield dict(page=page, run=tag, family=group, fields=len(record["members"]),
                           plotted=record["representative"], union_region=key, region_size=zone["pixels"],
                           **zone["different"])


def survey(doc):
    for cube, item in sorted(doc["survey"].items()):
        gap = doc["gaps"][cube]
        row = dict(cube=cube, ny=item["shape"][0], nx=item["shape"][1],
                   pixels=item["footprint"]["pixels"], bins=item["footprint"]["bins"])
        for category, states in (("selection", item["selections"]), *sorted(item["classes"].items()),
                                 ("balmer", gap["causes"])):
            for code, counts in sorted(states.items()):
                row.update({f"{category}_{code}_{k}": v for k, v in counts.items()})
        for diagnostic, values in (("negative", item["negative_counts"]), ("missing", gap["error_gaps"])):
            for key, area in sorted(values.items()):
                row[f"{diagnostic}_{key}_size"] = area["pixels"]
                row.update({f"{diagnostic}_{key}_{k}": v for k, v in area["different"].items()})
        yield row


def gas_results(doc):
    for cube, row in sorted(doc["survey"].items()):
        yield cube, "inherited", "7000", row["models"], row["fluxes"]
    for tag, row in sorted(doc["paired"].items()):
        if tag.endswith(".gas"):
            yield "IC3392", "native", tag.split(".")[0], row["models"], row["lines"]


def models(doc):
    for cube, origin, band, states, _ in gas_results(doc):
        for region, counts in sorted(states.items()):
            for gate, result in sorted(counts.items()):
                yield dict(cube=cube, origin=origin, band=band, region=region, gate=gate, **result)


def fluxes(doc):
    for cube, origin, band, _, lines in gas_results(doc):
        for line, stages in sorted(lines.items()):
            for kind, entry in sorted(stages.items()):
                for field in ("flux", "error"):
                    values = dict(entry[field])
                    q = values.pop("quantiles")
                    row = dict(cube=cube, origin=origin, band=band, line=line, stage=kind, quantity=field,
                               unit=entry["unit"], assumed_unit=kind == "raw_stored",
                               finite_pair=entry["finite_pair"], missing_error_given_flux=entry["missing_error_given_flux"],
                               **values)
                    if q:
                        row.update({f"p{p}": v for p, v in zip(PERCENTILES, q, strict=True)})
                    yield row


TABLES = {"comparisons.csv": comparisons, "families.csv": families, "survey.csv": survey,
          "models.csv": models, "fluxes.csv": fluxes}


def totals(doc):
    rows, gaps = doc["survey"], doc["gaps"]
    results = dict(cubes=len(rows), pixels=sum(v["footprint"]["pixels"] for v in rows.values()),
                   bins=sum(v["footprint"]["bins"] for v in rows.values()), runs=len(doc["paired"]),
                   families=sum(len(i["families"]) for i in doc["paired"].values()))
    for kind in ("fields", "recipe"):
        counts = Counter(f["comparison"]["status"] for row in doc["paired"].values() for f in row[kind].values())
        results[kind] = dict(counts)
    for name, data, key in (("negative", rows, "negative_counts"), ("missing", gaps, "error_gaps")):
        areas = [v[key] for v in data.values()]
        results[name] = dict(cubes=sum(a["grid"]["different"]["pixels"] > 0 for a in areas))
        for k in areas[0]:
            pixels = sum(a[k]["different"]["pixels"] for a in areas)
            size = sum(a[k]["pixels"] for a in areas)
            results[name][k] = dict(size=size, pixels=pixels, percent=percent(pixels, size),
                                    bins=sum(a[k]["different"]["bins"] for a in areas))
    for r in ("HII", "SF"):
        result = {"pixels": sum(row["selections"][r]["pixels"] for row in rows.values())}
        for k in next(iter(rows.values()))["models"][r]:
            sample = [row["models"][r][k] for row in rows.values()]
            result[k] = {m: sum(x[m] for x in sample) for m in ("pixels", "bins", "recorded_pixels")}
        results[r] = result
    return results


def fraction(n, d):
    return f"{n:,} / {d:,} ({percent(n, d):.3f}%)" if d else f"{n:,} / 0 (no coverage)"


def summary(doc):
    t = doc["totals"]
    lines = ["# Spatial validation", "", "## IC3392", "",
             f"The {t['runs']} native product comparisons include inherited arrays and reconstructed P4 masks. "
             "Each row in comparisons.csv identifies its reference. A recipe row compares the current calculation "
             "with the historical expression.", "",
             "| Comparison | Different | Exact | Empty |", "| --- | ---: | ---: | ---: |"]
    for lane in ("fields", "recipe"):
        lines.append(f"| {lane} | " + " | ".join(str(t[lane].get(x, 0))
                     for x in ("different", "exact", "no_coverage")) + " |")
    lines.extend(["", f"See residuals.pdf pages 1–{t['families']} and the page index in families.csv. "
                  "The left panel shows the field with the most differences. Other panels mark the union. "
                  "Low S/N uses binned Hβ for gas, binned Hα for EW and SNR_POSTFIT for stellar. "
                  "comparisons.csv retains both Balmer cuts for gas. An empty denominator has no percentage.",
                  "", "## Inherited 7000 Å maps", "",
                  f"{t['cubes']} grids contain {t['pixels']:,} footprint pixels in {t['bins']:,} spatial bins. "
                  "Each grid includes its original masks. NGC4567_8 counts once.", "",
                  "| Finding | Cubes | Footprint pixels | Bins | Low Hα S/N pixels | Perimeter pixels |",
                  "| --- | ---: | ---: | ---: | ---: | ---: |"])
    for kind, label in (("negative", "Negative continuum count"), ("missing", "Missing reddening error")):
        item = t[kind]
        def count(k):
            return fraction(item[k]["pixels"], item[k]["size"])
        lines.append(f"| {label} | {item['cubes']} | {count('footprint')} | {item['footprint']['bins']:,} "
                     f"| {count('low_sn')} | {count('perimeter')} |")
    lines.extend(["", "Recheck the spectral planes before using any inherited continuum sample count. "
                  "The maps in continuum-counts.png and balmer-gaps.png use the original pixel coordinates.",
                  "See overview.png for the distribution of grid medians and spatial model checks.",
                  "", "| BPT code | [N II] pixels | [S II] pixels |", "| --- | ---: | ---: |"])
    for code in ("-1", "0", "1", "2", "3"):
        values = [sum(row["classes"][plane][code]["pixels"] for row in doc["survey"].values())
                  for plane in ("NII_BPT", "SII_BPT")]
        lines.append(f"| {code} | " + " | ".join(fraction(n, t["pixels"]) for n in values) + " |")
    lines.extend(["", "Unknown or undetected pixels have code −1. Code 0 is unclassified.",
                  "", "| Line | Empty grids | Finite corrected flux | Finite flux and error |",
                  "| --- | ---: | ---: | ---: |"])
    for key in sorted(next(iter(doc["survey"].values()))["fluxes"]):
        items = [row["fluxes"][key]["corrected"] for row in doc["survey"].values()]
        flux = sum(r["flux"]["finite"] for r in items)
        pairs = sum(r["finite_pair"] for r in items)
        empty = sum(not r["flux"]["finite"] for r in items)
        lines.append(f"| {key} | {empty} | {fraction(flux, t['pixels'])} | {fraction(pairs, t['pixels'])} |")
    lines.extend(["", "## Model checks by region", "",
                  "| Region | Spatial check | Of selected pixels | Of recorded pixels | Bins in state |",
                  "| --- | --- | ---: | ---: | ---: |"])
    for r in ("HII", "SF"):
        for k in sorted(t[r].keys() - {"pixels"}):
            g = t[r][k]
            lines.append(f"| {r} | {k} | {fraction(g['pixels'], t[r]['pixels'])} | "
                         f"{fraction(g['pixels'], g['recorded_pixels'])} | {g['bins']:,} |")
    lines.extend(["", "HII and SF can overlap. Treat pyqz validity, parameter-specific NebulaBayes reliability "
                  "and JY22 fit quality separately. See models.csv for individual grids including native IC3392. "
                  "Flux and error percentiles in fluxes.csv count finite pixels, including zeros. "
                  "A spatial bin can supply multiple pixels. Repeated-bin covariance remains unknown.",
                  "", "These spatial results do not replace the P6 integrated checks. Inspect pyqz recoveries, "
                  "off-grid centres, open pressure bounds and failed JY22 χ² checks before scientific use.", ""])
    return "\n".join(lines)
