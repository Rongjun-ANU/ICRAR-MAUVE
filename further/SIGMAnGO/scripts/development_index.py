"""Print the physical HDU index for each development product without reading survey data."""

import csv
from io import StringIO

from sigmango.io.development import development_layout
from sigmango.io.schema import load_schema


def render(schema):
    stream = StringIO()
    writer = csv.writer(stream, lineterminator="\n")
    writer.writerow(("run", "family", "index", "section", "extname", "dtype", "bunit", "scale",
                     "physical_unit", "preview_coverage", "archive_fill", "archive_sources"))
    for (run, family) in schema.layouts:
        layout = development_layout(schema, run, family)
        writer.writerow((run, family, 0, "header", "PRIMARY", "", "", "", "", "", "", ""))
        for index, name in enumerate(layout.order[1:], start=1):
            section = "quality" if name in layout.quality else "measurement"
            if name in layout.masks:
                detail = ("uint8", "1", "boolean", "1", "REPLAY", "", "")
            elif name in layout.additions:
                spec = layout.additions[name]
                detail = (spec["dtype"], spec["unit"], spec["scale"], spec["physical_unit"],
                          "REPLAY", "", "")
            else:
                fields = layout.sources[name]
                field = fields[0]
                coverage = "HII_OR_SF" if len(fields) == 2 else "SOURCE"
                detail = (field.dtype, field.unit, field.scale, field.physical_unit, coverage,
                          field.fill, "|".join(f.name for f in fields))
            writer.writerow((run, family, index, section, name, *detail))
    return stream.getvalue()


if __name__ == "__main__":
    print(render(load_schema()), end="")
