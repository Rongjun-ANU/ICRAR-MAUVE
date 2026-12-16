"""Print the original IC3392 mask names and their equivalent FRESH-1 selections."""

import ast
import csv
from io import StringIO

from sigmango.io.inputs import CHECKOUT
from sigmango.io.provenance import digest

from .check_baseline import DRIVER
from .check_masks import original_states


class Expression:
    """Render the same comparisons and logic used on the actual FITS arrays."""

    def __init__(self, text):
        self.text = text

    def __str__(self):
        return self.text

    def __and__(self, other):
        return Expression(f"({self} & {other})")

    def __or__(self, other):
        return Expression(f"({self} | {other})")

    def __invert__(self):
        return Expression(f"~{self}")

    def __eq__(self, other):
        return Expression(f"({self} == {other})")

    def __gt__(self, other):
        return Expression(f"({self} > {other})")

    def __ge__(self, other):
        return Expression(f"({self} >= {other})")

    def __bool__(self):
        raise TypeError("A mask cannot be used as a scalar condition")


class Fields:
    def __getitem__(self, key):
        return Expression(key)


def render():
    source = CHECKOUT / "SFR+Z.py"
    if digest(source) != DRIVER:
        raise ValueError("Unexpected gas driver revision")
    script = source.read_text().split("= choose_BPT(classification=2)")[0] + "= choose_BPT(classification=2)"
    # Only positions in the original module scope refer to the captured maps.
    lines = {}
    for statement in ast.parse(script).body:
        if isinstance(statement, (ast.FunctionDef, ast.ClassDef)):
            continue
        for node in ast.walk(statement):
            if isinstance(node, ast.Name) and isinstance(node.ctx, ast.Store):
                lines[node.id] = node.lineno
    stream = StringIO()
    writer = csv.writer(stream, lineterminator="\n")
    writer.writerow(("source", "original_name", "dtype", "quality_expression"))
    states = original_states(Fields())
    for name in sorted(states, key=lambda k: (lines[k], k)):
        writer.writerow((f"{source.name}:{lines[name]}", name, "bool", states[name]))
    return stream.getvalue()


if __name__ == "__main__":
    print(render(), end="")
