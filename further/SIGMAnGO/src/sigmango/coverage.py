"""Spectral requirements for the MAUVE gas calculations, independent of pixel quality."""

from dataclasses import dataclass
import math

from astropy.io import fits

from .regions import BPT_LINES

# Match the line names and adopted wavelengths in SFR+Z.py (in Angstrom).
WAVELENGTHS = dict(HB4861=4861, OIII4958=4958, OIII5006=5006, NII5754=5755, OI6300=6300,
                   SIII6312=6312, OI6363=6363, NII6548=6548, HA6562=6562, NII6583=6583,
                   SII6716=6716, SII6730=6730, OII7318=7319, OII7319=7320, OII7329=7329,
                   OII7330=7331, SIII9068=9069)
OII_RED = ("OII7318", "OII7319", "OII7329", "OII7330")
OIII_PAIR = ("OIII4958", "OIII5006")
NII_LINES = ("NII5754", "NII6548", "NII6583")
SIII_LINES = ("SIII6312", "SIII9068")
COMMON = ("HB4861", "HA6562", "SII6716", "SII6730")
NII_OXYGEN = COMMON + NII_LINES + OII_RED + OIII_PAIR

# Work at method granularity so e.g. missing OII never disables [N II] temperature.
REQUIRED = {
    "NE_SII": COMMON,
    "TE_NII": COMMON + NII_LINES,
    "NII_K25": COMMON + NII_LINES,
    "TE_SIII_BR24": COMMON + SIII_LINES,
    "BR24_DIRECT": NII_OXYGEN + SIII_LINES,
    "NII_OII7325": NII_OXYGEN,
}
# These are the outputs of the actual legacy pathways. In particular the archived
# inferred [O III] temperature belongs to the OII7325 gate, not to measured [S III].
QUANTITIES = {
    "NE_SII": ("NE_SII", "NE_SII_ALL"),
    "TE_NII": ("TE_NII",),
    "NII_K25": ("O_H_NII_K25",),
    "TE_SIII_BR24": ("TE_SIII_BR24",),
    "BR24_DIRECT": ("TE_OIII_BR24", "O_PLUS_BR24", "O_DPLUS_BR24", "O_H_BR24_DIRECT"),
    "NII_OII7325": ("TE_OIII_NII_CHAIN", "O_PLUS_NII_OII7325", "O_DPLUS_NII_OII7325", "O_H_NII_OII7325"),
}
FLAGS = {
    "NE_SII": ("NE_SII_FIXED20", "NE_SII_EXACT_HIDEN"),
    "NII_K25": ("NII_K25_VALID",),
    "BR24_DIRECT": ("BR24_DIRECT_VALID",),
    "NII_OII7325": ("NII_OII7325_VALID",),
}
FIELD_METHOD = {field: method for method, names in QUANTITIES.items()
                for field in (*names, *FLAGS.get(method, ()))}


@dataclass(frozen=True)
class LineCoverage:
    lower: float
    upper: float
    fluxes: frozenset[str]
    errors: frozenset[str]

    @classmethod
    def from_names(cls, names, lower, upper):
        """Only native flux and error HDUs count. Never infer support from derived images."""
        lower, upper = float(lower), float(upper)
        if not (math.isfinite(upper) and 0 < lower <= upper):
            raise ValueError("Invalid GAS wavelength limits")
        fluxes, errors = set(), set()
        spelling = {}
        for raw in names:
            name = raw.upper()
            for group, suffix in ((fluxes, "_FLUX"), (errors, "_FLUX_ERR")):
                if not name.endswith(suffix):
                    continue
                label = name.removesuffix(suffix)
                line = "SIII9068" if label == "SIII9069" else label
                if line not in WAVELENGTHS:
                    continue
                if line in group or spelling.setdefault(line, label) != label:
                    raise ValueError(f"Ambiguous gas line {line}")
                group.add(line)
        return cls(lower, upper, frozenset(fluxes), frozenset(errors))

    @classmethod
    def from_fits(cls, path, config):
        gas = config["GAS"]
        with fits.open(path, mode="readonly", do_not_scale_image_data=True) as hdus:
            names = [h.name for h in hdus if h.is_image and h.header["NAXIS"] == 2]
        return cls.from_names(names, gas["LMIN"], gas["LMAX"])

    def reason(self, line):
        if not self.lower <= WAVELENGTHS[line] <= self.upper:
            return "outside wavelength range"
        if line not in self.fluxes:
            return "missing flux" if line in self.errors else "missing flux and error"
        if line not in self.errors:
            return "missing error"
        return None

    @property
    def lines(self):
        return tuple(k for k in WAVELENGTHS if not self.reason(k))

    def missing(self, method):
        return tuple(line for line in REQUIRED[method] if self.reason(line))

    def supports(self, method):
        return not self.missing(method)

    def missing_for(self, name):
        method = FIELD_METHOD.get(name.removesuffix("_ERR"))
        if method:
            return self.missing(method)
        for suffix in ("_FLUX_CORR", "_FLUX_ERR_CORR"):
            if name.endswith(suffix):
                line = name.removesuffix(suffix)
                return (line,) if self.reason(line) else ()
        return ()

    def require_bpt(self):
        missing = [line for line in BPT_LINES if self.reason(line)]
        if missing:
            raise ValueError(f"Incomplete two-diagram BPT inputs {missing}")

    def evaluate(self, operations):
        """Call only supported branches. A skipped branch must allocate no science image."""
        return {name: calculation() for name, calculation in operations.items() if self.supports(name)}

    def describe(self):
        return dict(lower=self.lower, upper=self.upper, fluxes=sorted(self.fluxes), errors=sorted(self.errors),
                    lines=list(self.lines), methods={name: {k: self.reason(k) for k in self.missing(name)}
                                                   for name in REQUIRED})
