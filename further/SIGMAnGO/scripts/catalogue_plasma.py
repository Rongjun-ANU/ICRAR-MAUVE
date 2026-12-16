"""Direct-method scalars from integrated spectra, using the P5 solvers."""

from functools import cache
from pathlib import Path

import numpy as np

from sigmango.coverage import LineCoverage
from sigmango.io.provenance import digest
from sigmango.metallicity import direct_method as dm
from . import catalogue_schema as cat
from .integrated import _finite


def plasma(d, blocks, reference):
    import pyneb

    @cache
    def atom(element, stage):
        obj = pyneb.Atom(element, stage)
        levels = element.lower() + "_" + "i"*stage + "_levels.dat"
        files = [Path(obj.atomPath) / obj.atomFile, Path(obj.collPath) / obj.collFile,
                 Path(pyneb.__file__).parent / "atomic_data/levels" / levels]
        if {p.name: digest(p) for p in files} != reference["atoms"][element+str(stage)]:
            raise ValueError("PyNeb atomic inputs differ from IC3392")
        if element == "O" and stage == 2:
            if [tuple(obj.getTransition(w)) for w in dm.OII_WAVES] != [(5, 2), (4, 2), (5, 3), (4, 3)]:
                raise ValueError("Unexpected red [O II] lines")
            name = pyneb.atomicData.getDataFile("H1", "rec")
            if {name: digest(Path(pyneb.atomicData.getDirForFile(name)) / name)} != reference["hbeta"]:
                raise ValueError("Changed PyNeb recombination data")
        return obj

    grid = dm._grid(dm.CHECKOUT / dm.SII_LOOKUP)
    if reference["pyneb"] != pyneb.__version__ or reference["lookup_sha256"] != dm.LOOKUP_SHA:
        raise ValueError("Changed PyNeb version or lookup")
    settings = dict(pyneb=pyneb.__version__, lookup_sha256=dm.LOOKUP_SHA, solver_sha256=digest(dm.__file__),
                    density="raw SII on each support at 10000 K", dust="integrated Calzetti",
                    k25_range_K=[8000, 13000], errors="endpoint half differences in quadrature",
                    atomic_reference="G8900 manifest products.gas.metadata.plasma",
                    reference_sha256=d["runs"]["G8900"]["manifest_sha256"])
    runs = {r["run_id"]: r for r in d["runs"].values()}
    for aid, block in blocks.items():
        ap = d["apertures"][aid]
        kind = ap["support"]
        if kind not in ("density", "nitrogen", "oxygen"):
            continue
        run = runs[ap["run_id"]]
        state = block["correction"]["state"]
        def pairs(i):
            return {k: tuple(np.asarray([[v]], float) for v in row[i:i+2])
                    for k, row in block["measurements"].items()}

        raw, corrected = pairs(0), pairs(2)
        names = frozenset(raw)
        coverage = LineCoverage(4800., float(run["band"]), names, names)
        density = dm.derive_density(raw, np.ones((1, 1), bool), np.zeros((1, 1)), atom("S", 2), grid)

        def value(data, key):
            return _finite(data[key].item())

        def save(name, field, data, key, *, recipe="SFRZ-PyNeb-1", available=True,
                 extra=None, params=None, status="no_solution", diagnostics=None):
            x = value(data, key) if available else None
            err = value(data, key+"_ERR") if x is not None else None
            info = dict(diagnostics or {})
            if x is None:
                info["status"] = state if state != "ready" else status
            fields = {field: x, field+"_err": err, **(extra or {})}
            if not ap["n_spax"]:
                fields = dict.fromkeys(fields)
                info["status"] = "empty"
            cat.result(d, aid, name, recipe, fields, source=block["source"],
                       diagnostics=info, settings=dict(settings, **(params or {})))

        diagnostic = {k: a.item() for k, a in density.items() if k.startswith("NE_SII_")
                      and k not in ("NE_SII_ALL", "NE_SII_ERR", "NE_SII_FILLED")}
        if kind == "density":
            flags = dict(fixed20=int(density["NE_SII_FIXED20"].item()),
                         exact_high_density=int(density["NE_SII_EXACT_HIDEN"].item()))
            save("NE_SII", "ne_sii", density, "NE_SII", extra=flags, diagnostics=diagnostic)
            continue

        diagnostic.update(ne_sii=value(density, "NE_SII"), ne_sii_err=value(density, "NE_SII_ERR"))
        for legacy in ([False, True] if kind == "oxygen" else [False]):
            flags = {}
            out = dm.derive_temperatures(coverage, raw, corrected, (density["NE_SII"], density["NE_SII_ERR"]),
                                         atom_factory=atom, legacy_oii=legacy, diagnostics=flags)
            diag = dict(diagnostic, **{k: v.item() for k, v in flags.items() if k in dm.SOLVER_FLAGS})
            te = value(out, "TE_NII")
            if kind == "nitrogen":
                save("TE_NII", "te_nii", out, "TE_NII", diagnostics=diag)
                save("NII_K25", "o_h", out, "O_H_NII_K25",
                     available=te is not None and 8000 <= te <= 13000,
                     status="no_solution" if te is None else "out_of_range", diagnostics=diag)
            else:
                diag.update(te_nii=te, te_nii_err=value(out, "TE_NII_ERR"),
                            te_oiii=value(out, "TE_OIII_NII_CHAIN"), te_oiii_err=value(out, "TE_OIII_NII_CHAIN_ERR"))
                save("NII_OII7325", "o_h", out, "O_H_NII_OII7325", diagnostics=diag,
                     recipe="SFRZ-PyNeb-1" if legacy else "MAUVE-OII-4-1",
                     params=dict(oxygen_plus=dm.LEGACY_OII if legacy else dm.OII_EXPRESSION))
