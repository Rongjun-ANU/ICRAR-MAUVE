"""Plan and run private MAUVE builds using only the requested modules' inputs."""

from dataclasses import dataclass, field
from pathlib import Path

import yaml

from sigmango.io.inputs import (
    JY22_GRID, Layout, SII_LOOKUP, checked_path, check_weights, read_config, resource_names, source_path,
)
from sigmango.surveys.mauve import Run


# The gas module uses native spatial bins. Continuum EW is independent of
# the optional R-band comparison, which will require stellar photometry.
MODULE_INPUTS = {
    "stellar": ("config", "spatial_binning", "observed_cube", "sfh_maps", "sfh_weights",
                "photometry", "inclination", "lsf_data", "lsf_temp", "templates"),
    "gas": ("config", "spatial_binning", "gas_bin", "mask", "inclination", "sii_lookup", "jy22_grid"),
    "ewha": ("config", "spatial_binning", "gas_bin", "continuum", "redshifts"),
}


@dataclass
class RunPlan:
    run: Run
    build: str
    modules: dict[str, tuple[str, ...]]
    outputs: dict[str, Path]
    logs: dict[str, Path]
    manifest: Path
    cache: Path
    inputs: dict[str, Path] = field(default_factory=dict)
    config_hashes: dict[str, str] = field(default_factory=dict)
    issues: dict[str, str] = field(default_factory=dict)
    notes: list[str] = field(default_factory=list)

    @property
    def ready(self) -> bool:
        """File selection passed. Science validation belongs to each module."""
        return not self.issues


def dependencies(run: Run, modules: list[str] | None) -> dict[str, tuple[str, ...]]:
    if run.variant == "SFH16":
        if modules is not None and modules != ["stellar"]:
            raise ValueError("SFH16 supports only stellar. Select the regular run for gas and EW.")
        return {"stellar": MODULE_INPUTS["stellar"] + ("binning_config", "run_log")}
    if modules is None:
        return MODULE_INPUTS.copy()
    if not modules or len(set(modules)) != len(modules) or not set(modules) <= MODULE_INPUTS.keys():
        raise ValueError(f"Unknown, empty or repeated module selection {modules!r}")
    return {name: MODULE_INPUTS[name] for name in modules}


def plan_run(layout: Layout, build: str, modules: list[str] | None = None) -> RunPlan:
    """Collect path errors in one pass without launching any science driver."""
    run = layout.run
    stages = dependencies(run, modules)
    private = layout.build_dir(build)
    release = layout.release_dir
    outputs = {m: checked_path(release / f"{run.run_id}_{m}.fits") for m in stages}
    logs = {m: checked_path(private / "logs" / f"{m}.log") for m in stages}
    plan = RunPlan(run, build, stages, outputs, logs, checked_path(private / "manifest.json"),
                   checked_path(private / "cache"))
    for key, target in {"build": private, **outputs}.items():
        if target.exists():
            plan.issues[key] = f"Destination already exists: {target}"

    roles = dict.fromkeys(role for needs in stages.values() for role in needs)
    sections = tuple(name for name, role in (("GAS", "gas_bin"), ("CONT", "continuum"))
                     if role in roles)
    resources = {"photometry": "BaSTI+Chabrier.dat", "inclination": "MAUVE_Inclination.dat",
                 "sii_lookup": SII_LOOKUP, "jy22_grid": JY22_GRID}
    config = None
    for role in roles:
        try:
            if role in ("config", "binning_config"):
                owner = run if role == "config" else run.binning_run
                path = layout.ngist / owner.folder / "CONFIG"
                data, digest = read_config(path, owner, sections if role == "config" else ())
                if role == "config" and "stellar" in stages:
                    resources.update(resource_names(data))
                    config = data
                plan.config_hashes[role] = digest
            elif role in ("lsf_data", "lsf_temp", "templates") and config is None:
                continue  # Their filenames depend on the invalid or missing CONFIG.
            else:
                path = source_path(layout, role, resources, plan.notes)
                if role == "sfh_weights" and config is not None:
                    check_weights(path, config["SFH"])
                    draws = config["SFH"].get("MC_PPXF", 0)
                    if type(draws) is not int or draws < 0:
                        raise ValueError("Expected a nonnegative integer SFH.MC_PPXF")
                    if draws >= 2:
                        try:
                            mc = source_path(layout, "sfh_weights_mc", resources, plan.notes)
                        except FileNotFoundError:
                            plan.notes.append("MC weights unavailable. Stellar errors exclude M/L.")
                        else:
                            plan.inputs["sfh_weights_mc"] = mc
                            stages["stellar"] += ("sfh_weights_mc",)
            plan.inputs[role] = path
        except (OSError, ValueError, KeyError, TypeError, AttributeError, EOFError,
                yaml.YAMLError) as error:
            plan.issues[role] = str(error)
    return plan


def build_run(layout: Layout, build: str, modules: list[str], *, progress=None) -> Path:
    """Calculate selected native modules and publish a private completion manifest."""
    from .pipeline import execute

    if not modules:
        raise ValueError("Choose the modules to calculate explicitly")
    plan = plan_run(layout, build, modules)
    if not plan.ready:
        raise ValueError(f"Blocked build {plan.issues}")
    return execute(plan, progress=progress)
