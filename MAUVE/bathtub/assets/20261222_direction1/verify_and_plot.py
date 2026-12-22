"""Check the direction 1 solution against the three original mass budgets.

Run with the ICRAR Python environment. The default run writes nothing.
Pass --plot path/to/trajectories.png to reproduce the illustration.
Time is in Gyr. Gas columns share a common surface-density unit.
"""
import argparse
from dataclasses import dataclass, replace
from pathlib import Path

import numpy as np
from numpy.testing import assert_allclose
from scipy.integrate import solve_ivp
from scipy.optimize import brentq


@dataclass(frozen=True)
class Region:
    atomic_initial: float = 2.0
    molecular_initial: float = 1.0
    metallicity_initial: float = 0.006
    metallicity_supply: float = 0.002
    yield_locked: float = 0.005
    returned: float = 0.4
    loading: float = 0.9
    depletion: float = 1.5
    conversion: float = 4.0
    stripping: float = 0.25

    @property
    def atomic_rate(self):
        return 1 / self.conversion + self.stripping

    @property
    def molecular_rate(self):
        return (1 - self.returned + self.loading) / self.depletion

    @property
    def supply_initial(self):
        return self.atomic_initial / self.conversion

    @property
    def production_per_gas(self):
        return self.yield_locked * (1 - self.returned) / self.depletion


def integrals(rate_difference, time):
    """Integrate exp(rate_difference * t) once and twice, including equality."""
    if rate_difference == 0:
        return time, time**2 / 2
    argument = rate_difference * time
    first = np.expm1(argument) / rate_difference
    # Taylor series of (exp(x) - 1 - x)/x**2 avoids subtraction near zero.
    second = np.where(
        np.abs(argument) < 0.01,
        time**2 * np.polynomial.polynomial.polyval(
            argument, [1/2, 1/6, 1/24, 1/120, 1/720, 1/5040, 1/40320]
        ),
        (np.expm1(argument) - argument) / rate_difference**2,
    )
    return first, second


def solution(region, time):
    """Return HI, H2, metal column and linear metal mass fraction."""
    time = np.asarray(time, dtype=float)
    first, second = integrals(region.molecular_rate - region.atomic_rate, time)
    survival = np.exp(-region.molecular_rate * time)
    atomic = region.atomic_initial * np.exp(-region.atomic_rate * time)
    molecular = survival * (region.molecular_initial + region.supply_initial * first)
    excess = survival * (
        region.molecular_initial * (region.metallicity_initial - region.metallicity_supply)
        + region.production_per_gas *
        (region.molecular_initial * time + region.supply_initial * second)
    )
    metal_column = region.metallicity_supply * molecular + excess
    abundance = np.divide(metal_column, molecular, where=molecular > 0,
                          out=np.full_like(molecular, np.nan))
    return atomic, molecular, metal_column, abundance


def integrate_mass_budgets(region, time):
    """Independent integration with original gas, stellar and metal fluxes."""
    def rates(_, columns):
        atomic, molecular, metal_column = columns
        supply = atomic / region.conversion
        star_formation = molecular / region.depletion
        locked = (1 - region.returned) * star_formation
        feedback = region.loading * star_formation
        abundance = metal_column / molecular if molecular > 0 else 0.0
        return (
            -supply - region.stripping * atomic,
            supply - locked - feedback,
            region.yield_locked * locked + region.metallicity_supply * supply
            - abundance * (locked + feedback),
        )

    initial = (region.atomic_initial, region.molecular_initial,
               region.metallicity_initial * region.molecular_initial)
    result = solve_ivp(rates, (0, time[-1]), initial, t_eval=time,
                       method="DOP853", rtol=2e-13, atol=2e-16)
    if not result.success:
        raise RuntimeError(result.message)
    return result.y


def check_mass_budgets():
    base = Region()
    scenarios = [replace(base, stripping=value, atomic_initial=5)
                 for value in (0.0, 0.75, 0.75 - 1e-10, 0.75 + 1e-10, 2.25)]
    scenarios += [
        replace(base, atomic_initial=0), replace(base, molecular_initial=0),
        replace(base, yield_locked=0), replace(base, metallicity_initial=0),
        replace(base, atomic_initial=0, molecular_initial=0),
        replace(base, metallicity_initial=base.metallicity_supply),
        replace(base, metallicity_initial=0.0005, stripping=1.75),
        base,
    ]
    rng = np.random.default_rng(20261222)
    for _ in range(100):
        scenarios.append(Region(
            atomic_initial=rng.uniform(0.1, 8), molecular_initial=rng.uniform(0.3, 3),
            metallicity_initial=rng.uniform(0, 0.012), metallicity_supply=rng.uniform(0, 0.005),
            yield_locked=rng.uniform(0.002, 0.012), returned=rng.uniform(0.1, 0.55),
            loading=rng.uniform(0, 1.8), depletion=rng.uniform(0.8, 3),
            conversion=rng.uniform(0.8, 5), stripping=rng.uniform(0, 2),
        ))
    time = np.linspace(0, 3, 121)
    max_error = 0.0
    samples = 0
    for region in scenarios:
        atomic, molecular, metal_column, abundance = solution(region, time)
        numeric = integrate_mass_budgets(region, time)
        assert_allclose([atomic, molecular, metal_column], numeric, rtol=2e-10, atol=3e-13)
        valid = numeric[1] > 0
        if np.any(np.isfinite(abundance[~valid])):
            raise AssertionError("Metallicity is undefined in an empty reservoir")
        if valid.any():
            numeric_abundance = numeric[2, valid] / numeric[1, valid]
            assert_allclose(abundance[valid], numeric_abundance, rtol=1e-10, atol=2e-13)
            max_error = max(max_error, np.max(np.abs(abundance[valid] - numeric_abundance)))
            samples += valid.sum()
    print(f"{len(scenarios)} histories, {time.size} times each, {samples} defined abundances")
    print(f"Maximum absolute metal mass fraction error against DOP853 = {max_error:.3g}")


def abundance_slope(region, time):
    atomic, molecular, _, abundance = solution(region, time)
    return (region.production_per_gas
            - (abundance - region.metallicity_supply) * atomic / region.conversion / molecular)


def check_chemical_histories():
    time = np.linspace(0, 5, 501)
    for initial in (0.004, 0.006, 0.008):
        region = Region(metallicity_initial=initial)
        _, molecular, _, abundance = solution(region, time)
        assert_allclose(molecular, np.exp(-0.5 * time))
        assert_allclose(abundance, 0.006 + (initial - 0.006) * np.exp(-0.5 * time))
    oversupplied = Region(atomic_initial=8, stripping=0.75)
    minima = []
    for initial in (0.0035, 0.0045, 0.0065):
        region = replace(oversupplied, metallicity_initial=initial)
        minimum = brentq(lambda t: abundance_slope(region, t), 0, 2)
        minima.append(minimum)
        expected = np.sqrt((initial - region.metallicity_supply) / region.production_per_gas
                           - 0.25) - 0.5
        assert_allclose(minimum, expected, atol=1e-12)
    print("SFR peak at 0.5 Gyr. Abundance minima (Gyr) =", np.round(minima, 7))
    for region in (Region(atomic_initial=1, metallicity_initial=0.005),
                   Region(atomic_initial=7, metallicity_initial=0.007),
                   Region(atomic_initial=7, stripping=1.25, metallicity_initial=0.007),
                   Region(atomic_initial=8, stripping=0.75, metallicity_initial=0.0035)):
        atomic, molecular, _, abundance = solution(region, time)
        replenishment = molecular * region.conversion / atomic
        initial = replenishment[0]
        difference = region.molecular_rate - region.atomic_rate
        if difference:
            integrated = (time - replenishment + initial) / difference
        else:
            integrated = initial * time + time**2 / 2
        target = region.metallicity_supply + region.production_per_gas * replenishment
        weighted_gap = (np.exp(region.molecular_rate * time) * molecular
                        / region.supply_initial * (abundance - target))
        assert_allclose(weighted_gap, initial * (region.metallicity_initial - target[0])
                        - region.production_per_gas * (1 - difference * initial) * integrated,
                        rtol=2e-11, atol=1e-13)
    for stripping in (0.25, 0.75, 1.25):
        region = Region(atomic_initial=3, stripping=stripping)
        shifted = replace(region, metallicity_initial=0.009)
        _, molecular, _, abundance = solution(region, time)
        measured = (solution(shifted, time)[3] - abundance) / 0.003
        expected = region.molecular_initial * np.exp(-region.molecular_rate * time) / molecular
        assert_allclose(measured, expected, atol=1e-13)
    print("Constant phase ratio, extremum identity and initial-abundance dependence passed")


def check_matched_regions():
    time = np.linspace(0.01, 5, 501)
    for atomic in (0.8, 4.0, 8.0):
        for stripping in (0.25, 0.75, 1.25):
            for initial in (0.001, 0.002, 0.006):
                region = Region(atomic_initial=atomic, stripping=stripping,
                                metallicity_initial=initial)
                reference = replace(region, stripping=0)
                _, molecular, _, abundance = solution(region, time)
                _, reference_gas, _, reference_abundance = solution(reference, time)
                upper = (reference_abundance - region.metallicity_supply) * (
                    reference_gas / molecular - 1)
                if not (np.all(molecular < reference_gas)
                        and np.all(abundance - reference_abundance < upper)):
                    raise AssertionError("Matched upper bound failed")
                if initial >= region.metallicity_supply and not np.all(abundance > reference_abundance):
                    raise AssertionError("Matched lower bound failed")
                t = 0.001
                _, gas, _, metallicity = solution(region, t)
                _, gas_reference, _, metallicity_reference = solution(reference, t)
                coefficient = stripping * region.supply_initial / region.molecular_initial
                assert_allclose(np.log(gas / gas_reference), -coefficient * t**2 / 2,
                                rtol=0.004)
                if initial == region.metallicity_supply:
                    leading = region.production_per_gas * coefficient * t**3 / 3
                else:
                    leading = (initial - region.metallicity_supply) * coefficient * t**2 / 2
                assert_allclose(metallicity - metallicity_reference, leading, rtol=0.008)
    print("27 matched stripping comparisons and small-time coefficients passed")


def make_figure(path: Path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import MultipleLocator

    ink, muted, grid = "#193349", "#526979", "#dce6eb"
    colours = ("#00766f", "#985414", "#7b458e")
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 10.2, "axes.labelcolor": ink,
        "text.color": ink, "xtick.color": muted, "ytick.color": muted,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.edgecolor": "#98aeb9", "axes.linewidth": 0.8,
        "mathtext.fontset": "dejavusans", "axes.titleweight": "bold",
    })
    fig, panels = plt.subplots(2, 2, figsize=(8.6, 5.6), sharex="col",
                               gridspec_kw={"height_ratios": [0.78, 1.22]})
    fig.subplots_adjust(left=0.105, right=0.974, top=0.91, bottom=0.12,
                        wspace=0.25, hspace=0.18)
    for index, (region, initials, end, title) in enumerate((
        (Region(), (0.004, 0.006, 0.008), 4.0, "A   Fixed atomic-to-molecular ratio"),
        (Region(atomic_initial=8, stripping=0.75),
         (0.0035, 0.0045, 0.0065), 1.5, "B   Initial supply exceeds losses"),
    )):
        top, bottom = panels[:, index]
        time = np.linspace(0, end, 601)
        for axis in (top, bottom):
            axis.grid(axis="y", color=grid, lw=0.7)
            axis.tick_params(length=3.2, width=0.7, pad=5)
            axis.set_xlim(0, end)
            axis.set_axisbelow(True)
            axis.xaxis.set_major_locator(MultipleLocator(1 if index == 0 else 0.5))
            if index:
                axis.axvline(0.5, ls=(0, (4, 3)), lw=1.2, color=muted, zorder=1)
        top.set_title(title, loc="left", fontsize=11.0, pad=11, color=ink)
        top.plot(time, solution(region, time)[1] / region.molecular_initial, color=ink, lw=2.3)
        bottom.set_xlabel("Time since onset (Gyr)", labelpad=6)
        for initial, colour, style in zip(initials, colours, ("-", "--", "-.")):
            example = replace(region, metallicity_initial=initial)
            abundance = solution(example, time)[3]
            bottom.plot(time, abundance * 1000, lw=2.1, color=colour, ls=style)
            if index:
                minimum = brentq(lambda t: abundance_slope(example, t), 0, end)
                bottom.scatter([minimum], [solution(example, minimum)[3] * 1000],
                               color=colour, s=49, edgecolor="white", lw=1.1, zorder=6)
        if index:
            top.scatter([0.5], [2 * np.exp(-0.5)], color=ink, edgecolor="white",
                        lw=1, s=45, zorder=5)
            top.annotate("SFR peak", (0.5, 2 * np.exp(-0.5)), (0.68, 1.23), fontsize=9.4)
            top.set_ylim(0.86, 1.285)
            top.set_yticks([0.9, 1.0, 1.1, 1.2])
            bottom.set_ylim(3.0, 6.8)
            bottom.set_yticks([3, 4, 5, 6])
            bottom.text(1.43, 6.35, "Dots mark abundance minima", ha="right",
                        color=muted, fontsize=9.1)
        else:
            top.set_ylim(0, 1.06)
            top.set_yticks([0, 0.25, 0.5, 0.75, 1])
            top.set_ylabel(r"$\Sigma_{\rm SFR}(t)\,/\,\Sigma_{\rm SFR}(0)$", labelpad=6)
            bottom.set_ylabel(r"Metal mass fraction $\,10^3 Z_{\rm gas}(t)$", labelpad=6)
            bottom.set_ylim(3.8, 8.2)
            bottom.set_yticks([4, 5, 6, 7, 8])
            bottom.text(3.85, 7.68, "Common target  0.006", ha="right",
                        color=muted, fontsize=9.2)
    fig.savefig(path, dpi=260, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plot", type=Path, help="Optional output image filename")
    args = parser.parse_args()
    check_mass_budgets()
    check_chemical_histories()
    check_matched_regions()
    if args.plot is not None:
        make_figure(args.plot)
