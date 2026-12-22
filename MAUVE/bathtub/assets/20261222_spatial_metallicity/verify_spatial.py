"""Spatial evolution of gas-phase metallicity under atomic gas stripping.

ICRAR Python. Run directly for all checks. Pass --figures DIRECTORY to
reproduce both synthetic figures. Units: Gyr, kpc, gas columns in solar
masses per square parsec. The metal fraction is linear unless logged.
"""
import argparse
from dataclasses import dataclass, replace
from pathlib import Path

import numpy as np
from numpy.testing import assert_allclose
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.special import hyp1f1


@dataclass(frozen=True)
class Disc:
    """Each field may also be an array of values at fixed disc positions."""
    atomic: float = 16.0
    molecular: float = 10.0
    metallicity: float = 0.014
    supply_metallicity: float = 0.007
    conversion: float = 2.0
    depletion: float = 2.0
    returned: float = 0.4
    loading: float = 0.4
    yield_locked: float = 0.010
    stripping: float = 1.4

    @property
    def atomic_loss(self):
        return 1 / self.conversion + self.stripping

    @property
    def molecular_loss(self):
        return (1 - self.returned + self.loading) / self.depletion

    @property
    def enrichment(self):
        return self.yield_locked * (1 - self.returned) / self.depletion

    @property
    def supply(self):
        return self.atomic / self.conversion


def gas_and_metals(disc, time):
    """Exact finite-time columns. The exponential moments are regular at equality."""
    time = np.asarray(time)
    argument = (disc.molecular_loss - disc.atomic_loss) * time
    # Integrals of exp[(gamma_H2 - gamma_HI)u] and (t-u) exp[...] on [0,t].
    added = disc.supply * time * hyp1f1(1, 2, argument)
    integrated_added = disc.supply * time**2 / 2 * hyp1f1(1, 3, argument)
    survival = np.exp(-disc.molecular_loss * time)
    atomic = disc.atomic * np.exp(-disc.atomic_loss * time)
    molecular = survival * (disc.molecular + added)
    metals = survival * (
        disc.molecular * (disc.metallicity + disc.enrichment * time)
        + disc.supply_metallicity * added + disc.enrichment * integrated_added)
    return atomic, molecular, metals


def logs(disc, time):
    _, molecular, metals = gas_and_metals(disc, time)
    return np.log10(metals / molecular), np.log10(molecular / disc.depletion)


def log_derivatives(disc, time):
    atomic, molecular, metals = gas_and_metals(disc, time)
    metallicity = metals / molecular
    supply_per_gas = atomic / disc.conversion / molecular
    return ((disc.enrichment / metallicity
             - (1 - disc.supply_metallicity / metallicity) * supply_per_gas) / np.log(10),
            (supply_per_gas - disc.molecular_loss) / np.log(10))


def centre(values):
    return values - np.mean(values, axis=-1, keepdims=True)


def covariance(first, second):
    return (centre(first) * centre(second)).mean(axis=-1)


def synthetic_disc(radius, angle, heterogeneous=False):
    """Two illustrative discs, sharing the same gas and stripping histories."""
    molecular = 10 * np.exp(-(radius - 4) / 3)
    metallicity = 0.014 * 10**(-0.04 * (radius - 4))
    supply_fraction = 0.50
    if heterogeneous:
        metallicity = metallicity * 10**(-0.060 * np.cos(angle))
        supply_fraction = 0.50 + 0.12 * (radius - 4)
    return Disc(molecular=molecular, atomic=1.6 * molecular,
                metallicity=metallicity,
                supply_metallicity=metallicity * supply_fraction,
                stripping=1.4 + 0.18 * (radius - 4) + 0.60 * np.cos(angle))


def synthetic_statistics(time, heterogeneous=False, n_azimuth=360):
    """Local radial derivative of the ring mean at 4 kpc, scatter and covariance."""
    angle = np.arange(n_azimuth) * (2*np.pi/n_azimuth)
    time = np.atleast_1d(time)[:, None]
    result = []
    for stripped in (True, False):
        def evaluate(radius):
            field = synthetic_disc(radius, angle, heterogeneous)
            if not stripped:
                field = replace(field, stripping=np.zeros_like(angle))
            return logs(field, time)

        step = 1e-4
        grad = ((evaluate(4 + step)[0] - evaluate(4 - step)[0]) / (2*step)).mean(axis=-1)
        abundance, sfr = evaluate(4)
        result.append(np.array([grad, abundance.std(axis=-1),
                                covariance(abundance, sfr), abundance.mean(axis=-1)]))
    return np.stack(result)


def check_mass_budgets():
    """Compare the formula with independently integrated HI, H2 and Sigma_Z."""
    random = np.random.default_rng(20261222)
    n = 100
    field = Disc(atomic=random.uniform(0.2, 20, n), molecular=random.uniform(1, 20, n),
                 metallicity=random.uniform(0.002, 0.020, n),
                 supply_metallicity=random.uniform(0.001, 0.015, n),
                 conversion=random.uniform(1, 4, n), depletion=random.uniform(1, 3, n),
                 returned=random.uniform(0.15, 0.55, n), loading=random.uniform(0, 1.5, n),
                 yield_locked=random.uniform(0.003, 0.015, n),
                 stripping=random.uniform(0, 2.4, n))
    field.atomic[0] = 0
    field.conversion[1:4], field.depletion[1:4] = 2.0, 1.0
    field.returned[1:4], field.loading[1:4] = 0.4, 0.4
    field.stripping[1:4] = [0.5, 0.5 + 1e-10, 0.5 - 1e-10]

    def derivatives(_, state):
        atomic, molecular, metals = state.reshape(3, n)
        transfer = atomic / field.conversion
        formation = molecular / field.depletion
        locked = (1 - field.returned) * formation
        outflow = field.loading * formation
        return np.concatenate([
            -transfer - field.stripping * atomic, transfer - locked - outflow,
            field.yield_locked * locked + field.supply_metallicity * transfer
            - metals / molecular * (locked + outflow)])

    time = np.linspace(0, 3, 81)
    initial = np.concatenate([field.atomic, field.molecular,
                              field.molecular * field.metallicity])
    numeric = solve_ivp(derivatives, (0, time[-1]), initial, t_eval=time, method="DOP853",
                        rtol=1e-13, atol=1e-16)
    if not numeric.success:
        raise RuntimeError(numeric.message)
    atomic, molecular, metals = numeric.y.T.reshape(len(time), 3, n).transpose(1, 0, 2)
    expected = gas_and_metals(field, time[:, None])
    assert_allclose(expected, [atomic, molecular, metals], rtol=2e-10, atol=2e-12)
    error = np.max(np.abs(np.log10(metals/molecular) - logs(field, time[:, None])[0]))
    print(f"{n} histories x {time.size} times. Maximum log metallicity error {error:.3g} dex")
    if error > 2e-11:
        raise AssertionError("Mass budget comparison failed")
    return field


def check_spatial_identities(field):
    time = 0.97
    step = 1e-5
    metal, sfr = logs(field, time)
    metal_rate, sfr_rate = log_derivatives(field, time)
    later, earlier = logs(field, time + step), logs(field, time - step)
    assert_allclose((np.asarray(later) - np.asarray(earlier))/(2*step),
                    [metal_rate, sfr_rate], atol=1.5e-10)
    assert_allclose((later[0].var() - earlier[0].var())/(2*step),
                    2*covariance(metal, metal_rate), atol=3e-11)
    assert_allclose((later[0].std() - earlier[0].std())/(2*step),
                    covariance(metal, metal_rate)/metal.std(), atol=3e-11)
    assert_allclose((covariance(*later) - covariance(*earlier))/(2*step),
                    covariance(metal_rate, sfr) + covariance(metal, sfr_rate), atol=3e-11)

    reference = replace(field, stripping=0.0)
    ref_metal, ref_sfr = logs(reference, time)
    change_metal, change_sfr = metal - ref_metal, sfr - ref_sfr
    assert_allclose(metal.var()-ref_metal.var(),
                    2*covariance(ref_metal, change_metal)+change_metal.var())
    assert_allclose(covariance(metal, sfr)-covariance(ref_metal, ref_sfr),
                    covariance(change_metal, ref_sfr) + covariance(ref_metal, change_sfr)
                    + covariance(change_metal, change_sfr))

    def mixed_disc(radius):
        return replace(synthetic_disc(radius, np.arange(24)*np.pi/12, True),
                       depletion=2 + 0.15*(radius-4), conversion=2 - 0.1*(radius-4),
                       loading=0.4 + 0.1*(radius-4), yield_locked=0.01 + 0.001*(radius-4))

    # Integrate the linear metallicity gradient using the exact survival weight.
    nodes, weights = np.polynomial.legendre.leggauss(40)
    entry = time * (nodes[:, None] + 1) / 2
    centre_field = mixed_disc(4)
    inner, outer = mixed_disc(4-step), mixed_disc(4+step)
    atomic, gas, metals = gas_and_metals(centre_field, entry)
    gas_today = gas_and_metals(centre_field, time)[1]
    survival = gas/gas_today * np.exp(-centre_field.molecular_loss*(time-entry))

    def supply_per_gas(disc):
        atomic, molecular, _ = gas_and_metals(disc, entry)
        return atomic / disc.conversion / molecular

    source = ((outer.enrichment - inner.enrichment)
              + atomic / centre_field.conversion / gas *
              (outer.supply_metallicity - inner.supply_metallicity)
              - (metals/gas - centre_field.supply_metallicity) *
              (supply_per_gas(outer) - supply_per_gas(inner))) / (2 * step)
    initial_gradient = (outer.metallicity-inner.metallicity) / (2*step)
    predicted = (initial_gradient * centre_field.molecular * np.exp(
        -centre_field.molecular_loss*time) / gas_today
        + time / 2 * np.sum(weights[:, None]*source*survival, axis=0))
    measured = (10**logs(outer, time)[0] - 10**logs(inner, time)[0]) / (2*step)
    assert_allclose(predicted, measured, atol=3e-12)
    # Compare the time derivative of the ring gradient with the radial derivative
    # of the instantaneous log enrichment rate, using independent step sizes.
    def ring_gradient(age):
        return np.mean((logs(outer, age)[0] - logs(inner, age)[0]) / (2*step))

    time_step = 5e-4
    slope_rate = (ring_gradient(time+time_step) - ring_gradient(time-time_step))/(2*time_step)
    radial_contrast = log_derivatives(outer, time)[0] - log_derivatives(inner, time)[0]
    assert_allclose(slope_rate, np.mean(radial_contrast)/(2*step), atol=2e-8)
    # At the same global epoch, a radial gradient of onset time changes the slope.
    exposure_slope = 0.2
    predicted_log = (predicted/(np.log(10)*10**logs(centre_field,time)[0])
                     + exposure_slope * log_derivatives(centre_field,time)[0])
    actual_log = (logs(outer,time+step*exposure_slope)[0]
                  - logs(inner,time-step*exposure_slope)[0])/(2*step)
    assert_allclose(predicted_log, actual_log, atol=2e-10)
    print("Gradient integral, varying exposure, moment derivatives and matched differences passed")


def check_early_results(field):
    t = 1e-4
    # Recover the leading coefficients by step halving to reduce O(t) errors.
    ref = replace(field, stripping=0)
    initial_z, initial_sfr = logs(field, 0.0)
    rate = field.stripping * field.supply / field.molecular
    predicted = np.array([
        covariance(initial_z, rate * (1 - field.supply_metallicity / field.metallicity)),
        (covariance(initial_sfr, rate * (1 - field.supply_metallicity / field.metallicity))
         - covariance(initial_z, rate))/2,
    ]) / np.log(10)

    def heterogeneous_coefficients(step):
        z, sfr = logs(field, step)
        z_ref, sfr_ref = logs(ref, step)
        return np.array([z.var()-z_ref.var(),
                         covariance(z, sfr)-covariance(z_ref, sfr_ref)]) / step**2

    extrapolated = 2*heterogeneous_coefficients(t/2)-heterogeneous_coefficients(t)
    assert_allclose(extrapolated, predicted, atol=5e-8)
    strip = np.linspace(0, 3, 101)
    for fraction in (0.5, 1.0, 1.2):
        disc = Disc(stripping=strip, supply_metallicity=0.014*fraction)
        order = 3 if fraction == 1 else 2
        sfr_amplitude = -disc.supply/disc.molecular/(2*np.log(10))
        metal_amplitude = (-sfr_amplitude*(1-fraction) if order == 2 else
                           -2*sfr_amplitude*disc.enrichment/(3*disc.metallicity))

        def uniform_coefficients(step):
            z, sfr = logs(disc, step)
            return np.array([z.std()/step**order, covariance(z, sfr)/step**(order+2)])

        extrapolated = 2*uniform_coefficients(0.001)-uniform_coefficients(0.002)
        assert_allclose(extrapolated, [abs(metal_amplitude)*strip.std(),
                                       metal_amplitude*sfr_amplitude*strip.var()], rtol=4e-5)
    print("Heterogeneous early variance and covariance and all three contrast cases passed")


def matched_columns(time=2.0, n=101):
    """Change HI at onset to reproduce the same molecular columns as varying stripping."""
    variable = Disc(stripping=np.linspace(0, 3.2, n))
    _, molecular, metals = gas_and_metals(variable, time)
    fixed = Disc()
    retained = fixed.molecular * np.exp(-fixed.molecular_loss * time)
    supplied = gas_and_metals(fixed, time)[1] - retained
    varying_atomic = replace(fixed, atomic=fixed.atomic*(molecular-retained)/supplied)
    _, same_molecular, other_metals = gas_and_metals(varying_atomic, time)
    assert_allclose(molecular, same_molecular, rtol=1e-13)
    return molecular, metals, other_metals


def check_ordering_and_curvature():
    for time in (0.2, 1.0, 2.0, 4.0):
        molecular, metals, other_metals = matched_columns(time=time)
        log_sfr = np.log10(molecular/2)
        for column in (metals, other_metals):
            z = np.log10(column/molecular)
            if not (-log_sfr.var() < covariance(z, log_sfr) < -z.var() < 0):
                raise AssertionError("Pairwise bound failed")
        slopes = np.diff(metals)/np.diff(molecular)
        if not np.all(np.diff(slopes) > 0):  # molecular column decreases in this ordering
            raise AssertionError("Expected strict concavity")
        comparison = np.diff(other_metals)/np.diff(molecular)
        assert_allclose(comparison, comparison[0], atol=1e-12)
        # At fixed mean molecular column the uniform-rate model must have more
        # metal mass. Varying initial HI alone must preserve the mean relation.
        def excess_column(rate):
            return gas_and_metals(Disc(stripping=rate), time)[1] - molecular.mean()

        uniform_rate = brentq(excess_column, 0, 3.2)
        _, uniform_gas, uniform_metals = gas_and_metals(Disc(stripping=uniform_rate), time)
        assert_allclose(uniform_gas, molecular.mean(), atol=1e-11)
        if not metals.mean()/molecular.mean() < uniform_metals/uniform_gas:
            raise AssertionError("Expected lower mass-weighted metallicity for varying stripping")
        assert_allclose(other_metals.mean(),
                        other_metals[0] + comparison[0]*(molecular.mean()-molecular[0]),
                        rtol=1e-11)
    # Check the analytic derivative ratio with a separate entry-time quadrature.
    nodes, weights = np.polynomial.legendre.leggauss(64)
    time = 1.6
    entry = (nodes + 1)*time/2
    disc = Disc(depletion=1.0, stripping=np.linspace(0, 2.5, 61)[:, None])
    weight = entry * weights * np.exp((disc.molecular_loss-disc.atomic_loss)*entry)
    mean_time = np.sum(entry*weight,axis=-1)/weight.sum(axis=-1)
    variance_time = np.sum((entry-mean_time[:,None])**2*weight,axis=-1)/weight.sum(axis=-1)

    def columns(offset):
        _, m, z = gas_and_metals(replace(disc, stripping=disc.stripping+offset), time)
        return m.ravel(), z.ravel()

    def slope_estimates(step):
        plus, midpoint, minus = columns(step), columns(0), columns(-step)
        slope = (plus[1]-minus[1])/(plus[0]-minus[0])
        derivative = ((plus[1]-midpoint[1])/(plus[0]-midpoint[0])
                      - (midpoint[1]-minus[1])/(midpoint[0]-minus[0]))/step
        return np.array([slope, derivative])

    # Fourth-order extrapolation avoids subtracting two nearly identical secants.
    slope, derivative_slope = (4*slope_estimates(0.002) - slope_estimates(0.004))/3
    assert_allclose(slope, disc.supply_metallicity+disc.enrichment*(time-mean_time),
                    atol=1e-10)
    assert_allclose(derivative_slope, disc.enrichment*variance_time, atol=1e-10)
    for field, sign in ((Disc(molecular=np.linspace(3, 20, 51)), 1),
                        (Disc(atomic=np.linspace(3, 20, 51)), -1),
                        (Disc(depletion=1, stripping=np.linspace(0, 2, 51)), -1)):
        if np.sign(covariance(*logs(field, 1.0))) != sign:
            raise AssertionError("Unexpected covariance sign")
    print("Covariance bounds, driver signs, curvature and matched mean gas columns passed")


def check_late_limit():
    field = Disc(stripping=np.linspace(0.5, 2.4, 71))
    difference = field.atomic_loss - field.molecular_loss
    remaining = field.molecular + field.supply/difference
    offset = field.supply_metallicity + (field.molecular * (
        field.metallicity - field.supply_metallicity)
        - field.enrichment * field.supply/difference**2) / remaining
    t = 75.0
    z, sfr = logs(field, t)
    assert_allclose(10**z-field.enrichment*t, offset, atol=2e-14)
    assert_allclose(centre(sfr), centre(np.log10(remaining)), atol=2e-14)
    # Numerical comparison of the scaled limits using the exact late-time form.
    t = 1e6
    scaled = np.log1p(offset/(field.enrichment*t))/np.log(10)
    assert_allclose(t*scaled.std(), offset.std()/(field.enrichment*np.log(10)), rtol=1e-5)
    print("Late-time metal offset and centred log SFR limit passed")


def make_figures(directory):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import MaxNLocator

    ink, sea, rust, grey, grid = "#152f44", "#00766f", "#aa4b19", "#567185", "#dae5e9"
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 10.4, "text.color": ink,
        "axes.labelcolor": ink, "axes.spines.top": False, "axes.spines.right": False,
        "axes.edgecolor": "#9bb3bc", "axes.linewidth": 0.8, "xtick.color": grey,
        "ytick.color": grey, "axes.titleweight": "bold", "axes.titlecolor": ink,
        "axes.titlesize": 11.2, "mathtext.fontset": "dejavusans",
    })
    directory.mkdir(exist_ok=True, parents=True)
    time = np.linspace(0, 5, 241)
    figure, panels = plt.subplots(2, 2, figsize=(9.05, 6.25), sharex=True)
    figure.subplots_adjust(left=0.117, right=0.981, bottom=0.11, top=0.861,
                           wspace=0.318, hspace=0.35)
    for i, (label, colour, case) in enumerate((
            ("A   Initially uniform ring", sea, False),
            ("B   Initial metallicity lower on the more stripped side", rust, True))):
        current, reference = synthetic_statistics(time, case)
        changes = current - reference
        for ax, values in zip(panels.flat,
                              (changes[3], changes[0], changes[1], 1e3*changes[2])):
            ax.plot(time, values, color=colour, lw=2.3, label=label, ls="-" if not i else "--")
            ax.scatter(1.0, values[48], color=colour, s=31, edgecolors="white", lw=0.7,
                       zorder=5)
    for ax, title, unit in zip(panels.flat,
                               ("Mean log metallicity", "Radial metallicity gradient",
                                "Azimuthal scatter", "Metallicity–SFR covariance"),
                               ("Difference (dex)", r"Difference (dex kpc$^{-1}$)",
                                "Difference (dex)", r"Difference ($10^{-3}$ dex$^2$)")):
        ax.set_title(title, loc="left", pad=7)
        ax.set_ylabel(unit)
        ax.set_xlim(0,5)
        ax.yaxis.set_major_locator(MaxNLocator(5))
        ax.axhline(0, lw=.85, color=grey, zorder=0)
        ax.grid(axis="y", color=grid, lw=0.6)
        ax.set_axisbelow(True)
    for ax in panels[1]:
        ax.set_xlabel("Time since onset (Gyr)")
    figure.legend(*panels[0,0].get_legend_handles_labels(), loc="upper center",
                  bbox_to_anchor=(0.526, 0.996), ncol=2, frameon=False, handlelength=2.8)
    figure.savefig(directory/"spatial_response.png", dpi=240, facecolor="white")
    plt.close(figure)

    molecular, metals, other_metals = matched_columns(n=241)
    figure, axes = plt.subplots(1, 2, figsize=(9.05, 3.9))
    figure.subplots_adjust(left=0.105, right=0.981, bottom=0.195, top=0.757, wspace=0.335)
    for column, label, colour, style in ((metals, "Vary the stripping rate", sea, "-"),
                                         (other_metals, "Vary the initial H I column", rust, "--")):
        axes[0].plot(molecular, column/molecular*1000, lw=2.35, color=colour, ls=style,
                     label=label)
        axes[1].plot(molecular, column, lw=2.35, color=colour, ls=style)
    for ax, title, unit in zip(axes, ("Gas-phase metallicity", "Metal mass surface density"),
                               (r"$10^3 Z_{\rm gas}$", r"$\Sigma_Z$ ($M_\odot$ pc$^{-2}$)")):
        ax.set_xlabel(r"$\Sigma_{\rm H_2}$ ($M_\odot$ pc$^{-2}$)", labelpad=5)
        ax.set_title(title, loc="left", pad=8)
        ax.set_ylabel(unit)
        ax.grid(axis="y", color=grid, lw=0.65)
        ax.set_axisbelow(True)
    figure.legend(*axes[0].get_legend_handles_labels(), loc="upper center", ncol=2,
                  frameon=False, handlelength=2.8, bbox_to_anchor=(0.52, 1.0))
    figure.savefig(directory/"metal_columns.png", dpi=240, facecolor="white")
    plt.close(figure)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--figures", type=Path)
    args = parser.parse_args()
    sample = check_mass_budgets()
    check_spatial_identities(sample)
    check_early_results(sample)
    check_ordering_and_curvature()
    check_late_limit()
    print("At 1 Gyr, columns are radial slope, scatter, covariance and mean log metallicity")
    for case in (False, True):
        current, reference = synthetic_statistics([1],case)
        fine = synthetic_statistics([1],case,n_azimuth=720)
        assert_allclose(fine, [current,reference], atol=3e-11)
        print("B" if case else "A", "stripped", current[:,0], "starved", reference[:,0],
              "difference", (current-reference)[:,0])
    if args.figures:
        make_figures(args.figures)
