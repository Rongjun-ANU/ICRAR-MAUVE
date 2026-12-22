"""MAUVE Direction 1. Extrema of ring log metallicity scatter and log SFR covariance.

Run this file with the ICRAR Python interpreter. --figures DIRECTORY reproduces
the figures. Times are in Gyr. Columns in the checks are in solar masses/pc^2.
Use the weighted population moments of a fixed ring, with no selection changes.
The global checks are floating-point evaluations of analytic bounds.
"""
import argparse
from dataclasses import dataclass, replace
from pathlib import Path

import numpy as np
from numpy.testing import assert_allclose
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.special import gammainc


@dataclass(frozen=True)
class Ring:
    """Fixed molecular column and local coefficients, except for stripping.

    The fields for the two initial metallicities may be arrays. The examples
    have gamma_HI > gamma_H2 everywhere. The shared conversion and molecular
    loss rates both equal 0.5/Gyr initially, so the gap equals the stripping
    rate. Changing both loss rates by the same amount preserves the gaps.
    """
    gap: np.ndarray
    weights: np.ndarray
    initial: float = 0.014
    donor: float = 0.007
    supply_per_gas: float = 0.8
    production: float = 0.003
    molecular_loss: float = 0.5

    def mean(self, x):
        return np.sum(x*self.weights, axis=-1)

    def centre(self, x):
        return x-self.mean(x)[..., None]

    def cov(self, x, y):
        return self.mean(self.centre(x)*self.centre(y))

    def history(self, time):
        """Cancel e^(-gamma_H2 t) analytically, even in the late-time guard.

        The two integrals are integral exp(-gap*u)du and integral u exp(-gap*u)du.
        log_supply_mass is log10 of surviving molecular mass relative to the
        contribution from onset. Its spatial deviations are identical to those
        of log SFR. Physical SFR fractions include exp(-gamma_H2 t).
        """
        time = np.asarray(time)[..., None]
        if np.any(self.gap <= 0):
            raise ValueError("The numerical examples require positive rate gaps")
        exponent = time*self.gap
        added = self.supply_per_gas*(-np.expm1(-exponent))/self.gap
        mass = 1+added
        mean_entry = self.supply_per_gas*gammainc(2, exponent)/(self.gap**2*mass)
        metallicity = (self.donor+(self.initial-self.donor)/mass
                       +self.production*(time-mean_entry))
        supply = self.supply_per_gas*np.exp(-exponent)/mass
        log_supply_mass = np.log1p(added)/np.log(10)
        return metallicity, supply, log_supply_mass, mass*np.exp(-self.molecular_loss*time)

    def moments(self, time):
        """Scatter, covariance, half derivative of variance, covariance derivative."""
        z, supply, log_mass, _ = self.history(time)
        log_z = np.log10(z)
        metal_rate = (self.production-supply*(z-self.donor))/(z*np.log(10))
        sfr_rate = (supply-self.molecular_loss)/np.log(10)
        return (np.sqrt(self.cov(log_z, log_z)), self.cov(log_z, log_mass),
                self.cov(log_z, metal_rate),
                self.cov(metal_rate, log_mass)+self.cov(log_z, sfr_rate))

    def sfr_stats(self, time):
        fractions = self.history(time)[3]
        return self.mean(fractions), fractions.min(axis=-1), fractions.max(axis=-1)


def disc_a(count=360):
    angles = 2*np.pi*np.arange(count)/count
    return Ring(1.4+0.60*np.cos(angles), np.full(count, 1/count))


def three_rates(weights=(0.005, 0.645, 0.350)):
    return Ring(np.array([0.25, 2., 10.]), np.array(weights),
                initial=0.00915, donor=0.009, supply_per_gas=1.0)


def simultaneous_ring(time):
    """Solve for three angular weights at which both derivatives vanish."""
    ring = three_rates()
    z, q, log_mass, _ = ring.history(time)
    log_z = np.log10(z)
    metal_rate = (ring.production-q*(z-ring.donor))/(z*np.log(10))
    sfr_rate = (q-ring.molecular_loss)/np.log(10)

    # Pair ordering (2,3), (3,1), (1,2) associates each pair with the missing sector.
    def differences(x):
        return np.roll(x, -1)-np.roll(x, 1)

    first = differences(log_z)*differences(metal_rate)
    second = differences(metal_rate)*differences(log_mass)+differences(log_z)*differences(sfr_rate)
    products = np.cross(first, second)
    weights = 1/products
    weights = weights/np.sum(weights)
    if np.any(weights <= 0):
        raise ValueError("No positive weights for this prescribed time")
    return three_rates(weights)


def stationary(ring, index, end=50.):
    """Find sign changes, then refine with the analytic time derivatives."""
    time = np.geomspace(1e-3, end, 1801)
    slopes = ring.moments(time)[index+2]
    ids = np.flatnonzero((slopes[:-1]>0) != (slopes[1:]>0))
    return [brentq(lambda t: ring.moments(t)[index+2], time[i], time[i+1],
                   xtol=2e-13, rtol=2e-14) for i in ids]


def product(left, right):
    """Enclose pointwise products on a time interval."""
    vals = np.stack([x*y for x in left for y in right])
    return np.min(vals, axis=0), np.max(vals, axis=0)


def subtract(left, right):
    return left[0]-right[1], left[1]-right[0]


def divide(left, right):
    assert np.min(right[0]) > 0
    return product(left, (1/right[1], 1/right[0]))


def curvature_bound(ring, left, right, index):
    """Bound the second derivative of variance or covariance on a short bracket.

    q decreases and e^(gamma_H2 t)*H2 increases. The corresponding excess
    metal column above Z_Phi increases too. Only common-input cases use this.
    """
    zl, ql, ml, _ = ring.history(left)
    zr, qr, mr, _ = ring.history(right)
    ratio = 10**(mr-ml)
    excess = ((zl-ring.donor)/ratio, (zr-ring.donor)*ratio)
    z = (excess[0]+ring.donor, excess[1]+ring.donor)
    q = (qr, ql)
    p = (ring.production, ring.production)
    dz = subtract(p, product(q, excess))
    ddz = product(q, subtract(product((ring.gap+2*qr, ring.gap+2*ql), excess), p))
    dlnz = divide(dz, z)
    ddlnz = subtract(divide(ddz, z), product(dlnz, dlnz))
    # Here use natural logs. The factor 1/ln(10)^2 is applied at the end.
    dds = (-ql*(ring.gap+ql), -qr*(ring.gap+qr))
    x = (np.log(z[0]), np.log(z[1]))
    s = (np.log(10)*ml, np.log(10)*mr)

    def centered(bounds):
        return (bounds[0]-ring.mean(bounds[1])[..., None],
                bounds[1]-ring.mean(bounds[0])[..., None])

    def cov(a, b):
        return np.array([ring.mean(v) for v in product(centered(a), centered(b))])

    if index == 0:
        bounds = 2*(cov(dlnz, dlnz)+cov(x, ddlnz))
    else:
        bounds = cov(ddlnz, s)+2*cov(dlnz, q)+cov(x, dds)
    return bounds/np.log(10)**2


def guard_peak(ring, time, index):
    """Exclude earlier and later global competitors using the bounds in the note."""
    assert np.ndim(ring.initial) == np.ndim(ring.donor) == 0
    assert ring.initial >= ring.donor >= 0 and ring.production > 0
    assert np.all(ring.weights>0) and abs(ring.weights.sum()-1)<1e-13
    assert np.all(ring.gap > 0)
    best = abs(ring.moments(time)[index])
    radius = 0.01
    brackets = np.linspace(time-radius, time+radius, 257)
    slopes = ring.moments(brackets[[0, -1]])[index+2]
    assert slopes[0]*(-1)**index > 0 and slopes[1]*(-1)**index < 0
    curvatures = curvature_bound(ring, brackets[:-1], brackets[1:], index)
    margin = -curvatures[1].max() if index == 0 else curvatures[0].min()
    assert margin > 0, (time, index, margin)

    # Upper bounds on the tail from the linear metallicity and log SFR ranges.
    minimum = ring.gap.min()
    tail = max(64., 2/minimum)
    while True:
        z_floor = ring.donor+ring.production*(tail-1/minimum)
        linear_range = ring.initial-ring.donor+ring.production/minimum
        log_range = np.log10(1+linear_range/z_floor)
        sfr_range = np.log10(1+ring.supply_per_gas/minimum)
        upper = log_range/2 if index == 0 else log_range*sfr_range/4
        if upper < 0.90*best:
            break
        tail *= 2
        assert tail < 1e6

    # Pairwise metallicity and log SFR differences grow in linear Z and log SFR.
    # Bounding the log Z difference backwards from the right endpoint yields
    # the same multiplicative upper bound for scatter and |covariance|.
    left = np.array([0., time+radius])
    right = np.array([time-radius, tail])
    checks = 0
    for _ in range(52):
        checks += left.size
        end_value = abs(ring.moments(right)[index])
        z_end = np.min(ring.history(right)[0], axis=-1)
        factor = 1-ring.production*(right-left)/z_end
        unresolved = (factor <= 0) | (end_value >= best*factor*(1-1e-12))
        if not unresolved.any():
            break
        a, b = left[unresolved], right[unresolved]
        mid = (a+b)/2
        left, right = np.concatenate((a, mid)), np.concatenate((mid, b))
        assert left.size < 30000
    else:
        raise AssertionError("Could not exclude an alternative peak")
    return tail, checks, margin


def find_peaks(name, ring, verify=True):
    times = []
    for i, label in enumerate(("max scatter", "min covariance")):
        roots = stationary(ring, i)
        values = np.array([abs(ring.moments(t)[i]) for t in roots])
        t = roots[values.argmax()]
        if verify:
            tail, count, margin = guard_peak(ring, t, i)
            print(f"  {label} guard to {tail:g} Gyr and beyond, {count} intervals, "
                  f"curvature margin {margin:.3g}")
        times.append(t)
        scatter, covariance = ring.moments(t)[:2]
        mean, minimum, maximum = ring.sfr_stats(t)
        print(f"{name} {label} t={t:.10f} scatter={scatter:.10f} cov={covariance:.11f} "
              f"SFR mean={mean:.8f} range=[{minimum:.8f},{maximum:.8f}]")
    return np.array(times)


def check_integration():
    """Integrate HI, H2 and metal columns directly, including their derivatives."""
    for ring in (disc_a(48), three_rates(), simultaneous_ring(2.8)):
        n = len(ring.gap)
        t = np.linspace(0, 9, 181)
        initial = np.stack([20*ring.supply_per_gas*np.ones(n), np.full(n, 10.),
                            np.full(n, 10*ring.initial)])
        def rhs(_, state):
            atomic, gas, metals = state.reshape(3, -1)
            supply = atomic/2
            return np.concatenate((-(0.5+ring.gap)*atomic,
                                   supply-0.5*gas,
                                   ring.donor*supply+ring.production*gas-0.5*metals))
        solution = solve_ivp(rhs, (0, t[-1]), initial.ravel(), t_eval=t,
                             method="DOP853", rtol=1e-13, atol=1e-16)
        if not solution.success:
            raise RuntimeError(solution.message)
        _, gas, metals = solution.y.T.reshape(len(t), 3, n).transpose(1, 0, 2)
        _, dgas, dmetals = np.stack([rhs(0, y) for y in solution.y.T]).reshape(
            len(t), 3, n).transpose(1, 0, 2)
        log_z = np.log10(metals/gas)
        log_s = np.log10(gas/2)
        rate_s = dgas/gas/np.log(10)
        rate_z = dmetals/metals/np.log(10)-rate_s
        exact = ring.moments(t)
        numerical = [np.sqrt(ring.cov(log_z, log_z)), ring.cov(log_z, log_s),
                     ring.cov(log_z, rate_z),
                     ring.cov(log_z, rate_s)+ring.cov(rate_z, log_s)]
        assert_allclose(numerical, exact, atol=3e-12, rtol=0)
        assert_allclose(ring.history(t)[3], gas/10, atol=2e-12, rtol=0)
        errors = np.max(np.abs(np.array(numerical)-exact), axis=1)
        print("Direct integration", n, "regions x", len(t), "times. Absolute errors", errors)


def check_limits():
    """Weak variations in stripping, small supply and small initial metal fraction."""
    def elasticity(order, time):
        factorial = 1 if order == 1 else 2
        return time**(order+1)*np.exp(-time)/(factorial*gammainc(order+1, time))

    limits = np.array([brentq(lambda x: elasticity(2, x)+j*elasticity(1, x)-1, .01, 20)
                       for j in range(2)])
    print("Limiting peak times for a mean rate gap of 1/Gyr", limits)
    for scale in (.10, .03, .01, .003):
        ring = Ring(np.array([1-scale, 1+scale]), np.array([.5, .5]),
                    initial=.003*scale, donor=.0015*scale, supply_per_gas=scale)
        times = [brentq(lambda t: ring.moments(t)[j+2], 2., 6.) for j in range(2)]
        print("Limit check", scale, np.array(times))
    assert_allclose(times, limits, atol=.006)


def check_rate_orderings():
    """Integrate the entry-time weights in (2) and (3) on both sides of equality."""
    nodes, weights = np.polynomial.legendre.leggauss(128)
    gaps = np.array([-.4, -.2, 0., .5])[:, None]
    initial, donor, production, supply = .014, .007, .003, .8
    previous = np.zeros(5)
    for time in (20., 50., 100., 200., 400.):
        entry = time*(1+nodes)/2
        additions = supply*time/2*weights*np.exp(-gaps*entry)
        mass = 1+additions.sum(axis=-1)
        metals = initial+production*time+(
            additions*(donor+production*(time-entry))).sum(axis=-1)
        z = metals/mass
        equal = (initial+production*time+supply*time*(donor+production*time/2))/(1+supply*time)
        assert_allclose(z[2], equal, rtol=2e-13)
        assert_allclose(mass[2], 1+supply*time, rtol=2e-13)
        # Each pair has at least one nonpositive gap and two distinct rates.
        i, j = np.array([0, 1, 1, 2, 0]), np.array([1, 2, 3, 3, 3])
        magnitude = np.log10(z[j]/z[i])*np.log10(mass[i]/mass[j])/4
        assert np.all(magnitude>previous)
        previous = magnitude
    assert_allclose(z[:2], donor-production/gaps[:2, 0], rtol=2e-12)
    assert_allclose(z[3]/z[2], 2., rtol=.02)
    print("Equal and slower HI removal. Entry integrals and late-time comparisons passed")


def check_examples():
    check_integration()
    check_limits()
    check_rate_orderings()
    standard = disc_a()
    pair = Ring(np.array([.8, 2.]), np.full(2, .5))
    aligned = simultaneous_ring(2.8)
    print("Coincidence weights", [f"{x:.13f}" for x in aligned.weights])
    sample = [standard, pair, three_rates(), aligned]
    times = [find_peaks(name, ring) for name, ring in zip(
        ("Disc A", "Two sectors", "Three rates", "Coincident"), sample)]
    assert times[0][0]<times[0][1] and times[1][0]<times[1][1] and times[2][0]>times[2][1]
    assert_allclose(times[3], 2.8, atol=2e-11, rtol=0)
    assert_allclose(find_peaks("Disc A 720", disc_a(720), False), times[0], atol=1e-10, rtol=0)
    # When gamma_HI and gamma_H2 increase equally, only the common SFR factor changes.
    shifted = replace(standard, molecular_loss=.8)
    assert_allclose(shifted.moments(times[0]), standard.moments(times[0]), atol=1e-14)
    assert_allclose(shifted.sfr_stats(times[0])[0],
                    np.exp(-.3*times[0])*standard.sfr_stats(times[0])[0])
    print("Mean SFR fractions after the common shift", shifted.sfr_stats(times[0])[0])
    mean_cut = brentq(lambda t: standard.sfr_stats(t)[0]-.25, 1, 10)
    sector_cut = brentq(lambda t: standard.sfr_stats(t)[1]-.25, 1, 10)
    print("Illustrative 25% SFR crossings, first sector and ring mean", sector_cut, mean_cut)
    for t in times[0]:
        z, q, log_mass, _ = standard.history(t)
        metal_term = standard.cov((standard.production-q*(z-standard.donor))/(z*np.log(10)),
                                  log_mass)
        sfr_term = standard.cov(np.log10(z), q/np.log(10))
        print("Disc A covariance derivative contributions", metal_term, sfr_term)
    for t in times[2]:
        z, _, s, _ = sample[2].history(t)
        w = sample[2].weights
        for i, j in ((0, 1), (0, 2), (1, 2)):
            print("Three rates, pair", i+1, j+1, t, w[i]*w[j]*np.log10(z[i]/z[j])**2,
                  w[i]*w[j]*(s[i]-s[j])*np.log10(z[i]/z[j]))
    # The ring in disc B starts with chemical structure. Report a finite-window
    # check, independent of the common-input theorem and of the global guard.
    initial = 0.014*10**(-.06*np.cos(2*np.pi*np.arange(360)/360))
    field = replace(standard, initial=initial, donor=.5*initial)
    t = np.linspace(.01, 10., 1000)
    scatter, covariance, dvar, _ = field.moments(t)
    assert np.all(covariance>0) and np.all(dvar<0)
    t_high = stationary(field, 1, end=10.)[0]
    print("Disc B, sampled decline and positive covariance, max on scan near",
          t_high, field.moments(t_high)[1])
    return sample, times


def figures(directory, samples, times):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import MaxNLocator, PercentFormatter, FormatStrFormatter

    directory.mkdir(exist_ok=True, parents=True)
    ink, sea, rust, grey, grid = "#152f44", "#00766f", "#ad4c1b", "#547186", "#dae5e9"
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 10.4, "text.color": ink,
        "axes.labelcolor": ink, "axes.spines.top": False, "axes.spines.right": False,
        "axes.edgecolor": "#9bb3bc", "axes.linewidth": 0.8, "xtick.color": grey,
        "ytick.color": grey, "axes.titleweight": "bold", "axes.titlecolor": ink,
        "axes.titlesize": 11.4, "mathtext.fontset": "dejavusans",
    })

    def dot(ax, x, y, colour):
        ax.scatter(x, y, s=60, color=colour, edgecolor="white", lw=1.1, zorder=4)

    def style(ax, title, units, xlim):
        ax.set_title(title, loc="left", pad=9)
        ax.set_ylabel(units)
        ax.grid(axis="y", color=grid, lw=0.7)
        ax.set_axisbelow(True)
        ax.set_xlim(xlim)
        ax.yaxis.set_major_locator(MaxNLocator(5))

    def sheet():
        fig = plt.figure(figsize=(9.05, 6.3))
        gs = fig.add_gridspec(2, 2, height_ratios=[1, .95], left=.108, right=.975,
                              bottom=.105, top=.918, hspace=.51, wspace=.35)
        return fig, (fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]),
                     fig.add_subplot(gs[1, :]))

    def top_panels(axes, t, ring, peaks, detail=False):
        scatter, covariance = ring.moments(t)[:2]
        for i, (y, label, units, colour) in enumerate((
                (scatter*1000, "Azimuthal metallicity scatter", r"Scatter ($10^{-3}$ dex)", sea),
                (covariance*1000, "Metallicity–SFR covariance", r"Covariance ($10^{-3}$ dex$^2$)", rust))):
            ax = axes[i]
            style(ax, label, units, (t[0], t[-1]))
            ax.plot(t, y, color=colour, lw=2.5)
            x = peaks[i]
            val = ring.moments(x)[i]*1000
            ax.axvline(x, color=colour, lw=1.05, ls=(0, (3, 3)))
            dot(ax, x, val, colour)
            if detail:
                ax.set_ylim([(7.24, 7.39), (-.490, -.45)][i])
            else:
                ax.set_ylim([(-.4, 20), (-1.0, .02)][i])
            label_x = [.50, .70][i] if detail else .95
            label_y = [.28, .81][i] if detail else [.41, .66][i]
            ax.text(label_x, label_y, f"{x:.3f} Gyr", ha="right",
                    transform=ax.transAxes, color=colour, fontsize=11.3, fontweight="bold")
            ax.set_xlabel("Time since onset (Gyr)", labelpad=3)

    fig, axes = sheet()
    t = np.linspace(0, 8, 481)
    ring = samples[0]
    top_panels(axes, t, ring, times[0])
    ax = axes[2]
    style(ax, "Star formation remaining in the ring", "Fraction of initial SFR", (0, 8))
    mean, low, high = ring.sfr_stats(t)
    ax.fill_between(t, low, high, color="#dcebec", label="Range across sectors")
    ax.plot(t, mean, color=ink, lw=2.25, label="Ring mean")
    ax.plot(t, mean*np.exp(-.3*t), color=grey, lw=1.85, ls=(0, (4, 2)),
            label=r"Both removal rates raised by 0.3 Gyr$^{-1}$")
    ax.set_ylim(0, 1.12)
    ax.set_yticks(np.arange(0, 1.1, .25))
    ax.yaxis.set_major_formatter(PercentFormatter(1))
    for i, colour in enumerate((sea, rust)):
        x = times[0][i]
        val = ring.sfr_stats(x)[0]
        ax.axvline(x, color=colour, lw=1.05, ls=(0, (3, 3)))
        dot(ax, x, val, colour)
        ax.text(x+.095, val+.121, f"{val:.1%}", ha="left", color=colour, weight="bold")
    handles, labels = ax.get_legend_handles_labels()
    ax.legend([handles[i] for i in (1, 0, 2)], [labels[i] for i in (1, 0, 2)],
              loc="upper right", frameon=False, fontsize=9.6)
    ax.set_xlabel("Time since onset (Gyr)", labelpad=4)
    fig.savefig(directory/"disc_a_timing.png", dpi=230, facecolor="white")
    plt.close(fig)

    fig, axes = sheet()
    ring = samples[2]
    t = np.linspace(2.4, 6.5, 501)
    top_panels(axes, t, ring, times[2], True)
    axes[0].yaxis.set_major_formatter(FormatStrFormatter("%.2f"))
    axes[1].set_yticks([-.49, -.48, -.47, -.46, -.45])
    axes[1].yaxis.set_major_formatter(FormatStrFormatter("%.2f"))
    ax = axes[2]
    style(ax, "Share from the two largest sectors", "Share of total", (t[0], t[-1]))
    z, _, s, _ = ring.history(t)
    variance, covariance = ring.moments(t)[:2]
    log_ratio = np.log10(z[:, 2]/z[:, 1])
    weight = ring.weights[1]*ring.weights[2]
    ax.plot(t, weight*log_ratio**2/variance**2, color=sea, label="Metallicity variance", lw=2.5)
    ax.plot(t, weight*log_ratio*(s[:, 2]-s[:, 1])/covariance, color=rust,
            label="Metallicity–SFR covariance", lw=2.5, ls=(0, (4, 2)))
    for x, colour in zip(times[2], (sea, rust)):
        ax.axvline(x, ymin=.18, color=colour, lw=1.05, ls=(0, (3, 3)))
    ax.set_ylim(0, 1)
    ax.set_yticks(np.arange(0, 1.1, .25))
    ax.yaxis.set_major_formatter(PercentFormatter(1))
    ax.set_xlabel("Time since onset (Gyr)", labelpad=4)
    ax.legend(loc="lower center", ncol=2, frameon=False, fontsize=10)
    fig.savefig(directory/"three_rates.png", dpi=230, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--figures", type=Path)
    args = parser.parse_args()
    samples, times = check_examples()
    if args.figures:
        figures(args.figures, samples, times)
