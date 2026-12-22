"""H I stripping, young stars, HOLMES and the lifetime of chemical signatures.

Run in the ICRAR environment. The sibling timing script supplies the synthetic
4 kpc ring. --figures DIRECTORY reproduces the illustrations. All cuts use
model expectation values with assigned errors. No observed FITS data are read.
"""
from dataclasses import dataclass, replace
from pathlib import Path
import argparse
import sys

import numpy as np
from numpy.testing import assert_allclose
from scipy.optimize import brentq
from scipy.special import lambertw, hyp1f1
from scipy.integrate import solve_ivp

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"20261222_metallicity_peaks"))
from verify_peaks import disc_a, stationary

# Gyr, Msun/yr/kpc^2. Fluxes per 0.2 arcsec spaxel in 1e-20 erg/s/cm^2.
# Face-on and dust-free model mean. Use the October 4 illustrative spectra.
C_ALPHA = 4.98e-42
EPSILON_ALPHA = 1.3721e-12
HOLMES_PHOTONS = 7e40
HOLMES_EQUIVALENT = C_ALPHA*EPSILON_ALPHA*HOLMES_PHOTONS
SFR_INITIAL = 10*1e6/(2e9)
PIXEL_ANGLE = 0.2*np.pi/(180*3600)
KPC_CM = 3.0856775814913673e21
FLUX_SCALE = SFR_INITIAL/C_ALPHA*PIXEL_ANGLE**2/(4*np.pi*KPC_CM**2)*1e20
YOUNG = 10.**np.array([-1., -1.2, -.5])
HOLMES = 10.**np.array([.25, .20, .50])
GATES = ("Ha", "Hb", "NII", "SII6716", "SII6731", "OIII")
WAVE = np.array([.6562, .4861, .6583, .6716, .6730, .5006])
K = np.where(WAVE < .63, 2.659*(-2.156+1.509/WAVE-.198/WAVE**2+.011/WAVE**3),
             2.659*(-1.857+1.040/WAVE))+4.05
# Coefficient, pole, intercept, index in the ratio vector.
BOUNDARIES = ((.61, .05, 1.30, 0), (.61, .47, 1.19, 0), (.72, .32, 1.30, 1))


@dataclass(frozen=True)
class Emission:
    old: float = 4e8              # old stellar mass surface density, Msun/kpc^2
    old_ew: float = 1.0           # observed HOLMES Ha / total continuum, Angstrom
    error: float = 2.0            # independent raw flux error per line
    doublet: float = 1.4          # 6716/6731 for both components
    floor: float = 20.            # individual line threshold in native units

    @property
    def old_ratio(self):
        return self.old*HOLMES_EQUIVALENT/SFR_INITIAL

    def weights(self, fraction):
        return self.old_ratio/(np.asarray(fraction)+self.old_ratio)

    def coefficients(self, ratios):
        n2, s2, o3 = ratios
        return np.array([1., 1/2.86, n2, s2*self.doublet/(1+self.doublet),
                         s2/(1+self.doublet), o3/2.86])

    def flux(self, fraction):
        return FLUX_SCALE*(np.asarray(fraction)[..., None]*self.coefficients(YOUNG)
                           +self.old_ratio*self.coefficients(HOLMES))

    def ew(self, fraction):
        return self.old_ew/self.weights(fraction)

    def flux_limits(self):
        return np.maximum(0., (max(self.floor, 3*self.error)/FLUX_SCALE
                              -self.old_ratio*self.coefficients(HOLMES))/self.coefficients(YOUNG))

    def bpt_points(self, fraction):
        """Corrected ratios with marginal errors following further/SFR+Z.py.

        Use E(B-V)=0 at the model mean, retaining the formal decrement error.
        """
        flux = self.flux(fraction)
        err_ebv = (2.5/((K[1]-K[0])*np.log(10))*self.error
                   *np.hypot(1/flux[..., 0], 1/flux[..., 1]))
        err = np.hypot(self.error, flux*.4*np.log(10)*K*err_ebv[..., None])
        numerator = np.stack((flux[..., 2], flux[..., 3]+flux[..., 4], flux[..., 5]), -1)
        numerr = np.stack((err[..., 2], np.hypot(err[..., 3], err[..., 4]), err[..., 5]), -1)
        denom = flux[..., [0, 0, 1]]
        denerr = err[..., [0, 0, 1]]
        return np.log10(numerator/denom), np.hypot(numerr/numerator, denerr/denom)/np.log(10)

    def margins(self, fraction, mode="strict"):
        """Negative inside the joint HII region. Test displaced axes separately.

        Strict applies the NII and SII cuts to centres and error bars.
        Class2 allows the displaced NII points to enter Composite but not AGN.
        Central tests only the central points.
        """
        logs, err = self.bpt_points(fraction)
        values = []
        for i, boundary in enumerate(BOUNDARIES):
            x = boundary[-1]
            values.append(bpt_margin(logs[..., x], logs[..., 2], boundary))
            if mode == "central" or (mode == "class2" and i == 0):
                continue
            values.append(bpt_margin(logs[..., x]+err[..., x], logs[..., 2], boundary))
            values.append(bpt_margin(logs[..., x], logs[..., 2]+err[..., 2], boundary))
        return np.maximum.reduce(values)

    def limits(self, mode="strict"):
        """Conservative six-detection experiment with a fixed continuum."""
        flux = self.flux_limits()
        bpt = brentq(lambda f: self.margins(f, mode), 0., 1e4, xtol=1.e-14)
        ew = max(0., self.old_ratio*(6/self.old_ew-1))
        return dict(zip(GATES, flux), BPT=bpt, EW=ew)


def bpt_margin(x, y, boundary):
    coefficient, pole, intercept, _ = boundary
    return y-intercept+coefficient/np.maximum(pole-x, 1.e-12)


def mixed_ratios(weight):
    return YOUNG+(HOLMES-YOUNG)*np.asarray(weight)[..., None]


def bpt_root(boundary):
    def residual(w):
        logs = np.log10(mixed_ratios(w))
        return bpt_margin(logs[boundary[-1]], logs[2], boundary)
    return brentq(residual, 0., 1., xtol=1.e-14)


def mixing_shift(weight):
    """M13 proxy offset relative to the fixed young template, in dex."""
    ratios = mixed_ratios(weight)
    return -.214*np.log10((ratios[..., 2]/ratios[..., 0])/(YOUNG[2]/YOUNG[0]))


def fraction_history(time, atomic_loss, molecular_loss, supply_per_gas):
    """Exact solution. Factor out the slower exponential for stability."""
    time = np.asarray(time)
    return (np.exp(-molecular_loss*time)+supply_per_gas*time
            *np.exp(-np.minimum(atomic_loss, molecular_loss)*time)
            *hyp1f1(1, 2, -np.abs(atomic_loss-molecular_loss)*time))


def sfr_peak(atomic_loss, molecular_loss, supply_per_gas):
    if supply_per_gas <= molecular_loss:
        return 0.
    gap = atomic_loss-molecular_loss
    if gap == 0:
        return 1/molecular_loss-1/supply_per_gas
    return np.log1p(gap*(supply_per_gas-molecular_loss)
                    /(molecular_loss*(gap+supply_per_gas)))/gap


def visibility_window(limit, atomic_loss, molecular_loss, supply_per_gas):
    """Boundary times. A tangency has duration zero. None means empty."""
    if limit <= 0:
        return 0., np.inf
    peak = sfr_peak(atomic_loss, molecular_loss, supply_per_gas)
    def residual(t):
        return fraction_history(t, atomic_loss, molecular_loss, supply_per_gas)-limit
    if residual(peak) < 0:
        return None
    start = 0. if limit <= 1 else brentq(residual, 0., peak)
    hi = peak+1/min(atomic_loss, molecular_loss)
    while residual(hi) > 0:
        hi = 2*hi
    return start, brentq(residual, peak, hi)


def ring_exits(ring, limit):
    """Fading crossings for the Disc A examples starting inside the selection."""
    if limit<=0:
        return np.full_like(ring.gap, np.inf)
    assert limit < 1.
    left, right = np.zeros(len(ring.gap)), np.full(len(ring.gap), 50.)
    for _ in range(55):
        mid = (left+right)/2
        passed = (fraction_history(mid, ring.gap+ring.molecular_loss,
                                   ring.molecular_loss, ring.supply_per_gas)>limit)
        left, right = np.where(passed, mid, left), np.where(passed, right, mid)
    assert_allclose(fraction_history(right, ring.gap+ring.molecular_loss,
                                     ring.molecular_loss, ring.supply_per_gas), limit, atol=1e-13)
    return (left+right)/2


def expected_precision(ring, time, z_error=.020, sfr_error=.040, error_covariance=0.0):
    """Conditional S/N of noise-corrected population moments for N equal apertures.

    Assumes unbiased log estimates with common bivariate Gaussian errors, independent
    between apertures. This precision model is separate from the line selection.
    """
    assert_allclose(ring.weights, 1/len(ring.gap))
    n = len(ring.gap)
    z, _, s, _ = ring.history(time)
    x = np.log10(z)
    vx, vs, c = ring.cov(x, x), ring.cov(s, s), ring.cov(x, s)
    noise_v = 4*vx*z_error**2/n+2*(n-1)*z_error**4/n**2
    noise_c = ((z_error**2*vs+sfr_error**2*vx+2*error_covariance*c)/n
               +(n-1)*(z_error**2*sfr_error**2+error_covariance**2)/n**2)
    return np.stack([vx/np.sqrt(noise_v), -c/np.sqrt(noise_c)])


def precision_windows(end):
    small = disc_a(36)
    windows = []
    grid = np.linspace(0, end, 2001)
    for j, values in enumerate(expected_precision(small, grid)):
        crossing = np.flatnonzero(np.diff((values >= 2.).astype(int)))
        assert len(crossing) == 1 and values[-1] > 2.
        i = crossing[0]
        enter = brentq(lambda t: expected_precision(small, t)[j]-2., grid[i], grid[i+1])
        windows.append((enter, end, end-enter))
    return np.array(windows)


def retained_moments(ring, model, times, limit):
    """True maps, same truths after selection, and alternative mixed observables.

    All means are weighted population means. At least two independent directions
    and two different stripping rates are needed to interpret any contrast here.
    """
    z, _, mass, fraction = ring.history(times)
    kept = fraction>limit
    weight = kept*ring.weights
    support = weight.sum(axis=-1)
    valid = ((np.max(np.where(kept, ring.gap, -np.inf), axis=-1) -
              np.min(np.where(kept, ring.gap, np.inf), axis=-1))>1e-11)
    normalized = weight/np.where(support>0, support, 1)[..., None]

    def residual(a):
        return a-(normalized*a).sum(axis=-1, keepdims=True)

    def moment(x, y):
        return np.where(valid, (normalized*residual(x)*residual(y)).sum(axis=-1), np.nan)

    log_z = np.log10(z)
    ha = np.log10(fraction+model.old_ratio)
    proxy = mixing_shift(model.weights(fraction))
    return np.stack([support, np.sqrt(moment(log_z, log_z)), moment(log_z, mass),
                     moment(log_z, ha), np.sqrt(moment(proxy, proxy)), moment(proxy, ha)])


def total_ha_derivative(ring, model, t):
    """Full-ring covariance of true log Z with log SFR inferred from total Ha."""
    z, q, _, fraction = ring.history(t)
    rate = (ring.production-q*(z-ring.donor))/(np.log(10)*z)
    ha = np.log10(fraction+model.old_ratio)
    ha_rate = (1-model.weights(fraction))*(q-ring.molecular_loss)/np.log(10)
    return ring.cov(rate, ha)+ring.cov(np.log10(z), ha_rate)


def check_histories():
    """Check both sides of rate equality, early rise, late loss and no supply."""
    grid = np.linspace(0, 12, 241)
    errors = []
    for atomic, molecular in ((.2,.7), (.5,.5), (.5+1e-11,.5), (1.3,.5), (2.5,.5)):
        for initial_supply in (0., .1, molecular, .8, 2.):
            def rhs(_, state):
                return (-atomic*state[0], state[0]-molecular*state[1])
            trial = solve_ivp(rhs, (0, 12), (initial_supply, 1.), t_eval=grid,
                              method="DOP853", rtol=1e-13, atol=1e-15)
            assert trial.success
            history = fraction_history(grid, atomic, molecular, initial_supply)
            assert_allclose(trial.y[1], history, atol=2e-12, rtol=0)
            errors.append(np.max(abs(trial.y[1]-history)))
            peak = sfr_peak(atomic, molecular, initial_supply)
            height = fraction_history(peak, atomic, molecular, initial_supply)
            assert np.all(history<=height+1e-12)
            for level in (0., .3, 1., 1.05, 2.1, 10.):
                window = visibility_window(level, atomic, molecular, initial_supply)
                if window is None:
                    assert height < level
                elif level > 0:
                    on, off = window
                    assert on<=peak<=off
                    assert_allclose(fraction_history(off, atomic, molecular, initial_supply),
                                    level, atol=1e-11)
                    if on>0:
                        assert_allclose(fraction_history(on, atomic, molecular, initial_supply),
                                        level, atol=1e-11)
    delayed = visibility_window(1.05, .5, .5, .8)
    argument = -(.5/.8)*1.05*np.exp(-.5/.8)
    analytic = [-lambertw(argument, branch).real/.5-1/.8 for branch in (0, -1)]
    assert_allclose(analytic, delayed, rtol=0, atol=1e-11)
    print("25 histories x 241 epochs. Max |SFR fraction difference|", max(errors))
    print("Equal-rate delayed entry and exit", delayed)


def check_measurement_errors():
    """Monte Carlo verification only of the separate Gaussian error calculation."""
    rng = np.random.default_rng(20261222)
    ring = disc_a(36)
    n = len(ring.weights)
    z, _, s, _ = ring.history(3.)
    x = np.log10(z)
    truth = np.array([ring.cov(x, x), ring.cov(x, s)])
    for rho in (0., -.4):
        cross = rho*.02*.04
        expected = np.abs(truth)/expected_precision(ring, 3., error_covariance=cross)
        stats = []
        for _ in range(12):
            dx, dy = rng.standard_normal(size=(2, 10000, n))
            xx = x+.02*dx
            yy = s+.04*(rho*dx+np.sqrt(1-rho*rho)*dy)
            stats.append(np.column_stack([ring.cov(xx, xx)-(1-1/n)*.02**2,
                                          ring.cov(xx, yy)-(1-1/n)*cross]))
        measured = np.vstack(stats)
        assert_allclose(measured.mean(axis=0), truth, rtol=.012)
        assert_allclose(measured.std(axis=0), expected, rtol=.012)
        print("120000 trials, rho",rho,"SD / predicted SD",measured.std(0)/expected)


def old_bounds(ring, peaks):
    """Old-column intervals permitting complete coverage at each of the two peaks."""
    results = []
    for t in peaks:
        low_sfr = float(ring.history(t)[3].min())
        def residual(mass):
            return max(Emission(old=mass).limits().values())-low_sfr
        roots = [brentq(residual, a, b) for a,b in ((1.e8, 3.3e8), (3.3e8, 1.e9))]
        results.append(roots)
    return np.array(results)


def run():
    check_histories()
    check_measurement_errors()
    ring = disc_a()
    model = Emission()
    peaks = np.array([stationary(ring, j)[0] for j in (0,1)])
    print("True peak times",peaks)
    roots = np.array([bpt_root(b) for b in BOUNDARIES])
    print("BPT crossing fractions", roots)
    crit = roots.min()
    print("Specific threshold", HOLMES_EQUIVALENT*(1-crit)/crit)
    print("Initial young Ha, old ratio, initial EW", FLUX_SCALE, model.old_ratio, model.ew(1.))
    print("M13 shift and Ha excess at central BPT crossing",
          mixing_shift(crit),-np.log10(1-crit))
    limits = model.limits()
    threshold = max(limits.values())
    print("SFR limits", limits)
    print("Critical HOLMES fraction, EW, O3N2 shift", model.weights(threshold),
          model.ew(threshold), mixing_shift(model.weights(threshold)))
    print("At cut, BPT xy and errors",model.bpt_points(threshold))
    print("At cut, raw fluxes", model.flux(threshold))
    class2 = max(model.limits("class2").values())
    levels = (limits["Hb"], max(model.flux_limits()), model.limits("central")["BPT"],
              limits["EW"], class2, threshold)
    for label, limit in zip(("Balmer", "6 lines", "Central BPT", "EW", "class2 + 6 lines",
                              "strict + 6 lines"), levels):
        exits = ring_exits(ring, limit)
        print(label, limit,"exits at percentiles 0,50,100",np.quantile(exits,[0,.5,1]),
              "count at peaks",np.sum(exits[:,None]>peaks, axis=0))
    first, last = exits.min(), exits.max()
    lower_bound = np.log(1/threshold)/ring.molecular_loss
    upper_bound = np.log((1+ring.supply_per_gas/ring.gap)/threshold)/ring.molecular_loss
    assert np.all((exits >= lower_bound) & (exits <= upper_bound))
    initial_weight = model.weights(1.)
    limiting_weight = model.weights(threshold)
    assert_allclose(initial_weight/(1-initial_weight)*(1-limiting_weight)/limiting_weight,
                    threshold, rtol=1e-13)
    print("Exit lower bound, first and last upper bounds", lower_bound,
          upper_bound.min(), upper_bound.max())
    print("Min SFR fraction at each intrinsic extremum", ring.history(peaks)[3].min(axis=1))
    onsets = precision_windows(first)
    print("36 equal apertures, expected S/N >= 2, full coverage",onsets)
    apertures = disc_a(36)
    variance_factor = (8+np.sqrt(64+8*(len(apertures.weights)-1)))/len(apertures.weights)
    limit_error = apertures.moments(peaks[0])[0]/np.sqrt(variance_factor)
    assert_allclose(expected_precision(apertures, peaks[0], z_error=limit_error)[0],
                    2., atol=1e-12, rtol=0.)
    assert_allclose(apertures.moments(onsets[0,0])[0], .02*np.sqrt(variance_factor),
                    atol=1e-12, rtol=0.)
    print("Min scatter and max per-aperture log Z error (dex)",
          .02*np.sqrt(variance_factor), limit_error)
    proxy_peak = brentq(lambda t: total_ha_derivative(ring,model,t), 1.,first)
    print("Total Ha proxy covariance minimum with full coverage", proxy_peak)
    sample_times = np.array([peaks[0],proxy_peak,first-1e-9,peaks[1],last+1e-8])
    print("t, coverage, selected SD, selected covariance, total Ha covariance, "
          "mixing-only SD and covariance")
    print(np.column_stack([sample_times,retained_moments(ring,model,sample_times,threshold).T]))
    print("Full truths at extrema",ring.moments(peaks)[:2])
    print("Old density bounds at the intrinsic peaks",old_bounds(ring, peaks))
    cross = brentq(lambda m: Emission(old=m).flux_limits()[4]-Emission(old=m).limits()["BPT"],
                   1e8, 5e8)
    print("SII / strict BPT intersection",cross,Emission(old=cross).limits()["BPT"])
    for old in (1e8, 3e8, 3.5e8, 4e8, 5e8, 8e8, 1e9):
        obs = Emission(old=old)
        tests = obs.limits()
        lim = max(tests.values())
        ex = ring_exits(ring,lim)
        print("old",old, max(tests,key=tests.get),round(lim,6), "first, last",
              ex.min(),ex.max(), "coverage",(ex[:,None]>peaks).mean(0))
        # Direct cuts with all four axis displacements, both SII lines, EW, M13 domain.
        frac = np.linspace(.001,1.2,5001)
        raw = obs.flux(frac)
        logs, err = obs.bpt_points(frac)
        ok = (raw>=max(obs.floor, 3*obs.error)).all(axis=1)&(obs.ew(frac)>6)
        assert np.all((logs[:,2]-logs[:,0]>=-1.1)&(logs[:,2]-logs[:,0]<=1.7))
        for coeff,pole,intercept,i in BOUNDARIES:
            for xx,yy in ((0,0),(-1,0),(1,0),(0,-1),(0,1)):
                x = logs[:,i]+xx*err[:,i]
                y = logs[:,2]+yy*err[:,2]
                ok &= (x<pole)&(y<intercept+coeff/(x-pole))
        assert np.array_equal(ok,frac>lim)
    assert_allclose(ring.history(exits[0])[3][0], threshold, atol=1e-12)
    # The analytic gas calculation and the independent fraction integral must agree.
    t = np.linspace(0., 10., 301)
    assert_allclose(ring.history(t)[3], fraction_history(
        t[:,None], ring.gap+ring.molecular_loss, ring.molecular_loss, ring.supply_per_gas),
        atol=2e-13, rtol=0)
    check_t = np.linspace(.01, first, 800)
    assert np.all(total_ha_derivative(ring,model,check_t[check_t<proxy_peak])<0)
    assert np.all(total_ha_derivative(ring,model,check_t[check_t>proxy_peak])>0)
    full_sample = np.linspace(.01, last-.01, 800)
    stat = retained_moments(ring,model,full_sample,threshold)
    assert np.all((stat[2]<0)&(stat[3]>=stat[2])&(stat[3]<=(1-crit)*stat[2]))
    assert np.isnan(retained_moments(ring,model,last+1.,threshold)[1:]).all()
    fine = disc_a(720)
    assert_allclose(np.array([ring_exits(fine,threshold).min(),ring_exits(fine,threshold).max()]),
                    [first, last], atol=1e-11)
    print("Coverage at 720 directions",retained_moments(fine,model,peaks,threshold)[0])
    print("All checks passed")
    return ring, model, peaks, threshold, onsets, proxy_peak


def draw_figures(directory, ring, model, peaks, threshold, onsets, proxy_peak):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import PercentFormatter, MaxNLocator

    directory.mkdir(exist_ok=True, parents=True)
    ink, sea, rust, grey, grid, gold = "#152f44","#00766f","#ad4c1b","#567185","#d9e5e9","#b48732"
    plt.rcParams.update({"font.family":"DejaVu Sans", "font.size":10.4,
                         "axes.spines.right":False, "axes.spines.top":False, "text.color":ink,
                         "axes.edgecolor":"#a4bbc3", "axes.labelcolor":ink,
                         "xtick.color":grey, "ytick.color":grey, "axes.titlecolor":ink,
                         "axes.titlesize":11.6, "axes.titleweight":"bold", "legend.fontsize":9.5})
    def style(ax, title, ylabel, xlim):
        ax.set_title(title, loc="left", pad=10)
        ax.set_ylabel(ylabel)
        ax.set_xlim(xlim)
        ax.grid(axis="y", color=grid, lw=.65)
        ax.set_axisbelow(True)
        ax.yaxis.set_major_locator(MaxNLocator(5))

    def save(fig, name):
        fig.savefig(directory/(name+".png"), dpi=225, facecolor="white")
        plt.close(fig)

    exits = ring_exits(ring,threshold)
    first,last = np.min(exits), np.max(exits)
    balmer = ring_exits(ring, model.flux_limits()[:2].max())
    bpt = ring_exits(ring, model.limits("central")["BPT"])
    t = np.linspace(0,8.5,1401)
    fig,(ax,lower) = plt.subplots(2,1,figsize=(9.2,5.6),sharex=True,
                                  gridspec_kw={"height_ratios":[1.35,1]})
    fig.subplots_adjust(left=.158,right=.973,top=.91,bottom=.118,hspace=.46)
    style(ax,"Which parts of the ring still qualify?", "Ring area",(0,8.5))
    ax.set_ylim(-.03,1.13)
    ax.set_yticks(np.linspace(0,1,5))
    ax.yaxis.set_major_formatter(PercentFormatter(1))
    ax.axvspan(first,last,color="#f6e8da")
    for end,colour,ls,name in [(balmer,ink,"-","Balmer detections"),
                                (bpt,gold,"--","Central BPT only"),
                                (exits,sea,"-","Full selection")]:
        fraction = np.mean(t[:,None]<end,axis=1)
        ax.plot(t,fraction,lw=2.5,color=colour,ls=ls,label=name)
    ax.legend(loc="lower left",frameon=False)
    ax.text(5.93,.53,"Balmer lines detected\noutside the H II selection",
            ha="center",color=grey,fontsize=9.7)
    lower.set_title("How long is the complete ring measurable?", loc="left",pad=10)
    lower.set_yticks([2,1,0],["Full selection", "Scatter", "Covariance"])
    lower.set_ylim(-.55,2.56)
    for idx, (left,right,color) in enumerate([(0.,first,ink),(onsets[0,0],first,sea),
                                                (onsets[1,0],first,rust)]):
        lower.barh(2-idx,width=right-left,left=left,color=color,height=.48)
        lower.text(right+.27,2-idx,f"{left:.3f} – {right:.3f} Gyr   ({right-left:.3f} Gyr)",
                   va="center",weight="bold",color=color,fontsize=10.2)
    lower.axvline(first,color=grey,lw=1,ls=":")
    lower.spines["left"].set_visible(False)
    lower.tick_params(axis="y", length=0,pad=9)
    lower.set_xlabel("Time since onset (Gyr)",labelpad=5)
    save(fig,"visibility_windows")

    t=np.linspace(0,6,1201)
    intrinsic=ring.moments(t)
    selected=retained_moments(ring,model,t,threshold)
    fig,axes=plt.subplots(1,2,figsize=(9.2,4.18))
    fig.subplots_adjust(left=.096,right=.975,top=.765,bottom=.175,wspace=.337)
    for i,ax in enumerate(axes):
        style(ax,["Azimuthal metallicity scatter","Metallicity–SFR covariance"][i],
              [r"Scatter ($10^{-3}$ dex)",r"Covariance ($10^{-3}$ dex$^2$)"][i], (0,6))
        ax.axvspan(first,last,color="#f6e8da")
        ax.axvspan(last,6,color="#edf1f4")
        ax.plot(t,1000*intrinsic[i],color=ink,lw=2.35,label="Complete ring")
        ax.plot(t,1000*selected[i+1],color=sea,lw=2.25,ls="--",label="Selected area")
        ax.set_xlabel("Time since onset (Gyr)")
        ax.set_ylim([(-.5,20),(-1.02,.03)][i])
        ax.scatter(peaks[i],ring.moments(peaks[i])[i]*1000,s=58,c=ink,
                   edgecolors="white",lw=1.1,zorder=5)
        ax.set_xticks(np.arange(7))
    axes[1].plot(t,1000*selected[3],color=rust,lw=2.1,ls="-.",
                 label=r"Selected area with total H$\alpha$ as SFR tracer")
    axes[1].scatter(proxy_peak,1000*retained_moments(ring,model,proxy_peak,threshold)[3],
                    s=58,c=rust,edgecolors="white",lw=1.1,zorder=5)
    axes[0].text(5.28,7,"No H II\nsample",ha="center",color=grey,fontsize=9.4)
    axes[1].text(5.27,-.44,"No H II\nsample",ha="center",color=grey,fontsize=9.4)
    fig.legend(*axes[1].get_legend_handles_labels(),loc="upper center",ncol=3,
               frameon=False,handlelength=3,bbox_to_anchor=(.53,1.0),columnspacing=1.5)
    save(fig,"selected_moments")

    masses = np.unique(np.r_[np.linspace(1e8,1e9,251),3.29979996267e8])
    cuts = [replace(model,old=m).limits() for m in masses]
    limit = np.array([max(d.values()) for d in cuts])
    first_loss = np.array([visibility_window(level, 2.5, .5, .8)[1] for level in limit])
    bounds = old_bounds(ring, peaks)/1e8
    fig, (ax,lower)=plt.subplots(2,1,sharex=True,figsize=(9.2,5.95))
    fig.subplots_adjust(left=.111,right=.974,top=.915,bottom=.119,hspace=.365)
    style(ax,"Minimum fraction of initial SFR required", "SFR fraction",(1,10))
    for y,colour,ls,label in [
           ([max(d[k] for k in GATES) for d in cuts],gold,"--","Six line detections"),
           ([d["BPT"] for d in cuts],rust,"-.","BPT with errors"),
           ([d["EW"] for d in cuts],sea,":",r"EW(H$\alpha$)"),
           (limit,ink,"-","Joint requirement")]:
        ax.plot(masses/1e8, y, color=colour,lw=2.1 if colour!=ink else 2.9,ls=ls,label=label)
    ax.yaxis.set_major_formatter(PercentFormatter(1))
    ax.set_ylim(0,.80)
    ax.legend(loc="upper right",frameon=False,ncol=2)
    style(lower,"Time until the first sector leaves the sample","Time (Gyr)",(1,10))
    lower.axvspan(*bounds[0],color="#e6f4f1")
    lower.axvspan(*bounds[1],color="#b6dbd6")
    lower.plot(masses/1e8, first_loss,color=ink,lw=2.8)
    lower.set_ylim(1,4.85)
    for threshold_time,colour,label in zip(peaks,[sea,rust],["Scatter maximum","Covariance minimum"]):
        lower.axhline(threshold_time,color=colour,lw=1.5,ls="--")
        lower.text(9.86,threshold_time+.11,label,color=colour,ha="right",va="bottom",fontsize=10)
    lower.set_xlabel(r"Old stellar mass surface density ($10^8\,M_\odot\,\mathrm{kpc}^{-2}$)")
    lower.set_xticks(np.arange(1,11))
    save(fig,"old_stellar_column")


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--figures",type=Path)
    args=parser.parse_args()
    results=run()
    if args.figures:
        draw_figures(args.figures,*results)
