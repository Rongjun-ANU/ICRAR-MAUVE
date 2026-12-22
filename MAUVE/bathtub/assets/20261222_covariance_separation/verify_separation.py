"""Separate chemical and excitation terms in the log Z vs log SFR covariance.

Synthetic experiments only. The three spectra use deliberately specified
metallicity responses, not empirical MAUVE calibrations. Run with ICRAR Python.
The sibling visibility script provides the emission scale and selection tests.
"""
from pathlib import Path
from dataclasses import dataclass
import argparse
import sys

import numpy as np
from numpy.testing import assert_allclose
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.special import hyp1f1

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"20261222_chemical_visibility"))
from verify_visibility import (C_ALPHA, Emission, FLUX_SCALE, HOLMES, HOLMES_EQUIVALENT,
                               SFR_INITIAL, YOUNG, disc_a)

# Line order N2, S2, O3. At the reference composition, the October notebook's
# young template is interpreted as compact H II light for the synthetic test.
Z_REF = .014
OLD = 4.e8
LEAK_CONTRAST = np.array([1.8, 4., 1.2])
OLD_CONTRAST = HOLMES/YOUNG
SLOPE = 1/(2*.214)
POWERS = np.array([SLOPE, SLOPE, -SLOPE])
ANGLES = np.arange(360)*np.pi/180
STRIPPING = 1.4+.6*np.cos(ANGLES)
M13_REF = 8.533-.214*np.log10(YOUNG[2]/YOUNG[0])


def gas_history(time, strip=STRIPPING, initial=Z_REF, donor=.007, supply=.8,
                initial_sfr=SFR_INITIAL, molecular_loss=.5, conversion_rate=.5,
                production=.003):
    """Gyr, dimensionless metal fractions, SFR in Msun/yr/kpc^2.

    Integrate both age moments of the declining supply. Time is a scalar or 1D
    sequence, with angular coordinates on the other axis. The closed form also
    covers equal removal rates, zero supply and a reversed rate ordering.
    """
    t = np.asarray(time)[..., None]
    gap = conversion_rate+np.asarray(strip)-molecular_loss
    added = supply*t*hyp1f1(1, 2, -gap*t)
    entry_moment = supply*t**2/2*hyp1f1(2, 3, -gap*t)
    sfr = initial_sfr*np.exp(-molecular_loss*t)*(1+added)
    abundance = (initial+donor*added+production*(t*(1+added)-entry_moment))/(1+added)
    return abundance, sfr


def covariance(first, second, weights=None):
    """Population covariance with a fixed set of weights for both maps."""
    first, second = np.broadcast_arrays(first, second)
    if weights is None:
        weights = np.ones_like(first)
    weights = np.broadcast_to(weights, first.shape)
    denom = weights.sum(-1, keepdims=True)
    if np.any(denom <= 0) or np.any(weights < 0):
        raise ValueError("Require positive support and nonnegative weights")
    normalized = weights/denom

    def centered(value):
        return value-(value*normalized).sum(-1, keepdims=True)
    return (normalized*centered(first)*centered(second)).sum(-1)


def m13(ratios):
    return 8.533-.214*np.log10(ratios[..., 2]/ratios[..., 0])


def factor(old_fraction, leaked_fraction):
    return (1+np.asarray(old_fraction)[..., None]*(OLD_CONTRAST-1)
            +np.asarray(leaked_fraction)[..., None]*(LEAK_CONTRAST-1))


def mixing_bias(old_fraction, leaked_fraction):
    transfer = factor(old_fraction, leaked_fraction)
    return .214*np.log10(transfer[..., 0]/transfer[..., 2])


@dataclass
class Spectrum:
    ratios: np.ndarray
    total_ha: np.ndarray     # intrinsic luminosity per kpc^2
    old_fraction: np.ndarray
    leaked_fraction: np.ndarray  # fraction of total, not of young, Balmer light

    @property
    def apparent(self):
        return m13(self.ratios)

    @property
    def inferred_sfr(self):
        return self.total_ha*C_ALPHA


def observe(z, sfr, leak=0., old=OLD, powers=POWERS):
    """Mix component luminosities explicitly before division, given true maps."""
    z, sfr, leak, old = np.broadcast_arrays(z, sfr, leak, old)
    young_ha = sfr/C_ALPHA
    old_ha = np.asarray(old)*HOLMES_EQUIVALENT/C_ALPHA
    total = young_ha+old_ha
    leaked_ha = young_ha*leak
    compact_ha = young_ha-leaked_ha
    response = (np.asarray(z)[..., None]/Z_REF)**powers
    compact = YOUNG*response
    leaked = LEAK_CONTRAST*YOUNG*response
    evolved = HOLMES*response
    numerator = (compact_ha[..., None]*compact+leaked_ha[..., None]*leaked
                 +old_ha[..., None]*evolved)
    return Spectrum(numerator/total[..., None], total, old_ha/total, leaked_ha/total)


def recover(ratios, total_ha, old=None):
    """Invert noiseless synthetic spectra with or without the old mass anchor.

    Eliminate abundance with S2/N2, giving the total leaked fraction as an
    affine function of the HOLMES fraction. With no external old mass, solve
    the N2 times O3 equation exactly by the unique feasible quadratic root.
    """
    n2, s2, o3 = np.moveaxis(ratios/YOUNG, -1, 0)
    relative = s2/n2
    n_old, s_old, o_old = OLD_CONTRAST-1
    n_leak, s_leak, o_leak = LEAK_CONTRAST-1
    denom = s_leak-relative*n_leak
    if np.any(np.abs(denom)<1e-12):
        raise ValueError("S2/N2 is insensitive to leakage here")
    intercept = (relative-1)/denom
    slope = (relative*n_old-s_old)/denom
    if old is None:
        n_base, n_grad = 1+n_leak*intercept, n_old+n_leak*slope
        o_base, o_grad = 1+o_leak*intercept, o_old+o_leak*slope
        quadratic = n_grad*o_grad
        linear = n_base*o_grad+o_base*n_grad
        constant = n_base*o_base-n2*o3
        discriminant = linear**2-4*quadratic*constant
        if np.any(discriminant < 0) or np.any(np.minimum(n_grad, o_grad)<=0):
            raise ValueError("No regular solution on the specified branch")
        weight = -2*constant/(linear+np.sqrt(discriminant))
    else:
        weight = old*HOLMES_EQUIVALENT/(total_ha*C_ALPHA)
    leaked = intercept+slope*weight
    if np.any((weight < -1e-10) | (leaked < -1e-10) | (weight+leaked > 1+1e-10)
              | (weight >= 1)):
        raise ValueError("Unphysical light fractions or zero young luminosity")
    z = Z_REF*(n2/(1+n_old*weight+n_leak*leaked))**(1/SLOPE)
    sfr = C_ALPHA*total_ha*(1-weight)
    return z, sfr, weight, leaked


def budget(z, sfr, spectrum, weights=None):
    """Exact terms on the SAME support, in dex^2, omitting spatial constants."""
    z_log = np.log10(z/Z_REF)
    sfr_log = np.log10(sfr)
    bias = spectrum.apparent-M13_REF-z_log
    excess = np.log10(spectrum.inferred_sfr/sfr)
    terms = [covariance(x, y, weights) for x, y in (
        (z_log, sfr_log), (bias, sfr_log), (z_log, excess), (bias, excess),
        (spectrum.apparent, np.log10(spectrum.inferred_sfr)))]
    assert_allclose(sum(terms[:-1]), terms[-1], rtol=0., atol=1e-15)
    return np.stack(terms)


class Selection(Emission):
    """Repeat note IV's illustrative six-line and axis-displacement tests."""
    def flux(self, spectrum):
        n2, s2, o3 = np.moveaxis(spectrum.ratios, -1, 0)
        ha = spectrum.inferred_sfr/SFR_INITIAL*FLUX_SCALE
        return np.stack([ha, ha/2.86, ha*n2, ha*s2*self.doublet/(1+self.doublet),
                         ha*s2/(1+self.doublet), ha*o3/2.86], -1)

    def accepted(self, spectrum):
        raw = (self.flux(spectrum)>=max(self.floor, 3*self.error)).all(axis=-1)
        index = np.log10(spectrum.ratios[..., 2]/spectrum.ratios[..., 0])
        return (raw & (self.margins(spectrum)<0) & (spectrum.old_fraction < self.old_ew/6)
                & (index>=-1.1) & (index<=1.7))


def two_sightlines(leak_low):
    """Identical O3N2, Halpha and old columns. Only the partition of leakage varies."""
    weight = np.array([.08, .03])
    sfr = HOLMES_EQUIVALENT*OLD*(1-weight)/weight
    leak = np.stack([np.asarray(leak_low), .3-np.asarray(leak_low)], -1)
    target = M13_REF+mixing_bias(weight, (1-weight)*.15)
    log_z = target-M13_REF-mixing_bias(weight, (1-weight)*leak)
    z = Z_REF*10**log_z
    spectrum = observe(z, sfr, leak)
    assert_allclose(spectrum.apparent, np.broadcast_to(target, z.shape), atol=3e-15, rtol=0.)
    return z, sfr, spectrum


def varying_leakage(time, strip=STRIPPING):
    return .10+.30*(1-np.exp(-np.asarray(time)[..., None]*strip))


def ring_case(time, leak_model="none", structured=False, strip=STRIPPING, donor=.007):
    """Uniform Disc A or a deliberately structured ring with nonzero control covariance."""
    if structured:
        scale = 10**(.09*np.cos(ANGLES))
        z0 = Z_REF*10**(-.04*np.cos(ANGLES))
        z, sfr = gas_history(time, strip, z0, z0*.5, .8, SFR_INITIAL*scale)
        old = OLD*(1+.25*np.sin(ANGLES))
    else:
        z, sfr = gas_history(time, strip, donor=donor)
        old = OLD
    if leak_model == "varying":
        leak = varying_leakage(time, strip)
    elif leak_model == "none":
        leak = 0.
    else:
        raise ValueError(leak_model)
    return z, sfr, observe(z, sfr, leak, old)



def sign_bounds(apparent, total_ha, old=OLD, leak_max=.4, weights=None):
    """Sharp bounds using O3N2, total Ha and fixed old mass, ignoring other lines.

    Each aperture may choose f independently in [0, leak_max]. For these
    contrasts the M13 mixing bias is increasing with f at any fixed w<1.
    """
    sfr = C_ALPHA*total_ha-old*HOLMES_EQUIVALENT
    if np.any(sfr <= 0):
        raise ValueError("The corrected local SFR must be positive")
    weight = old*HOLMES_EQUIVALENT/(C_ALPHA*total_ha)
    lower = apparent-M13_REF-mixing_bias(weight, (1-weight)*leak_max)
    upper = apparent-M13_REF-mixing_bias(weight, 0.)
    if weights is None:
        weights = np.ones_like(sfr)
    normalized = weights/weights.sum(-1, keepdims=True)
    log_sfr = np.log10(sfr)
    residual = log_sfr-(log_sfr*normalized).sum(-1, keepdims=True)
    return np.stack([np.sum(normalized*f(lower*residual, upper*residual), axis=-1)
                     for f in (np.minimum, np.maximum)])


def ring_bounds(t):
    _, _, spectrum = ring_case(t, "varying")
    return sign_bounds(spectrum.apparent, spectrum.total_ha)


def leading_coefficients():
    """t^4 coefficients for an initially uniform ring, no leakage.

    Leakage that grows at .30*gamma_strip gives an extra t^3 term at f0=.10.
    """
    w0 = OLD*HOLMES_EQUIVALENT/(SFR_INITIAL+OLD*HOLMES_EQUIVALENT)
    n, _, o = OLD_CONTRAST-1
    dlog_dweight = .214/np.log(10)*(n/(1+n*w0)-o/(1+o*w0))
    physical = -.5*.8**2*np.var(STRIPPING)/(4*np.log(10)**2)
    excitation = -(np.log(10)*w0*(1-w0)*dlog_dweight
                   *.8**2*np.var(STRIPPING)/(4*np.log(10)**2))
    total = (1-w0)*(physical+excitation)
    nfac, _, ofac = factor(w0, (1-w0)*.1)
    derivative_leak = .214/np.log(10)*(1-w0)*(.8/nfac-.2/ofac)
    cubic = -(1-w0)*.8/(2*np.log(10))*derivative_leak*.30*np.var(STRIPPING)
    equal = -.003/Z_REF*.8**2*np.var(STRIPPING)/(6*np.log(10)**2)
    return np.array([physical, excitation, total, cubic, equal])


def check_gas():
    """Compare the molecular and metal integrals with their mass balances."""
    grid = np.linspace(0, 5, 101)
    errors = []
    for gamma, conversion, removal, supply in (
            (.0, .5, .5, .8), (.0, .5, .5, .0), (.1, .2, .7, .4),
            (.7, .5, .5, .1), (1.4, .5, .5, .8), (1e-11, .5, .5, .8)):
        def rhs(t, state):
            flow = supply*np.exp(-(gamma+conversion)*t)
            return flow-removal*state[0], .003*state[0]+.007*flow-removal*state[1]
        direct = solve_ivp(rhs, (0., grid[-1]), [1., Z_REF], t_eval=grid,
                           method="DOP853", rtol=1e-13, atol=1e-15)
        assert direct.success
        z, sfr = gas_history(grid, gamma, molecular_loss=removal,
                             conversion_rate=conversion, supply=supply)
        state = np.stack([sfr[:,0], z[:,0]*sfr[:,0]])/SFR_INITIAL
        errors.append(np.max(np.abs(direct.y-state), axis=1))
        assert_allclose(direct.y, state, rtol=0., atol=4e-13)
    z, sfr, _ = ring_case(grid)
    old_z, _, _, old_sfr = disc_a().history(grid)
    assert_allclose(z, old_z, rtol=1e-13)
    assert_allclose(sfr/SFR_INITIAL, old_sfr, rtol=1e-13)
    print("Max molecular and metal mass errors in initial gas units", np.max(errors, axis=0))


def check_recovery():
    rng = np.random.default_rng(22122026)
    z = Z_REF*10**rng.uniform(-.22,.22,(80,250))
    sfr = SFR_INITIAL*10**rng.uniform(-1.5,.2,z.shape)
    old = 10**rng.uniform(7.,9.,z.shape)
    spectrum = observe(z, sfr, rng.uniform(0.,1.,z.shape), old)
    areas = rng.uniform(.1, 5., z.shape)
    terms = budget(z, sfr, spectrum, areas)
    for anchor in (None, old):
        recovered = recover(spectrum.ratios, spectrum.total_ha, anchor)
        errors = []
        for actual, expected in zip(recovered, (z, sfr, spectrum.old_fraction,
                                                 spectrum.leaked_fraction)):
            assert_allclose(actual, expected, rtol=0, atol=1e-12)
            errors.append(np.max(abs(actual-expected)))
        restored = covariance(np.log10(recovered[0]), np.log10(recovered[1]), areas)
        assert_allclose(restored, terms[0], rtol=0., atol=1e-14)
        print("Old column provided", anchor is not None, "max errors Z, SFR, w, leaked",
              errors, "covariance", np.max(abs(restored-terms[0])))
    # Every endpoint of a six-aperture independent leakage box is attainable.
    from itertools import product
    check_sfr = np.geomspace(.001, .007, 6)
    obs = observe(np.linspace(.013,.016,6),check_sfr,np.linspace(.1,.3,6))
    weights = np.array([2.,1.,4.,1.,1.,1.])
    bound = sign_bounds(obs.apparent, obs.total_ha, weights=weights)
    solutions = []
    for trial in product((0.,.4),repeat=6):
        bias = mixing_bias(obs.old_fraction,(1-obs.old_fraction)*np.array(trial))
        solutions.append(covariance(obs.apparent-M13_REF-bias,np.log10(check_sfr),weights))
    assert_allclose(bound, (min(solutions), max(solutions)), atol=2e-16, rtol=0.)
    print("6 unequal areas, all 64 endpoints",bound)


def check_limiting_powers():
    expected = leading_coefficients()
    t = .001
    def scaled(time):
        standard = budget(*ring_case(time))
        variable = budget(*ring_case(time, "varying"))
        equal = budget(*ring_case(time, donor=Z_REF))
        return np.array([standard[0]/time**4,standard[1]/time**4,standard[-1]/time**4,
                         variable[-1]/time**3,equal[0]/time**5])
    extrapolated = 2*scaled(t/2)-scaled(t)
    print("Leading coefficients physical, mixing, total, varying leakage, equal Z",expected)
    print("Early coefficients extrapolated",extrapolated)
    assert_allclose(extrapolated,expected,rtol=5e-5,atol=1e-10)


def local_estimate(spectrum, old=OLD, leak_reference=.30):
    """First-order response using log N2 and S2 at a common reference state."""
    w = old*HOLMES_EQUIVALENT/spectrum.inferred_sfr
    log_s = np.log10(spectrum.inferred_sfr*(1-w))
    w_ref = w.mean()
    multiplier = factor(w_ref,(1-w_ref)*leak_reference)
    response_old = (OLD_CONTRAST-1-leak_reference*(LEAK_CONTRAST-1))/(multiplier*np.log(10))
    response_leak = (1-w_ref)*(LEAK_CONTRAST-1)/(multiplier*np.log(10))
    adjusted = np.log10(spectrum.ratios)-(w-w_ref)[:,None]*response_old
    line_cov = np.array([covariance(r,log_s) for r in adjusted.T])
    return ((line_cov[0]*response_leak[1]-line_cov[1]*response_leak[0]) /
            (POWERS[0]*response_leak[1]-POWERS[1]*response_leak[0]))


def check_local():
    for t in (.10,1.,2.):
        z,sfr,obs = ring_case(t,"varying")
        print("Local inversion t, true, fref=0.10, 0.30, 0.40 (1e-4)",t,
              1e4*covariance(np.log10(z),np.log10(sfr)),
              [float(1e4*local_estimate(obs,leak_reference=f)) for f in (.1,.3,.4)])
    # Shrink all fluctuations, preserving asymmetry so the cubic term survives.
    contrast=np.array([-1.,-.3,-.1,.2,1.2])
    errors=[]
    for scale in (1.e-2,5.e-3,2.5e-3,1.25e-3,6.25e-4,3.125e-4):
        z=Z_REF*10**(scale*contrast)
        sfr=SFR_INITIAL*10**(-scale*contrast)
        obs=observe(z,sfr,.30+scale*contrast)
        errors.append(abs(local_estimate(obs)-covariance(np.log10(z),np.log10(sfr))))
    orders=np.log2(np.array(errors[:-1])/errors[1:])
    print("Order of covariance error as spatial deviations shrink",orders)
    assert np.all(np.diff(abs(orders-3.))<0.)
    assert_allclose(orders[-1],3.,atol=.025,rtol=0.)


def check_attribution():
    """Check the two different interactions and the sign of the paired effect."""
    z, sfr, spec = ring_case(1., "varying")
    old_bias = mixing_bias(spec.old_fraction, 0.)
    leak_bias = mixing_bias(0., varying_leakage(1.))
    both_bias = mixing_bias(spec.old_fraction, spec.leaked_fraction)
    residual = both_bias-old_bias-leak_bias
    contributions = np.array([covariance(b, np.log10(sfr))
                              for b in (old_bias, leak_bias, residual)])
    assert_allclose(contributions.sum(), budget(z,sfr,spec)[1], rtol=0., atol=1e-16)
    print("Excitation at 1 Gyr, HOLMES, leakage, interaction (1e-4)",contributions*1e4)
    stripped = ring_case(1., "varying", True, STRIPPING)
    starved = ring_case(1., "varying", True, STRIPPING*0)
    old = OLD*(1+.25*np.sin(ANGLES))
    delta_z = np.log10(stripped[0]/starved[0])
    delta_s = np.log10(stripped[1]/starved[1])
    physical = np.array([covariance(delta_z,np.log10(starved[1])),
                         covariance(np.log10(starved[0]),delta_s),
                         covariance(delta_z,delta_s)])
    change = budget(*stripped)-budget(*starved)
    assert_allclose(physical.sum(),change[0],rtol=0.,atol=1e-16)
    print("Gas cross terms, paired responses (1e-4)",physical*1e4)
    limits = [sign_bounds(case[2].apparent,case[2].total_ha,old)
              for case in (stripped,starved)]
    effect = limits[0]-limits[1][::-1]
    assert 0. < effect[0] < change[0] < effect[1]
    print("Paired limits, stripped, starved and difference (1e-4)",
          np.array([*limits,effect])*1e4)
    # Re-estimate the selected area using recovered rather than supplied truths.
    z,sfr,spectrum=ring_case(2.5,"varying")
    mask=Selection().accepted(spectrum)
    inferred=recover(spectrum.ratios,spectrum.total_ha,OLD)
    assert mask.sum()==177
    assert_allclose(covariance(np.log10(inferred[0]),np.log10(inferred[1]),mask),
                    budget(z,sfr,spectrum,mask)[0],atol=1e-15,rtol=0.)


def check_shared_ha():
    """Test the log flux covariance with fixed attenuation, including centring."""
    from itertools import product
    # All equiprobable sign combinations for four independent lines in three areas.
    errors = .02*np.array(list(product((-1.,1.),repeat=12))).reshape(-1,4,3)
    n2, ha, o3, hb = np.moveaxis(errors,1,0)
    abundance = .214*(n2-ha-o3+hb)
    assert_allclose((abundance*ha).mean(),-.214*.02**2,rtol=1e-13)
    weights = np.array([.1,.3,.6])
    for spatial in (False, True):
        # In the second test the third region inherits part of the second fit.
        mixing = np.eye(3)
        if spatial:
            mixing[2]=[0.,.25,.75]
        cross = -.214*.02**2*np.einsum("ik,jk->ij",mixing,mixing)
        predicted = (weights*np.diag(cross)).sum()-(np.outer(weights,weights)*cross).sum()
        abundance_map = np.einsum("ki,ji->kj",abundance,mixing)
        ha_map = np.einsum("ki,ji->kj",ha,mixing)
        actual = covariance(abundance_map,ha_map,weights).mean()
        assert_allclose(actual,predicted,rtol=1e-13)
        print("Shared Ha bias, spatial mixing",spatial,actual)


def run():
    check_gas()
    check_recovery()
    check_limiting_powers()
    check_attribution()
    check_local()
    check_shared_ha()
    z, sfr, obs = two_sightlines(np.array([0.,.15,.3]))
    assert np.all(Selection().accepted(obs))
    recovered = recover(obs.ratios,obs.total_ha)
    assert_allclose(recovered[0],z,atol=1e-14,rtol=0)
    terms = budget(z,sfr,obs)
    assert terms[0,0]<0<terms[0,-1] and abs(terms[0,1])<1e-15
    assert_allclose(terms[-1],terms[-1,0],rtol=0.,atol=1e-15)
    print("Two positions",sfr,obs.apparent[0],z,obs.ratios[...,1]/obs.ratios[...,0],
          "true and apparent covariance",terms[[0,-1]])
    times=np.array([.1,.2,.5,1.,2.,2.5])
    for leak in ("none","varying"):
        z,sfr,obs = ring_case(times,leak)
        terms = budget(z,sfr,obs)
        low,high = sign_bounds(obs.apparent,obs.total_ha)
        mask = Selection().accepted(obs)
        assert np.all((low<=terms[0]) & (terms[0]<=high))
        print(leak, "t, physical, excitation, Ha, joint, apparent, lower, upper (1e-4), coverage")
        print(np.column_stack([times,terms.T*1e4,low*1e4,high*1e4,mask.mean(-1)]))
        print("Selected at 2.5 (1e-4)",budget(z,sfr,obs,mask)[:,-1]*1e4)
        def margin(time):
            return Selection().margins(ring_case(time,leak)[2])
        first,last=[brentq(lambda t: extrema(margin(t)), 1.9, 3.3)
                    for extrema in (np.max, np.min)]
        grid=np.linspace(0.,3.35,1101)
        test_obs=ring_case(grid,leak)[2]
        accepted=Selection().accepted(test_obs)
        assert np.all(np.diff(accepted.astype(int),axis=0)<=0)
        assert np.all(accepted[grid<first]) and not np.any(accepted[grid>last])
        print("First / last exit",first,last)
    grid=np.linspace(.002,2.25,1101)
    assert np.count_nonzero(np.diff(np.sign(ring_bounds(grid)[1])))==1
    transition=brentq(lambda t: ring_bounds(t)[1],.1,1.0)
    print("Upper bound crosses zero",transition)
    both=[budget(*ring_case(1.,'varying',True,g)) for g in (STRIPPING, STRIPPING*0)]
    for case in (STRIPPING, STRIPPING*0):
        assert Selection().accepted(ring_case(1.,'varying',True,case)[2]).all()
    print("Structured ring, stripped, starved, difference (1e-4)",
          np.array([*both,both[0]-both[1]])*1e4)
    z,sfr,obs=ring_case(1.,"varying")
    decontam=obs.apparent-M13_REF-mixing_bias(obs.old_fraction,0.)
    print("Ignoring leakage, correcting old on both axes (1e-4)",
          covariance(decontam,np.log10(sfr))*1e4)
    # Incorrect S2 response. Infer w from the old mass and reserve O3 for validation.
    wrong=observe(z,sfr,varying_leakage(1.),powers=POWERS+[0,.3,0])
    inferred=recover(wrong.ratios,wrong.total_ha,OLD)
    predicted=observe(inferred[0],inferred[1],inferred[3]/(1-inferred[2]))
    print("Misspecified S2 slope, recovered covariance (1e-4) and max held-out O3 error",
          covariance(np.log10(inferred[0]),np.log10(inferred[1]))*1e4,
          np.max(abs(np.log10(predicted.ratios[...,2]/wrong.ratios[...,2]))))
    print("All checks passed")
    return transition



def draw_figures(directory, transition):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import MaxNLocator

    directory.mkdir(parents=True, exist_ok=True)
    ink,sea,rust,grey,gold = "#152f44","#00766f","#ad4c1b","#567185","#af7c13"
    plt.rcParams.update({"font.family":"DejaVu Sans", "font.size":10.2,
                         "axes.spines.right":False, "axes.spines.top":False,
                         "text.color":ink, "axes.edgecolor":"#a4bbc3", "axes.labelcolor":ink,
                         "xtick.color":grey, "ytick.color":grey, "axes.titlecolor":ink,
                         "axes.titlesize":11.5, "axes.titleweight":"bold", "legend.fontsize":9.3})

    def panels():
        fig,axes=plt.subplots(1,2,figsize=(9.4,4.05))
        fig.subplots_adjust(left=.091,right=.978,top=.856,bottom=.19,wspace=.337)
        return fig,axes

    def style(ax,title,ylabel,xlabel,xlimits):
        ax.set_xlim(*xlimits)
        ax.set_title(title,loc="left",pad=11)
        ax.grid(axis="y",lw=.7,color="#d9e5e9")
        ax.set_axisbelow(True)
        ax.set_xlabel(xlabel,labelpad=7)
        ax.set_ylabel(ylabel)
        ax.yaxis.set_major_locator(MaxNLocator(6))

    def save(fig,filename):
        fig.savefig(directory/filename,dpi=225,facecolor="white")
        plt.close(fig)

    fig,(left,right)=panels()
    fractions=np.linspace(0.,.3,301)
    z,sfr,spec=two_sightlines(fractions)
    assert Selection().accepted(spec).all()
    terms=budget(z,sfr,spec)*1e4
    for ax,title,ylab in ((left,"The same O3N2 and Hα maps","Covariance  ($10^{-4}$ dex$^2$)"),
                          (right,"An extra line ratio distinguishes them","[S II] / [N II]")):
        style(ax,title,ylab,"Leakage share in the lower-SFR region",(0,.3))
        ax.set_xticks([0,.075,.15,.225,.3],["0%","7.5%","15%","22.5%","30%"])
        ax.axvline(.15,color=grey,lw=1.,ls=":")
    left.axhline(0.,color=grey,lw=.85)
    left.plot(fractions,terms[0],color=sea,lw=2.7)
    left.plot(fractions,terms[-1],color=rust,lw=2.3,ls="--")
    left.set_ylim(-14.,11.)
    left.scatter(.15,0.,s=55,edgecolor="white",facecolor=sea,zorder=4)
    left.text(.017,5.6,"Physical",color=sea,weight="bold")
    left.text(.285,-10.6,"O3N2 with total Hα",color=rust,weight="bold",ha="right")
    ratios=spec.ratios[...,1]/spec.ratios[...,0]
    right.plot(fractions,ratios[:,0],color=ink,lw=2.7,label="Lower SFR")
    right.plot(fractions,ratios[:,1],color=gold,lw=2.4,ls="--",label="Higher SFR")
    right.set_ylim(.69,1.01)
    right.legend(loc="upper center",frameon=False,ncol=2)
    save(fig,"same_observables.png")

    fig,axes=panels()
    for ax,title,rightlim,ylim,mult,unit in (
            (axes[0],"When can we rule out a positive sign?",.70,(-1.82,.36),1e4,-4),
            (axes[1],"Bounds with complete ring coverage",2.25,(-.92,.14),1e3,-3)):
        style(ax,title,"Covariance  ($10^{"+str(unit)+"}$ dex$^2$)","Time after onset (Gyr)",(0,rightlim))
        times=np.linspace(0,rightlim,451)
        lo,hi=ring_bounds(times)*mult
        chem=budget(*ring_case(times,"varying"))[0]*mult
        ax.set_ylim(*ylim)
        ax.fill_between(times,lo,hi,color="#b4ddd8",alpha=.86,label="Allowed by leakage")
        ax.plot(times,hi,color=sea,lw=1.8)
        ax.plot(times,lo,color=sea,lw=1.8)
        ax.axhline(0.,color=grey,lw=1.)
        ax.plot(times,chem,color=ink,lw=2.1,label="Physical covariance")
        ax.axvline(transition,color=rust,lw=1.5,ls=":")
        ax.scatter(transition,0,color=rust,s=44,zorder=4,edgecolors="white")
    axes[0].text(.472,.205,"0.499 Gyr",color=rust,ha="right",weight="bold")
    axes[0].text(.033,-.47,"Both signs allowed",color=grey)
    axes[0].text(.68,-.43,"Negative",color=rust,ha="right",weight="bold")
    axes[1].legend(loc="lower left",frameon=True,edgecolor="none",facecolor="white",
                   framealpha=1.)
    axes[1].set_xticks([0,.5,1.,1.5,2.,2.25])
    save(fig,"leakage_bounds.png")

    fig,axes=panels()
    left,right=axes
    t=np.linspace(0.,3.08,801)
    case=ring_case(t,"varying")
    terms=budget(*case)*1e4
    mask=Selection().accepted(case[2])
    keep=mask.sum(-1)>=3
    chosen=budget(*[a[keep] for a in case[:2]],
                  Spectrum(*[getattr(case[2],field)[keep] for field in
                             ("ratios","total_ha","old_fraction","leaked_fraction")]),
                  weights=mask[keep])*1e4
    style(left,"Two biases can largely cancel","Covariance term  ($10^{-4}$ dex$^2$)",
          "Time after onset (Gyr)",(0,2.25))
    left.set_ylim(-.60,.78)
    left.axhline(0,color=grey,lw=.9)
    for c,colour,ls,name in zip([terms[1],terms[2],terms[3],terms[-1]-terms[0]],
                               [rust,sea,gold,ink],["-","-","--","-."],
                               ["Line ratios","Total Hα","Joint term","Net bias"]):
        left.plot(t,c,color=colour,lw=2.1,ls=ls,label=name)
    left.legend(loc="upper left",frameon=False,ncol=2,columnspacing=1.1)
    style(right,"Selection removes the largest contrasts","Covariance  ($10^{-4}$ dex$^2$)",
          "Time after onset (Gyr)",(0,3.08))
    right.axvspan(2.2510217978,2.9585959697,color="#f6e8da")
    right.axvspan(2.9585959697,3.08,color="#e1e8ed")
    right.plot(t,terms[0],lw=2.6,color=ink,label="Full ring, physical")
    right.plot(t[keep],chosen[0],color=sea,lw=2.4,ls="--",label="Selected, corrected")
    right.plot(t[keep],chosen[-1],lw=1.6,ls=":",color=rust,label="Selected, apparent")
    right.set_ylim(-9.4,.5)
    right.legend(loc="lower left",frameon=False)
    right.text(2.633,-6.3,"Partial\narea",ha="center",color=grey,fontsize=9.6)
    save(fig,"covariance_budget.png")


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--figures",type=Path)
    options=parser.parse_args()
    threshold=run()
    if options.figures:
        draw_figures(options.figures,threshold)
