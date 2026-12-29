"""D3A. Fixed inputs in freeze.md. Run with Python, NumPy and SciPy."""
import csv
from itertools import product
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.linalg import expm, solve_continuous_lyapunov
from scipy.optimize import brentq

OUT = Path(__file__).resolve().parent
SEC_MYR = 31557600.0e6
N21_PER_COLUMN = 1.98847e33 / (3.085677581491367e18**2 * 1.36 * 1.6735575e-24 * 1.e21)
Q100 = (.41/.34)**2
TRIALS = {
    "stellar": (56, 106), "gas": (8, 20), "sfe": (.275, .775),
    "intercept": (2.9, 3.5), "slope": (.29, .35), "eff_Myr": (11, 22),
    "q": ((.33/.32)**2, (.27/.29)**2),
    "rate": (.5, 2.), "ff": (30, 54), "orbit": (140, 220),
}


def write_csv(name, rows):
    with (OUT / name).open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: f"{v:.11g}" if isinstance(v, (np.floating, float)) else v
                             for k, v in row.items()})


def model(x, closure, clock, stellar=81., gas=14., sfe=.525, slope=.32,
          intercept=3.2, q=Q100, eff_Myr=16., rate=1., ff=42., orbit=180.):
    """The Bialy relation sets a reference rate only, never the fluctuations."""
    r = 10.**(x-6.)/stellar
    hi, h2 = gas/2., gas*r/2.
    n21 = (hi+h2)*N21_PER_COLUMN
    dep = 1000./sfe
    eta = 10.**(intercept-slope*x)-1.
    if eta < 0:
        return None
    T = ff*r**(-1./1.6) if clock == "ff" else orbit*r**(-.5)
    if closure == "one_way":
        tau, c = dep/(.73+eta), 1.
    else:
        tau = r/(4.e-16*SEC_MYR*n21**1.3*rate)
        c = (.73+eta)*tau/dep
    rp, re = T/(T+tau), eff_Myr/(eff_Myr+tau)
    vp = (1.-q*c*c*re)/rp
    if not (0. < c <= 1. and vp > 0.):
        return None
    # All variances and covariances divided by Var(log H2).
    var_s = 1.+q*(1.-2.*c*re)
    from_p = .5*vp*rp*(1.-rp)
    ke = .5*re*((1.-re)+(1.-c)**2*(1.+re))
    from_e = q*ke
    target = q*(1.-(2.*c-c*c)*re)
    actual = from_e-from_p
    qcrit = (1.-rp)/(2.*ke+c*c*re*(1.-rp))
    pearson = actual/np.sqrt(var_s*(from_p+from_e))
    return dict(x=x, closure=closure, clock=clock, HI=hi, H2=h2, N21=n21,
                eta=eta, dep_Myr=dep, conv_Myr=tau/r, tau_Myr=tau, c=c,
                supply_Myr=T, eff_Myr=eff_Myr, Vp=vp, q=q, qcrit=qcrit,
                beta_gas=1.-c*q*re, var_s=var_s, cov_ps=var_s-target,
                target=target, positive=from_e, negative_magnitude=from_p,
                actual=actual, rho_S=6./np.pi*np.arcsin(pearson/2.))


def drift(d, noise_corr):
    """State (p, g_p, z_p, e, g_e, z_e) for two causal filters."""
    rp, re, a = 1./d["supply_Myr"], 1./d["eff_Myr"], 1./d["tau_Myr"]
    A = np.zeros((6, 6))
    A[:3, :3] = [[-rp, 0., 0.], [a, -a, 0.], [-a, a, -a]]
    A[3:, 3:] = [[-re, 0., 0.], [-d["c"]*a, -a, 0.], [a, a, -a]]
    D = np.zeros_like(A)
    D[0, 0], D[3, 3] = 2.*rp*d["Vp"], 2.*re*d["q"]
    D[0, 3] = D[3, 0] = noise_corr*np.sqrt(D[0, 0]*D[3, 3])
    P = solve_continuous_lyapunov(A, -D)
    assert np.max(abs(A@P + P@A.T + D)) < 1.e-9
    return A, P


def lag_test(d, corr, delay, window):
    """Covariance with SFR(t-u), averaged over 0<=u<=window, at fixed Vp, Ve."""
    A, P = drift(d, corr)

    def kernel(t, integral):
        if t < 0.:
            return (-1. if integral else 1.)*kernel(-t, integral).T
        mat = expm(A*t)
        if integral:
            mat = np.linalg.solve(A, mat-np.eye(6))
        return mat @ P

    def mean_kernel(t):
        if window:
            return (kernel(t+window, True)-kernel(t, True))/window
        return kernel(t, False)

    # Current efficiency response uses the innovation trajectory at t-delay.
    K = mean_kernel(0.)
    if delay:
        K[:3, 3:] = mean_kernel(delay)[:3, 3:]
        K[3:, :3] = mean_kernel(-delay)[3:, :3]
    sfr = np.array([0., 1., 0., 1., 1., 0.])
    z = np.array([0., 0., 1., 0., 0., 1.])
    target = sfr - np.array([1., 0., 0., 0., 0., 0.])
    if corr == 0. and window == 0.:
        g = np.array([0., 1., 0., 0., 1., 0.])
        measured = [g@K@g, g@K@sfr, sfr@K@sfr, target@K@sfr, z@K@sfr, z@K@z]
        formula = [1., d["beta_gas"], d["var_s"], d["target"], d["actual"],
                   d["positive"] + d["negative_magnitude"]]
        np.testing.assert_allclose(measured, formula, rtol=1.e-9, atol=1.e-10)
    return dict(noise_corr=corr, delay_Myr=delay, window_Myr=window,
                target=target@K@sfr, actual=z@K@sfr)


def phase_limit(d):
    """Sharp envelope over cross-spectra at the original marginal spectra."""
    a, b = (d[k]/d["tau_Myr"] for k in ("supply_Myr", "eff_Myr"))
    scale = 2.*np.sqrt(d["Vp"]*d["q"]*a*b)/np.pi

    def envelope(u):
        modulus = abs(1.-u*u)*np.hypot(1.-d["c"], u)/(1.+u*u)**2
        return scale*modulus/np.hypot(1., a*u)/np.hypot(1., b*u)

    integrals = [quad(envelope, l, h, epsabs=1.e-11, epsrel=1.e-11)
                 for l, h in ((0., 1.), (1., np.inf))]
    assert sum(err for _, err in integrals) < 1.e-9
    return sum(val for val, _ in integrals)


def check_cross_terms():
    """Check general formula against direct matrix multiplication."""
    for c, u in product((.1, .5, 1.), (.07, .5, 1., 3., 9.)):
        h = 1./(1.+1j*u)
        j = .35-.27j
        P = np.array([[1., j.conjugate()], [j, 2.]])
        s = np.array([h, 1.-c*h])
        z = h*(s-np.array([1., 0.]))
        formula = (2.*(u*u+(1.-c)**2)-u*u +
                   (1.-u*u)*((1.-c)*j.real-u*j.imag))/(1.+u*u)**2
        np.testing.assert_allclose((z@P@s.conj()).real, formula, atol=1.e-13)


def check_delayed(d):
    """Independent frequency integration of unequal-time covariances."""
    rho, delay, width = .5, 12.8, 4.32
    t = d["tau_Myr"]
    u = np.geomspace(1.e-12, 1.e6, 200001)
    p, e = [np.sqrt(2.*d[v]*d[k]/(np.pi*t))/(1.+1j*u*d[k]/t)
            for v, k in (("Vp", "supply_Myr"), ("q", "eff_Myr"))]
    e *= np.exp(-1j*u*delay/t)
    h = 1./(1.+1j*u)
    f = u*width/(2.*t)
    window = np.exp(-1j*f)*np.sinc(f/np.pi)
    sp, se = h*p, (1.-d["c"]*h)*e
    cross = ((sp-p)*(sp+rho*se).conj()+se*(se+rho*sp).conj())*window.conj()
    answer = lag_test(d, rho, delay, width)
    for label, integrand in (("actual", h*cross), ("target", cross)):
        integral = np.trapezoid(u*integrand.real, x=np.log(u))
        np.testing.assert_allclose(integral, answer[label], atol=1.e-7, rtol=0.)


def phase_witness():
    """Each positive-frequency matrix contains the variance of a real mode."""
    rows = []
    covariances = []
    for sign in (-1., 0., 1.):
        cov = np.zeros((6, 6))
        for u, b in ((.5, .25*sign), (2., -.25*sign)):
            h = 1./(1.+1j*u)
            P = np.array([[.5, -1j*b], [1j*b, .5]])
            assert min(np.linalg.eigvalsh(P)) > 0.
            p, e = np.eye(2)
            g = h*(p-e)
            s = g+e
            B = np.stack((p, e, g, s, s-p, h*(s-p)))
            m = (B@P@B.conj().T).real
            np.testing.assert_allclose(m[-1, 3], u*(u*u-1.)*b/(1.+u*u)**2, atol=1.e-14)
            cov += m
        covariances.append(cov)
        names = ["p", "e", "g", "s", "target", "z"]
        row = dict(phase_sign=sign)
        for j, name in enumerate(names):
            for k in range(j+1):
                row[name+"_"+names[k]] = cov[j, k]
        row["rho_S"] = 6./np.pi*np.arcsin(cov[3, 5]/(2.*np.sqrt(cov[3, 3]*cov[5, 5])))
        rows.append(row)
    for matrix in covariances[1:]:
        np.testing.assert_allclose(matrix[:5, :5], covariances[0][:5, :5], atol=1.e-14)
    np.testing.assert_allclose([v[3, 5] for v in covariances], [.12, 0., -.12], atol=1.e-14)
    write_csv("phase_witness.csv", rows)


def crossings(func, grid):
    series = np.asarray([func(x) for x in grid])
    valid = np.isfinite(series)
    switches = np.flatnonzero(series[:-1]*series[1:] < 0.)
    zeros = [brentq(func, grid[i], grid[i+1]) for i in switches]
    assert not np.any(series == 0.), "root on sample point, inspect"
    return dict(n_valid=int(valid.sum()), n_grid=len(grid), minimum=np.nanmin(series),
                maximum=np.nanmax(series), roots="|".join(f"{x:.8f}" for x in zeros),
                sense="|".join("up" if series[i] < 0. else "down" for i in switches))


def run():
    phase_witness()
    check_cross_terms()
    base, variations, lags, lag_roots = [], [], [], []
    for closure, clock in product(("one_way", "gross"), ("ff", "orbit")):
        scenarios = [("base", {})]
        for key, pair in TRIALS.items():
            if (key == "rate" and closure == "one_way") or (key in ("ff", "orbit") and key != clock):
                continue
            scenarios.extend((f"{key}={v:.7g}", {key: v}) for v in pair)
        for desc, params in scenarios:
            def actual(x):
                d = model(x, closure, clock, **params)
                return d["actual"] if d else np.nan
            summary = crossings(actual, np.linspace(7., 9., 2001))
            variations.append(dict(closure=closure, clock=clock, case=desc, **summary))
        baselines = [model(x, closure, clock) for x in np.linspace(7., 9., 201)]
        check_delayed(model(8., closure, clock))
        for d in baselines:
            radius = phase_limit(d)
            d["phase_min"] = d["actual"]-radius
            d["phase_max"] = d["actual"]+radius
            if closure == "one_way":
                t, e, p = d["tau_Myr"], d["eff_Myr"], d["supply_Myr"]
                assert abs(d["qcrit"]-(t+e)**2/(e*(2.*t+e+p))) < 1.e-9
        base.extend(baselines)
        for corr, delay, window in product((0., -.5, .5), (0., 12.8), (0., 4.32)):
            if corr == 0. and delay:
                continue
            def evaluate(x):
                return lag_test(model(x, closure, clock), corr, delay, window)["actual"]
            summary = crossings(evaluate, np.linspace(7., 9., 101))
            lag_roots.append(dict(closure=closure, clock=clock, noise_corr=corr,
                                  delay_Myr=delay, window_Myr=window, **summary))
            for d in baselines[::25]:
                lags.append(dict(closure=closure, clock=clock, x=d["x"],
                                 **lag_test(d, corr, delay, window)))
    write_csv("baseline.csv", base)
    write_csv("sensitivity.csv", variations)
    write_csv("lags.csv", lags)
    write_csv("lag_roots.csv", lag_roots)
    print(f"{len(base)} reference points, {len(variations)} sensitivity curves, "
          f"{len(lag_roots)} delay curves. Lyapunov and phase checks passed.")


if __name__ == "__main__":
    run()
