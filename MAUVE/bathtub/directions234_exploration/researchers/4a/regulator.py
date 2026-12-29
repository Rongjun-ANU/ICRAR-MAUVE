"""Conditional gas distributions and physical oxygen abundances. No input files."""
from functools import lru_cache
from pathlib import Path
import csv
import numpy as np
from scipy.integrate import quad
from scipy.special import gammainc, gammaincc, hyp2f1, ndtr, ndtri, roots_hermitenorm
from scipy.optimize import brentq

# Feldmann Supplementary Table 1, columns MAP and MAPME. Rows SFR, HI, H2.
# scale angle and intercept distance, shape angle and distance, log outlier
# relative scale, log outlier shape, outlier fraction. Last row is copula.
FITS = {
    "MAP": ((.663,-.136,-.243,.00131,.303,-.932,.0765),
            (.321,8.98,-.00817,-.0782,.394,.464,.219),
            (.786,6.11,-.313,.101,.957,-.174,.0210), (.562,.899,.478)),
    "MAPME": ((.674,-.115,-.256,-.0228,.454,-.854,.0462),
              (.322,8.98,-.0154,-.0784,.393,.472,.216),
              (.814,5.95,-.350,.102,1.18,.355,.00947), (.564,.907,.484))}
ROOT = Path(__file__).resolve().parent


def marginal(row, mass):
    phi, d, theta, c, rel, out, f = row
    scale = 10**(d/np.cos(phi) + (mass-10)*np.tan(phi))
    shape = 10**(c/np.cos(theta) + (mass-10)*np.tan(theta))

    def cdf(ratio, right=False):
        # ratio relative to the main-component log-mode
        gamma = np.where(right, gammaincc(shape, ratio*shape), gammainc(shape, ratio*shape))
        outlier = np.where(right, gammaincc(10**out, ratio/10**rel), gammainc(10**out, ratio/10**rel))
        return (1-f)*gamma + f*outlier

    def gas(score):
        lo, hi = -250., 7.
        target = ndtr(-np.abs(score))
        for _ in range(50):
            mid = (lo+hi)/2
            small = (cdf(10**mid, score > 0) < target) != (score > 0)
            lo, hi = np.where(small,mid,lo), np.where(small,hi,mid)
        return shape*scale*10**mid

    return shape*scale, cdf, gas


@lru_cache(maxsize=96)
def states(mass, offset, fit, n, h):
    sf, hi, h2, (r1,r2,r12) = FITS[fit]
    peak, cdf, _ = marginal(sf, mass)
    ratios = 10**(offset + np.array([-h,0.,h])[:,None])
    z = ndtri(cdf(ratios))
    nodes, w = roots_hermitenorm(n)
    w = np.outer(w,w).ravel() / w.sum()**2
    rr = np.array([r1,r2])
    cov = [[1,r12],[r12,1]] - np.outer(rr,rr)
    # Integrate the two univariate conditional marginals on their own nodes.
    # The joint Gaussian density ratio restores the conditional correlation.
    sd = np.sqrt(np.diag(cov))
    rho = cov[0,1]/np.prod(sd)
    t, v = np.array(np.meshgrid(nodes,nodes)).reshape(2,-1)
    w *= np.exp((2*rho*t*v-rho**2*(t*t+v*v))/(2*(1-rho**2)))/np.sqrt(1-rho**2)
    assert abs(w.sum()-1) < 1e-12
    # Keep the two gas masses fixed for both SFR perturbations. Shift
    # the conditional density by its exact Gaussian likelihood ratio.
    shifts = z-z[1]
    b = np.linalg.solve(cov,rr)
    w = w*np.exp(shifts*(b[0]*t*sd[0]+b[1]*v*sd[1]) - shifts**2*np.sum(rr*b)/2)
    assert np.max(abs(w.sum(axis=1)-1)) < 1e-12
    atomic = np.tile(marginal(hi,mass)[2](z[1]*r1 + nodes*sd[0]),n)
    molecular = np.repeat(marginal(h2,mass)[2](z[1]*r2 + nodes*sd[1]),n)
    atomic = np.broadcast_to(atomic,w.shape)
    molecular = np.broadcast_to(molecular,w.shape)
    return peak*ratios, atomic, molecular, w


def age(g):
    # Invert G using x = G + 1 - x/(exp(x)-1).
    x = g + 1
    for _ in range(7):
        e, d = np.exp(-x), -np.expm1(-x)
        x = x - (x/d - 1 - g)*d*d/(d - x*e)
    return x


def chemistry(x, p):
    """Integral of [(exp(v)-1)/(exp(x)-1)]**p from 0 to x."""
    d = -np.expm1(-x)
    if p == 1:
        return 1-x*np.exp(-x)/d
    # For large x separate the exact fractional-power tail before evaluation.
    q = np.exp(-x)/d
    small = x < 3
    res = np.empty_like(x)
    res[small] = d[small]/(1+p)*hyp2f1(1,1,2+p,d[small])
    b = q[~small]
    res[~small] = (1/p - np.pi*b**p/np.sin(np.pi*p) +
                   b/(1-p)*hyp2f1(1,1-p,2-p,-b))
    return res


CASES = {
    "FIRE": {}, "zero": dict(fire=0), "weak": dict(fire=1/3),
    "FIRE_enriched": dict(enrich=True), "FIRE_H2": dict(phase="H2"),
    "FIRE_HI": dict(phase="HI"), "FIRE_MAPME": dict(fit="MAPME"),
    "FIRE_R40": dict(a=.60), "FIRE_R46": dict(a=.54),
    "wind": dict(s=-.28), "wind_enriched": dict(s=-.28,enrich=True),
    "wind_SFR_lo": dict(s=-.46), "wind_SFR_hi": dict(s=-.10),
    "wind_mass_lo": dict(s=-.28,m=-.52), "wind_mass_hi": dict(s=-.28,m=-.14),
    "wind_MAPME": dict(s=-.28,fit="MAPME")}


def evaluate(mass, offset, name, n=61, h=.001):
    case = CASES[name]
    a = case.get('a',.56)
    sf, hi, mol, w = states(mass, offset, case.get("fit","MAP"), n, h)
    gas = {"HI":hi,"H2":mol,"both":hi+mol}[case.get('phase','both')]
    eta = np.full_like(sf,case.get("fire",1.)*10**(4.3-.45*mass))
    if "s" in case:
        eta = .67*(sf/10)**case["s"]*10**(case.get("m",-.33)*(mass-10))
    total = a + eta
    eps = sf*1e9/gas
    g = (total/a)*10**mass/gas
    x = age(g)
    u = total*eps*13.8
    alpha = .5*10**(.25*(mass-10)) if case.get('enrich') else 0.
    z = np.log10((a/total)*chemistry(x,1-alpha))
    centre = w.shape[1]//2  # odd-order quadrature includes both medians
    d = lambda values: float(np.sum(values[2]*w[2]-values[0]*w[0])/(2*h))
    med = lambda values: float(values[1,centre])
    mean = float(np.sum(z[1]*w[1]))
    assert np.all(np.isfinite(z)) and np.all(np.isfinite(x))
    max_age = med(u)
    moment = med(g)
    feasible = max_age >= np.log1p(moment)
    # Bounds for the entire nonnegative pristine inflow class.
    low = a/total[1,0]*max_age*moment*np.exp(-max_age)/(-np.expm1(-max_age))
    high = a/total[1,0]*np.log1p(moment)
    peak, cdf, _ = marginal(FITS[case.get("fit","MAP")][0], mass)
    ssfr_limit = 1/(a*13.8)
    excluded = cdf(ssfr_limit*10**(mass-9)/peak)
    return dict(case=name, logM=mass, offset_dex=offset, SFR_Msun_yr=sf[1,0],
                eta=eta[1,0], alpha=alpha, HI_Mstar=med(hi)/10**mass,
                H2_Mstar=med(mol)/10**mass, SFE_Gyr_inv=med(eps),
                slope_logHI=d(np.log10(hi)), slope_logH2=d(np.log10(mol)),
                slope_logSFE=d(np.log10(eps)), slope_logZ=d(z),
                mean_logZ_y=mean, sigma_logZ_dex=np.sqrt(np.sum((z[1]-mean)**2 * w[1])),
                ideal_age_at_medians_Gyr=med(x/(total*eps)),
                min_ideal_age_Gyr=10**mass/(a*sf[1,0]*1e9),
                min_sSFR_Gyr_inv=ssfr_limit, excluded_fraction_lower_bound=excluded,
                ideal_possible_at_medians=med(x)<=max_age,
                any_inflow_possible_at_medians=feasible if not alpha else '',
                any_inflow_low_Z_y=low if feasible and not alpha else '',
                any_inflow_high_Z_y=high if feasible and not alpha else '')


def write(filename, rows):
    with (ROOT/filename).open("w",newline="") as f:
        writer = csv.DictWriter(f,fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


def pulse_bounds(grid):
    """Pristine extremal histories for the full frozen mass grid, no fit for f."""
    out = []
    for low in grid:
        if low["offset_dex"] != 0 or low["case"] not in ("FIRE","wind"):
            continue
        high = next(v for v in grid if v["case"] == low["case"]
                    and v["logM"] == low["logM"] and v["offset_dex"] == .3)
        if not (low["any_inflow_possible_at_medians"] and high["any_inflow_possible_at_medians"]):
            continue
        total = .56 + low["eta"]
        rate = total*low["SFE_Gyr_inv"]
        moment = total/(.56*(low["HI_Mstar"]+low["H2_Mstar"]))
        fmax = 1-moment/np.expm1(13.8*rate)
        age_low = lambda f: np.log1p(moment/(1-f))/rate
        z_low = lambda f: .56*low['SFE_Gyr_inv']*(1-f)*age_low(f)
        assert abs(z_low(0)-low['any_inflow_high_Z_y'])<1e-12
        assert abs(z_low(fmax)-low['any_inflow_low_Z_y'])<1e-12
        assert abs(age_low(fmax)-13.8)<1e-12
        fc = brentq(lambda f:z_low(f)-high["any_inflow_high_Z_y"],0,1-1e-10)
        out.append(dict(case=low["case"],logM=low["logM"],f_critical=fc,
                        f_max=fmax,age_low_at_critical_Gyr=age_low(fc),
                        age_high_Gyr=high["any_inflow_high_Z_y"]/(.56*high["SFE_Gyr_inv"]),
                        low_Z_y_no_pulse=z_low(0),low_Z_y_max_pulse=z_low(fmax),
                        high_Z_y_no_pulse=high["any_inflow_high_Z_y"]))
    write("history_bounds.csv",out)


def main():
    checks = []
    x = np.geomspace(.001,300,90)
    g = x/(-np.expm1(-x))-1
    checks.append(dict(check="G inverse max abs",error=max(abs(age(g)-x)),limit=1e-11))
    errors = []
    for p in (1.,.11,.5,.72):
        for t in (.01,1.,2.999,3.,10.,100.):
            expected = quad(lambda v: (np.expm1(v)/np.expm1(t))**p,0,t,
                            epsabs=1e-12,epsrel=1e-12)[0]
            errors.append(abs(chemistry(np.array([t]),p)[0]-expected))
    checks.append(dict(check="enrichment kernel max abs",error=max(errors),limit=1e-10))
    grid, roots = [], []
    for fit in ("MAP","MAPME"):
        print(fit,"log peaks at log mass 10", np.log10([marginal(r,10)[0] for r in FITS[fit][:3]]))
    for offset in (-.3,0.,.3):
        for name in CASES:
            values = [evaluate(m/10,offset,name) for m in range(90,111)]
            grid.extend(values)
            for a,b in zip(values,values[1:]):
                if a["slope_logZ"]*b["slope_logZ"] < 0:
                    root = brentq(lambda v:evaluate(v,offset,name)['slope_logZ'],
                                  a['logM'],b['logM'],xtol=1e-7)
                    row = evaluate(root,offset,name)
                    row['direction'] = "up" if b["slope_logZ"]>0 else "down"
                    roots.append(row)
    write("population.csv",grid)
    pulse_bounds(grid)
    if roots:
        for v in roots:
            c,o,m = v["case"],v["offset_dex"],v["logM"]
            v['logM_order91'] = brentq(lambda u:evaluate(u,o,c,n=91)['slope_logZ'],
                                       max(9,m-.05),min(11,m+.05),xtol=1e-7)
        checks.append(dict(check="root log mass max abs order 91",
                           error=max(abs(r['logM']-r['logM_order91']) for r in roots),
                           limit=.01))
        write("roots.csv",roots)
    compare = [v for v in grid if v["logM"] in (9.,10.,11.)] + roots
    for n,h in ((91,.001),(61,.0005)):
        alt = [evaluate(v['logM'],v['offset_dex'],v['case'],n=n,h=h) for v in compare]
        for key in ('slope_logZ','sigma_logZ_dex'):
            err = max(abs(v[key]-b[key]) for v,b in zip(compare,alt))
            checks.append(dict(check=f"{key} max abs n={n},h={h}",error=err,limit=.003))
    write("checks.csv",checks)
    print(len(grid),"states",len(roots),"sign changes",checks)
    assert all(r['error'] < r['limit'] for r in checks)


if __name__ == "__main__":
    main()
