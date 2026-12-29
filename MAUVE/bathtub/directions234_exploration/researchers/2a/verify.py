"""D2A. Pure synthetic checks in Gyr and solar masses per square parsec."""
import csv
from pathlib import Path
from math import exp, expm1, log

import numpy as np
from numpy.polynomial import Polynomial
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parent
G, S, k, q, c = 10., 50., .5, .003, .6


def save(name, rows):
    with (ROOT / name).open("w", newline="") as stream:
        writer = csv.DictWriter(stream, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def moments(t, b):
    d = b-k
    a = expm1(d*t)/d if d else t
    i = (a-t)/d if d else t*t/2
    if abs(d*t) < 1e-4:
        i = t*t*(.5 + d*t*(1/6 + d*t*(1/24 + d*t/120)))
    return a, i, expm1(b*t)/b if b else t


def bound(z, initial, donor, b, stars):
    """Unknown duration. Requires initial >= donor, z > donor, z != initial."""
    m, h, cap = (z-initial)/q, (initial-donor)/q, 1+stars/(c*G)
    assert h >= 0 and m+h > 0 and m != 0 and b >= 0
    start = max(m, 0.)
    if exp(k*start) > cap:
        return None

    def derive(t):
        a, i, total = moments(t, b)
        rate = (t-m)/(i+h*a) if t else np.inf
        slope = i+h*a-(t-m)*(a+h*exp((b-k)*t))
        cost = rate*total + (1-rate*a)*exp(k*t) if t else 1.
        return rate, slope, cost

    # At either end of the monotone branch the derivative changes sign,
    # the saturated history has zero retained gas, or the stellar cap binds.
    sign = 1 if m > 0 else -1

    def margin(t):
        a, i, _ = moments(t, b)
        _, slope, cost = derive(t)
        return min(sign*slope, cap-cost, m+h-t+i/a if t else m+h)

    stop = max(start+0.1, .1)
    while margin(stop) > 0.:
        stop *= 1.5
    t = brentq(margin, start, stop, xtol=1.e-14)
    f, slope, cost = derive(t)
    a, _, _ = moments(t, b)
    retained = 1-a*f
    assert retained >= -1.e-12
    return t, G*f, max(0., retained), binding_constraint(cost, slope, cap)


def binding_constraint(cost, slope, cap):
    if abs(cap-cost) < 1.e-9:
        return "stellar_mass"
    return "oxygen_extremum" if abs(slope) < 1.e-9 else "all_supplied"


def check_witness(t, b, phi, z, z0, p, s):
    a, _, total = moments(t, b)
    g0 = (G-phi*a)*exp(k*t)
    s0 = s-c*(g0-G+phi*total)
    assert min(g0, s0) > -1.e-9 and max(z0, p)+q*t < 1

    def rhs(u, values):
        gas, oxy, locked = values
        supply = phi*exp(b*(t-u))
        return [supply-k*gas, p*supply+q*gas-k*oxy, c*k*gas]

    sol = solve_ivp(rhs, [0, t], [g0, z0*g0, s0],
                    method="DOP853", rtol=2.e-12, atol=2.e-14)
    assert sol.success
    err = max(abs(sol.y[:, -1]-[G, G*z, s]))
    assert err < 2.e-9
    return g0, s0, err


def scan(z, z0, p, b, s):
    """Independent direct age grid, no use of derivative or onset search."""
    t = np.linspace(1.e-5, 8., 800000)
    d = b-k
    a = np.expm1(d*t)/d if d else t
    mean = t - (a-t)/(d*a) if d else t/2
    total = np.expm1(b*t)/b if b else t
    x = (z0+q*t-z)/(z0+q*t-p-q*mean)
    stars = c*G*((1-x)*np.exp(k*t)+x*total/a-1)
    eligible = (x >= 0) & (x <= 1) & (stars <= s)
    rates = G*x[eligible]/a[eligible]
    if not len(rates):
        return None
    return (max if z > z0 else min)(rates)


def checks():
    table = []
    for s in (1., 5., S):
        for z, z0, p in ((.006,.004,.002), (.006,.004,.004), (.004,.006,.002)):
            for b in (0., .25, .5, 1., 2.):
                result = bound(z, z0, p, b, s)
                grid = scan(z, z0, p, b, s)
                obj = dict(stellar=s, oxygen=z, initial_limit=z0, donor_limit=p,
                           b=b, direction="upper" if z > z0 else "lower")
                if result is None:
                    assert grid is None
                    obj.update(status="infeasible", onset=None, rate=None, retained=None,
                               grid=grid, absolute_error=None, ode_error=None)
                else:
                    t, rate, retained, status = result
                    err = check_witness(t, b, rate, z, z0, p, s)[2]
                    assert abs(rate-grid) < .001
                    obj.update(status=status, onset=t, rate=rate, retained=retained,
                               grid=grid, absolute_error=abs(rate-grid), ode_error=err)
                table.append(obj)
    save("bounds.csv", table)

    fixed = []
    for phi in (2., 12.):
        t, b, p, z = .5, .5, .002, .006
        x = t*phi/G
        z0 = (z-x*(p+q*t/2))/(1-x)-q*t
        g0, s0, err = check_witness(t, b, phi, z, z0, p, S)
        fixed.append(dict(phi=phi, gas0=g0, stars0=s0, oxygen0=z0, gas=G, stars=S,
                          sfr=G/2, oxygen=z, gas_slope=phi-k*G, oxygen_slope=q-(z-p)*phi/G,
                          ode_error=err))
    save("twins.csv", fixed)

    # Non-exponential histories preserve all three independent moments.
    poly = Polynomial([0, 1])**3 * Polynomial([1, -1])**3
    perturb = poly.deriv(3)-2*k*poly.deriv(2)+k*k*poly.deriv()
    slope = perturb.deriv()
    extrema = [0., 1., *(r.real for r in slope.deriv().roots()
                         if abs(r.imag) < 1.e-12 and 0 < r.real < 1)]
    amp = .9 / max(abs(slope(r)) for r in extrema)
    pairs = []
    for sign in (-1, 1):
        def history(age):
            return 2 + age + sign*amp*perturb(age)
        moments3 = [quad(lambda u: fn(u)*history(u), 0, 1)[0]
                    for fn in [lambda a: 1, lambda a: exp(-k*a), lambda a: a*exp(-k*a)]]
        pairs.append(dict(phi=history(0), min_history_derivative=min(1+sign*amp*slope(r) for r in extrema),
                          total=moments3[0], surviving=moments3[1], first_moment=moments3[2]))
    assert np.allclose(list(pairs[0].values())[2:], list(pairs[1].values())[2:], rtol=0, atol=1.e-12)
    save("history.csv", pairs)

    widths = []
    for t in (.02, .5, 1.):
        for dex in (0., .01, .03, .05):
            zlo, zhi = .006*10**(-dex), .006*10**dex
            supplied = .002+q*t/2
            low, high = .006+q*t, .008+q*t
            lo = max(0., (low-zhi)/(low-supplied))
            hi = min(1., (high-zlo)/(high-supplied))
            widths.append(dict(time=t, dex=dex, supplied_oxygen=supplied, initial_min=.006,
                               initial_max=.008, lower=G*lo/t, upper=G*hi/t,
                               mass_only_upper=G/t, equal_initial_gap=q*t/2,
                               equal_initial_dphi_per_dex=G*.006*log(10)/(t*q*t/2)))
    save("intervals.csv", widths)

    # A single shared zero-point error on the two measured abundances gives
    # two stress tests. Independent opposing errors give a worst-case margin.
    pairs = []
    for b in (0., .25, .5, 1., 2.):
        for dex in (0., .01, .03, .05):
            for tag, a_sign, b_sign in (("independent", -1, 1),
                                        ("shared_plus", 1, 1), ("shared_minus", -1, -1)):
                upper = bound(.006*10**(a_sign*dex), .004, .002, 0., S)[1]
                lower = bound(.004*10**(b_sign*dex), .006, .002, b, S)[1]
                pairs.append(dict(b_max=b, uncertainty_dex=dex, test=tag, upper_A=upper,
                                  lower_B=lower, minimum_difference=lower-upper,
                                  ordering_guaranteed=lower > upper))
    save("ranks.csv", pairs)

    # Smooth bounded histories with slopes of either sign relative to exponential.
    rng = np.random.default_rng(2342)
    random_rows = []
    for sign in (-1, 1):
        for _ in range(300):
            t, b, a0, w, x = rng.uniform(.05, 2), rng.uniform(0., 2.), rng.uniform(.05, .95), rng.uniform(1, 6), rng.uniform(.01, .99)
            def shape(age):
                return exp(b*age)*(1+sign*a0*np.sin(w*age)**2)
            a = quad(lambda u: shape(u)*exp(-k*u), 0., t)[0]
            mean = quad(lambda u: u*shape(u)*exp(-k*u), 0., t)[0]/a
            total = quad(shape, 0., t)[0]
            z0, p = (.004, .002) if sign == 1 else (.006, .002)
            z = (1-x)*(z0+q*t)+x*(p+q*mean)
            if sign*(z-z0) <= 0:
                continue
            s = c*G*((1-x)*exp(k*t)+x*total/a-1)+rng.uniform(0, 3.)
            rate = G*x/a
            endpoint = bound(z,z0,p,b,s)[1]
            assert sign*(endpoint-rate) > -1.e-9
            random_rows.append(dict(direction="upper" if sign == 1 else "lower",
                                    time=t, b=b, modulation=a0, frequency=w, fraction=x,
                                    stellar=s, oxygen=z, present_rate=rate, bound=endpoint))
    assert len(random_rows) > 100
    save("bounded_histories.csv", random_rows)
    print("Verified", len(table), "bound scenarios and", len(random_rows), "non-exponential histories")


if __name__ == "__main__":
    checks()
