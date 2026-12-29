"""D2B counterexamples. Units of pc, solar masses and Gyr. No observational fits."""
import csv
from fractions import Fraction
from math import comb, exp
from pathlib import Path

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.linalg import expm

OUT = Path(__file__).resolve().parent
R, eta, tau, y = .4, .4, 2., .01
b = (1-R+eta)/tau
lock = (1-R)/tau
production = lock*y
rows = []


def linear(k, d):
    # States are atomic gas, molecular gas, locked stellar mass,
    # atomic oxygen, molecular oxygen. Outflows are well mixed.
    return np.array([[-k, d, 0, 0, 0], [k, -d-b, 0, 0, 0],
                     [0, lock, 0, 0, 0], [0, 0, 0, -k, d],
                     [0, production, 0, k, -d-b]])


def check(name, T, state0, target, flux, start=0.):
    def rhs(t, state):
        h, m, stars, oh, om = state
        f, d = flux(t, h, m)
        h2gain = f - d
        oxygen = f*oh/h - d*om/m
        return np.array([-h2gain, h2gain-b*m, lock*m, -oxygen, oxygen+production*m-b*om])

    def integrate(t0, t1, initial):
        return solve_ivp(rhs, (t0, t1), initial, method="DOP853", rtol=3e-13,
                         atol=1e-14, max_step=(t1-t0)/40, dense_output=True)

    middle = integrate(0, start, state0).y[:, -1] if start else state0
    sol = integrate(start, T, middle)
    assert sol.success
    last = sol.y[:, -1]
    err = np.max(abs(last - target))
    assert err < 2.e-10
    points = np.linspace(start, T, 1001)
    h, m, stars, oh, om = sol.sol(points)
    f, d = flux(points, h, m)
    assert min(h.min(), m.min(), stars.min(), (oh/h).min(), (om/m).min()) > 0
    assert max((oh/h).max(), (om/m).max()) < 1
    assert min(np.min(f), np.min(d)) >= 0
    h, m, stars, oh, om = last
    f, d = flux(T, h, m)
    deriv = rhs(T, last)
    assert abs(sum(deriv[:3])+eta*m/tau) < 1.e-11
    assert abs(sum(deriv[3:]) - (production*m-b*om)) < 1.e-11
    h0, m0, s0, oh0, om0 = state0
    recovered = ""
    if name.startswith(("initial_", "composition_", "exposure_")):
        # Equation (5) with an independent nonuniform lookback kernel.
        def moment(fn):
            return quad(lambda v: 2*v*fn(v)/T**2, 0, T, epsabs=1.e-13)[0]
        mean_sfr = moment(lambda v: sol.sol(T-v)[1]/tau)
        recovered = ((m*moment(lambda v: exp(b*v)) - tau*mean_sfr)/
                     moment(lambda v: exp(b*v)*v))
        assert abs(recovered-f) < 1.e-10
    rows.append(dict(case=name, exposure_Gyr=T, HI0=h0, H20=m0, stars0=s0,
                     Z_HI0=oh0/h0, Z_H20=om0/m0, HI=h, H2=m, stars=stars,
                     oxygen_HI=oh, oxygen_H2=om, Z_HI=oh/h, Z_H2=om/m, SFR=m/tau,
                     formation=f, destruction=d, net=f-d, dH2_dt=deriv[1],
                     dZ_H2_dt=(deriv[4]-om/m*deriv[1])/m,
                     dZ_HI_dt=(deriv[3]-oh/h*deriv[0])/h,
                     boxcar10Myr_SFR=(stars-middle[2])/(1-R)/(T-start) if start else "",
                     formation_from_weighted_sfr=recovered,
                     max_abs_propagation_error=err))


def one_way(name, T, f, z, za):
    retained = 10 - T*f
    m0 = retained*exp(b*T)
    z0 = (10*z - T*f*(za+production*T/2))/retained - production*T
    h, h0 = f/b, f/b*exp(b*T)
    s0 = 200 - lock*(h0+m0-h-10)/b
    init = np.array([h0, m0, s0, h0*za, m0*z0])
    final = np.array([h, 10, 200, h*za, 10*z])
    np.testing.assert_allclose(expm(linear(b, 0)*T)@init, final, atol=1e-12, rtol=1e-13)
    check(name, T, init, final, lambda t,h,m: (b*h, 0.))


for f in (4, 10):
    one_way(f"initial_{f}", .2, f, .006, .003)
    za = (.06 - (10-.2*f)*(.0056+production*.2))/(.2*f) - production*.1
    one_way(f"composition_{f}", .2, f, .006, za)
    assert abs(rows[-1]["Z_H20"]-.0056) < 1.e-14

t1, t2 = .1, .2
r1, r2 = 10.4*exp(-b*t1), 10.4*exp(-b*t2)
offset = production/2*(t2*(10+r2) - t1*(10+r1))/(r1-r2)
for T, retained in [(t1, r1), (t2, r2)]:
    z = .003 + (retained*offset + production*T/2*(10+retained))/10
    one_way(f"exposure_{T}", T, (10-retained)/T, z, .003)
    assert abs(rows[-1]["H20"]-10.4) < 1.e-12
    assert abs(rows[-1]["Z_H20"]-.003-offset) < 1.e-14
assert abs(rows[-1]["Z_H2"]-rows[-2]["Z_H2"]) < 1.e-14

for f,d in [(8,4), (8,12), (14,10)]:
    T = .04
    final = np.array([10., 10., 200., .03, .06])
    init = expm(-linear(f/10, d/10)*T)@final
    assert (init > 0).all() and init[3] < init[0] and init[4] < init[1]
    check(f"exchange_{f}_{d}", T, init, final, lambda t,h,m: (f*h/10, d*m/10))


# Exact positivity certificate using the degree 10 Bernstein basis on [0,1].
# D^3 P + 2u D^2 P + u^2 D P with u=b*0.01 and P=x^4(1-x)^3.
u = Fraction(1,200)
derivatives = [[0,0,0,0,1,-3,3,-1]]
for j in range(3):
    derivatives.append([i*c for i,c in enumerate(derivatives[-1]) if i])
power = [sum(c*p[j] for p,c in zip(derivatives[1:], (u*u,2*u,1)) if j<len(p))
         for j in range(7)]
bernstein = [sum(power[j]*Fraction(comb(i,j),comb(10,j)) for j in range(min(6,i)+1))
             for i in range(11)]
assert min(bernstein) >= -6 and max(bernstein) <= 6

T, width = .04, .01
init = np.array([12., 10., 200., .036, .06])
# Evolve reference M, O_m, S and H with a constant driving term, not k H.
generator = np.zeros((6,6))
generator[:5,:5] = linear(0,0)
generator[:,5] = [-6,6,0,-.018,.018,0]
target = (expm(T*generator)@np.r_[init,1])[:5]
for sign in (-1,1):
    def varying(t,h,m):
        x = np.clip((t-(T-width))/width, 0, 1)
        fluctuation = np.polynomial.polynomial.polyval(x, np.array(power,dtype=float))/2
        return 6 + sign*fluctuation, 0.
    check(f"variable_{sign:+}", T, init, target, varying, start=T-width)
assert abs(rows[-1]["boxcar10Myr_SFR"]-rows[-2]["boxcar10Myr_SFR"]) < 1.e-9
assert abs(rows[-1]["formation"]-3)+abs(rows[-2]["formation"]-9) < 1.e-10

with (OUT/"histories.csv").open("w", newline="") as out:
    writer = csv.DictWriter(out, fieldnames=rows[0])
    writer.writeheader()
    writer.writerows(rows)
print(len(rows), "histories checked, max propagation error",
      max(r["max_abs_propagation_error"] for r in rows))
