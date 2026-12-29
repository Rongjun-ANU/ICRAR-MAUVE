"""Independent PI checks. Time and gas in reference units."""
import csv
from itertools import product
from pathlib import Path
from math import exp, log, log10, sqrt, pi, asin
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq
from scipy.linalg import solve_continuous_lyapunov

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT/'tables'
OUT.mkdir(exist_ok=True)

def write(name, rows):
    with (OUT/(name+'.csv')).open('w', newline='') as stream:
        out = csv.DictWriter(stream, rows[0].keys())
        out.writeheader()
        out.writerows(rows)

def supply():
    # Integrate physical oxygen, not the transformed variable in the proof.
    def gas(t): return 1+.25*np.cos(t)+.08*np.sin(2*t)
    def sfr(t): return gas(t)*(1+.2*np.sin(t+.4))
    def rate(t): return sfr(t)-.25*np.sin(t)+.16*np.cos(2*t)
    k, zin = .004, .002
    def rhs(t, o):
        return zin*rate(t)+sfr(t)*(k-o/gas(t))
    def solve(o, times):
        return solve_ivp(rhs, (0,2*pi), [o], method='DOP853', rtol=2e-13,
                         atol=1e-16, t_eval=times).y[0]
    o = solve(0,[2*pi])[0]/(1-exp(-2*pi))
    n = 32768
    t = (np.arange(n)+.5)*(2*pi/n)
    G,S,P = gas(t),sfr(t),rate(t)
    Z = solve(o,t)/G
    U = G*(Z-zin)/k
    du = S*(1-U/G)
    assert min(P)>0 and min(Z)>0 and max(Z)<1
    rows=[]
    for sample, use in [('full', t>0),('first half',t<pi)]:
        def m(x): return np.mean(x[use])
        def w(x): return m(S*x)/m(S)
        for test, weight, dHdu in [
            ('all',np.ones(n),0*U), ('G',G,0*U), ('U',U,G),
            ('high U',np.exp(4*(U-1)),4*G*np.exp(4*(U-1))),
            ('low U', np.exp(-4*(U-1)),-4*G*np.exp(-4*(U-1))),
            ('G times U',G*U,.5*G**2)]:
            truth=m(P*weight)/m(weight)
            inferred=m(S*weight-du*dHdu)/m(weight)
            rows.append(dict(sample=sample,weight=test,true_rate=truth,stationary_rate=inferred,
                bias=inferred-truth,weighted_mean_z=w(Z),weighted_cov_z_g=w(Z*G)-w(Z)*w(G),
                negative_square=-k*m(S/G*(G-U)**2)/m(S),min_supply=min(P)))
            if sample=='full':
                assert abs(truth-inferred)<1e-11
                assert abs(w(Z)-zin-k)<1e-13
                assert abs(w(Z*G)-w(Z)*w(G)-rows[-1]['negative_square'])<1e-13
    write('stationarity',rows)
    write('period', [dict(time=t[i],gas=G[i],excess_column=U[i],sfr=S[i],supply=P[i],
        abundance=Z[i]) for i in range(0,n,32)])

def W(r): return r/(2*(1+r)**2)

def response():
    rows=[]
    for rp,re,p,e in [(1,1,2,1),(9,1,10/9,1)]+[(r,.0084,1,1) for r in [.01,.1,1,10,100]]:
        A=np.array([[-1/rp,0,0,0],[0,-1/re,0,0],[1,-1,-1,0],[-1,1,1,-1]])
        C=solve_continuous_lyapunov(A,-np.diag([2*p/rp,2*e/re,0,0]))
        s=np.array([0,1,1,0])
        actual=C[3]@s
        target=(s-[1,0,0,0])@C@s
        assert abs(actual-e*W(re)+p*W(rp))<1e-12
        assert abs(C[3,2]+C[3,3])<1e-12
        assert abs(target-e/(1+re))<1e-12
        rho=actual/sqrt(C[3,3]*(s@C@s))
        rows.append(dict(Tphi_over_tau=rp,Te_over_tau=re,var_phi=p,var_eff=e,var_g=C[2,2],
            var_s=s@C@s,cov_gs=C[2]@s,target_cov=target,cov_zg=C[3,2],var_z=C[3,3],
            actual_cov=actual,pearson=rho,gaussian_spearman=6/pi*asin(rho/2)))
    for key in ('var_g','var_s','cov_gs'):
        assert abs(rows[0][key]-rows[1][key])<1e-12
    assert rows[0]['actual_cov']<0<rows[1]['actual_cov']
    write('driver_checks',rows)
    data=[]
    for st,eff,tco,a,ratio in product([81,56,106],[5.25,2.75,7.75],[16,11,22],
                                    [1,.6,2],[.5,1,2,4,8]):
        re=tco*eff*a*1e-4
        c=ratio**2*W(re)
        if c<.125:
            lo=4*c/(1-4*c+sqrt(1-8*c))
            hi=1/lo
            assert abs(c-W(lo))+abs(c-W(hi))<1e-13
            roots=[log10(st*1e6*u) for u in (lo,hi)]
        else:
            roots=['','']
        data.append(dict(transition_pc2=st,eff_per_1e10yr=eff,cloud_myr=tco,loss=a,
            rms_ratio=ratio,Te_over_tau=re,positive_term=c,critical_rms=sqrt(.125/W(re)),
            downward_log_density=roots[0],upward_log_density=roots[1],
            topology='two' if c<.125 else 'tangent' if c==.125 else 'positive'))
    write('clock_sensitivity',data)
    write('clock_curves',[dict(log_density=d,rms_ratio=r,
        eff_term=r**2*W(.0084),supply_term=W(10**(d-6)/81),
        covariance=r**2*W(.0084)-W(10**(d-6)/81))
        for r in [.5,1,2,4,8] for d in np.linspace(5,11,481)])

if __name__=='__main__':
    supply()
    response()
