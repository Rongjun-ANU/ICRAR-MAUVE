"""PI independent checks using exported moments, spectra, ranks and fluxes."""
from physics import ROOT, write
import numpy as np
import pandas as pd
from scipy.integrate import quad
from scipy.linalg import solve_continuous_lyapunov
from scipy.optimize import minimize_scalar
from scipy.special import j0, j1
from math import exp, log, pi

checks=[]
def read(name): return pd.read_csv(ROOT/'researchers'/(name+'.csv'))
def check(name,delta,limit):
    vals=np.asarray(delta)
    err=np.abs(vals).max()
    checks.append(dict(test=name,n=vals.size,max_abs=float(err),tolerance=limit))
    assert np.isfinite(err) and err<=limit,(name,err)

# Upper witness via direct integration of eq. 13 and unconstrained optimization.
# The result is admissible only after both mass and stellar tests.
def upper(T,Z):
    return (.004+.003*T-Z)/quad(lambda u:(.002+.003*(T-u))*exp(-.5*u),0,T)[0]
margin=[]
for row in read("2a/ranks").query("b_max==0.5 and test=='independent'").itertuples():
    Z=.006*10**(-row.uncertainty_dex)
    ZB=.004*10**row.uncertainty_dex
    res=minimize_scalar(lambda t:-upper(t,Z),bounds=((Z-.004)/.003,12.),method='bounded')
    T=res.x
    retained=1+res.fun*quad(lambda u:exp(-.5*u),0,T)[0]
    assert retained>=0 and 6*(retained*exp(.5*T)-res.fun*T-1)<50
    margin += [row.upper_A+10*res.fun,row.lower_B-.015/(ZB-.002)]
check("2A age-free bounds at four errors",margin,1e-9)
bounds=read("2a/bounds").dropna(subset=['rate'])
oxygen=[]
for row in bounds.itertuples():
    T=row.onset
    O=(row.initial_limit+.003*T)*row.retained
    O+=row.rate/10*quad(lambda u:exp((row.b-.5)*u)*(row.donor_limit+.003*u),0,T)[0]
    oxygen.append(row.oxygen-O)
check('2A attainable oxygen',oxygen,2e-13)
# Independently reconstruct end conditions from the integral Green functions
# for the last 10 Myr. Supply uses analytic derivatives of the test pulse.
p=np.poly1d([-1,3,-3,1,0,0,0,0])
h=p.deriv(3)+.01*p.deriv(2)+.005**2*p.deriv(1)
assert abs(h(1)+6)<1e-10
check("2B vanishing supply moments",
      [quad(lambda t:h(t)*f(t),0,1)[0] for f in [lambda t:1,lambda t:exp(.005*t),
                                                  lambda t:t*exp(.005*t)]],1e-11)
hist=read('2b/histories').set_index('case')
for name,keys in [('variable_', ['-1','+1']),('exchange_', ['8_4','8_12'])]:
    s=hist.loc[[name+k for k in keys]]
    cols=['H2','HI','stars','oxygen_H2','oxygen_HI','SFR']
    cols+=['boxcar10Myr_SFR'] if name=='variable_' else ['dZ_H2_dt']
    check('2B matched '+name,s[cols].diff().iloc[1].values,1e-10)
check('2B temporal inversion',(hist.formation_from_weighted_sfr-hist.formation).dropna(),1e-10)
centres=read('2b/beam_grid')
for r in read('2b/support').itertuples():
    eligible=centres[(centres.galaxy==r.galaxy)&(centres.usable>=.9)&(centres.I21>=3*centres.error)&(centres.error>0)]
    check('2B beams '+r.galaxy,[len(eligible)-r.detected,(eligible.strict>=.5).sum()-r.strict50,
           (eligible.strict>=.9).sum()-r.strict90],0)

# State-space covariance in units tau=1. Recompute all gross and net cases.
covs=[]
for r in read('3a/baseline').itertuples():
    k1,k2=r.tau_Myr/r.supply_Myr,r.tau_Myr/r.eff_Myr
    A=np.array([[-k1,0,0,0],[0,-k2,0,0],[1,-r.c,-1,0],[-1,1,1,-1]])
    C=solve_continuous_lyapunov(A,-np.diag([2*r.Vp*k1,2*r.q*k2,0,0]))
    s=np.array([0,1,1,0])
    covs.extend([C[2,2]-1,C[3]@s-r.actual,(s-[1,0,0,0])@C@s-r.target])
check('3A Lyapunov covariance from tabulated physical inputs',covs,1e-8)
# Angle substitution v = tan(theta) makes the one-way cross term
# |v(v^2-1)|/(1+v^2)^2 times the geometric mean spectrum smooth on each half.
limits=[]
for r in read('3a/baseline').query('x==8 and c==1').itertuples():
    a,b=r.supply_Myr/r.tau_Myr,r.eff_Myr/r.tau_Myr
    def bound(theta):
        u,t=np.cos(theta),np.sin(theta)
        return 2*np.sqrt(r.Vp*r.q*a*b)/pi*abs(u*t*(u*u-t*t))/np.hypot(u,a*t)/np.hypot(u,b*t)
    radius=quad(bound,0,pi/2,points=[pi/4],epsabs=1e-12,epsrel=1e-12)[0]
    limits.extend([r.actual-radius-r.phase_min,r.actual+radius-r.phase_max])
assert len(limits)==4
check('3A one-way cross-spectrum bounds',limits,1e-9)
witness=read("3a/phase_witness")
check("3A joint instantaneous laws",witness.iloc[:,1:16].values-witness.iloc[0,1:16].values,1e-12)
check('3A cross phase sign',witness.z_s+.12*witness.phase_sign,1e-12)
# Exact finite-sample rank calculation using tied weights
x,y,t,w=np.array([[1,1,3,2,4,1],[1,2,3,3,3,4],[1,1,1,2,3,1],[1,4,6,4,3,2]],float)
w/=w.sum()
def centred(v): return .5*np.sign(v[:,None]-v)@w
u=centred(x/y)
num=[]
for k in np.arange(1,50)/4:
    s=(k*x+y)/t
    rhs=4*w@(u*centred(s))
    lhs=w@((u[:,None]-u)*np.sign(s[:,None]-s))@w
    num.append(lhs)
    assert abs(rhs-lhs)<1e-13
assert min(np.diff(num))>=-1e-12
check('3B sign monotonicity with ties',np.minimum(np.diff(num),0),1e-12)
r=read('3b/profiles')
check("3B pooled rank decomposition",r.rho-r.within-r.between,1e-11)
f=read("3b/figure5")
public=read("3b/public_arxiv")
check("3B archived vs published",f[f['sample']=='manuscript_zip'][['x','rho']].values-public[['x','rho']].values,2e-6)
check("3B live vs saved extended",r[r['sample']=='pooled'][['x','rho']].values-f[f['sample']=='extended'][['x','rho']].values,2e-6)
for name,group in r.groupby('sample'):
    if name.endswith('_common') or name in ('pooled','secure','secure_fixed'):
        assert len(group)==6

# Check age inversion and arbitrary delivery bounds at paired gas medians.
m=read("4a/population")
a=np.select([m.case=='FIRE_R40',m.case=='FIRE_R46'],[.60,.54],.56)
A=a+m.eta
G=A/(a*(m.HI_Mstar+m.H2_Mstar))
G=np.where(m.case=='FIRE_H2',A/(a*m.H2_Mstar),G)
G=np.where(m.case=='FIRE_HI',A/(a*m.HI_Mstar),G)
stage=A*m.SFE_Gyr_inv*m.ideal_age_at_medians_Gyr
check("4A back-substitution of ages",stage/(-np.expm1(-stage))-1-G,1e-9)
check("4A lower age floor",10**m.logM/(1e9*a*m.SFR_Msun_yr)-m.min_ideal_age_Gyr,1e-9)
U=A*m.SFE_Gyr_inv*13.8
ok=m.any_inflow_low_Z_y.notna()
check("4A sharp lower",(a/A*U*G/np.expm1(U)-m.any_inflow_low_Z_y)[ok],1e-10)
check("4A sharp upper",(a/A*np.log1p(G)-m.any_inflow_high_Z_y)[ok],1e-10)
roots=read('4a/roots')
assert (roots.ideal_age_at_medians_Gyr>13.8).sum()==8
# Fourier-Bessel integration of covariance weights of Gaussian kernels,
# independently of the real-space quadrature used in the disc study.
diff=[]
for row in read("4b/coherence").itertuples():
    L=row.ell_over_hs
    if not 0<L<np.inf: continue
    trans=lambda k:L**2*k*exp(-.5*(L*k)**2)/(1+k*k)**1.5
    def partial(k):
        return quad(lambda r:r*exp(-r)*j0(k*r),0,row.x,epsabs=1e-12)[0]
    J=quad(lambda k:trans(k)*partial(k),0,12/L,epsabs=1e-12)[0]
    V=quad(lambda k:trans(k)/(1+k*k)**1.5,0,12/L,epsabs=1e-12)[0]
    diff.extend([J-row.J,V-row.V,(.001+row.deltaZ)*J/V-.0005-row.deltaZ*row.high_fraction])
check("4B independent Hankel moments",diff,1e-9)
d=read("4b/line_sums")
i=np.log10(d.o3)-np.log10(d.hb)-np.log10(d.n2)+np.log10(d.ha)
y=np.log10(d.n2/(d.s1+d.s2))+.264*np.log10(d.n2/d.ha)
check("4B recalibrate six summed lines M13",d.M13-8.533+.214*i,1e-10)
check("4B recalibrate six summed lines D16",d.D16-8.77-y-.45*(y+.3)**5,1e-10)
write("audit",checks)
print(len(checks),"independent PI checks passed")
