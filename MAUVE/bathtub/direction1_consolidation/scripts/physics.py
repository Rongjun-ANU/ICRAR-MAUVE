"""Direction 1. Gyr, pc^-2 gas columns, yr^-1 kpc^-2 SFR, total metal fractions."""
from dataclasses import dataclass, replace, asdict
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.special import exprel

ROOT = Path(__file__).resolve().parents[1]
TABLES = ROOT / "tables"
ASSETS = ROOT.parent / "assets"
sys.path.insert(0, str(ASSETS/"20261222_chemical_visibility"))
from verify_visibility import Emission, SFR_INITIAL

def line_limit(old=4e8, mode="strict"):
    return max(Emission(old=old).limits(mode).values()) * SFR_INITIAL

LIMIT = line_limit()
BALMER = max(Emission().limits()[k] for k in ("Ha", "Hb")) * SFR_INITIAL

@dataclass(frozen=True)
class Region:
    hi: float = 8.
    h2: float = 4.
    dep: float = 1.
    conv: float = 2.
    strip: float = 4.
    eta: float = .9
    ret: float = .4
    yield_locked: float = .010
    z0: float = .014
    f: float = .95

    @property
    def loss(self):
        return (1-self.ret+self.eta)/self.dep

    @property
    def enrich(self):
        return self.yield_locked*(1-self.ret)/self.dep

    @property
    def supply(self):
        return self.hi/self.conv

def moments(t, delta):
    """Integrals of exp(delta*u) with weights 1 and t-u, including delta=0."""
    x = delta*t
    first = exprel(x)
    second = np.where(abs(x)<.002,
                      .5+x*(1/6+x*(1/24+x*(1/120+x/720))),
                      (first-1)/np.where(x==0,1.,x))
    return t*first,t*t*second

def state(p,t,stripped=True,pulse=None,*,supply_z=None):
    """Linear budgets. Use supply_z for an absolute metal
    fraction independent of the initial abundance, including when z0 is zero.
    A finite episode only switches off direct HI removal.
    """
    t = np.asarray(t,float)
    u = t if pulse is None else np.minimum(t,pulse)
    rate = 1/p.conv+(p.strip if stripped else 0.)
    first,second = moments(u,p.loss-rate)
    if pulse is not None:
        late1,late2 = moments(t-u,p.loss-1/p.conv)
        factor = np.exp((p.loss-rate)*u)
        second = second+(t-u)*first+factor*late2
        first = first+factor*late1
    added = p.supply*first
    total = p.h2+added
    surv = np.exp(-p.loss*t)
    mass = total*surv
    hi = p.hi*np.exp(-rate*u-(t-u)/p.conv)
    memory = np.divide(p.h2,total,out=np.full_like(total,np.nan),where=total>0)
    age = np.divide(p.h2*t+p.supply*second,total,
                    out=np.full_like(total,np.nan),where=total>0)
    original = (p.z0*(p.h2+p.f*added) if supply_z is None else
                p.z0*p.h2+supply_z*added)
    metals = surv*(original+p.enrich*(p.h2*t+p.supply*second))
    z = np.divide(metals,mass,out=np.full_like(metals,np.nan),where=mass>0)
    return dict(hi=hi,h2=mass,sfr=mass/(1000*p.dep),metals=metals,
                z=z,retained=memory,age=age)

def compare(p,t,pulse=None):
    a,b = (state(p,t,branch,pulse) for branch in (False,True))
    rec = dict(time=t)
    for suffix,res in [('A',a),('B',b)]:
        for k,v in res.items():
            rec[k+'_'+suffix]=v
        rec['balmer_'+suffix]=res['sfr']>=BALMER
        rec['strict_'+suffix]=res['sfr']>LIMIT
    for k in ['sfr','h2','metals','z']:
        start = dict(sfr=p.h2/(1000*p.dep),h2=p.h2,metals=p.h2*p.z0,z=p.z0)[k]
        for branch,end,ref in [('A',a[k],start),('B',b[k],start),('BA',b[k],a[k])]:
            rec['dex_'+k+'_'+branch]=np.log10(end/ref)
    return rec

def boundary(p,t,branch,eps):
    """Allowed supply ratio in [0,1.2] via two affine inequalities. NaN = empty."""
    def coefficients(s):
        return s['retained']+p.enrich*s['age']/p.z0,1-s['retained']
    a,b = [coefficients(state(p,t,i)) for i in (False,True)]
    num,den = (b,a) if branch=='BA' else (a if branch=='A' else b,(1.,0.))
    lo,hi = np.zeros_like(t,dtype=float),np.full_like(t,1.2,dtype=float)
    for left,right in [(num,den),(den,num)]:
        slope=left[1]-10**eps*right[1]
        rhs=10**eps*right[0]-left[0]
        root=rhs/np.where(slope==0,1.,slope)
        lo=np.where(slope<0,np.maximum(root,lo),lo)
        hi=np.where(slope>0,np.minimum(root,hi),hi)
        hi=np.where((slope==0)&(rhs<=0),-1.,hi)
    return np.where(hi>lo,lo,np.nan),np.where(hi>lo,hi,np.nan)

def crossing(p,branch,depth,end=3):
    """Monotone matched loss or one downward crossing after a possible rise."""
    def loss(t):
        def gas(strip):
            return p.h2+p.supply*t*exprel((p.loss-1/p.conv-strip)*t)
        ratio = gas(p.strip)/gas(0) if branch=='BA' else (
            gas(0 if branch=='A' else p.strip)*np.exp(-p.loss*t)/p.h2)
        return -np.log10(ratio)
    lower,upper = 0.,float(end)
    for _ in range(45):
        mid = (lower+upper)/2
        under = loss(mid)<depth
        lower,upper = np.where(under,mid,lower),np.where(under,upper,mid)
    return np.where(loss(end)>=depth,upper,np.nan)

CASES = dict(reference=Region(),poor=Region(f=.5),equal=Region(f=1.),
             rich=Region(f=1.2),balanced_gas=Region(hi=12.),
             oversupply=Region(h2=2.),slow=Region(dep=2.),
             inner=Region(h2=20.),low_yield=Region(yield_locked=.005),
             stellar_yield=Region(ret=.466,yield_locked=.049),
             constant=Region(eta=1.4,strip=.5,f=1-.006/.014),
             weak_absolute=Region(eta=1.4,strip=.5,f=.65,hi=7.),
             low_contrast=Region(hi=10.,h2=2.,conv=1.,dep=2.,eta=1.4,strip=6.,f=.9))
DEPTHS=(.3,.5,1.)
EPS=(.03,.05,.1)
