"""Dimensionless Spearman quadrature, elementary counterexamples, and a field time window."""
from pathlib import Path
from itertools import product
from math import exp, expm1, log1p, sqrt
import numpy as np
import pandas as pd
from scipy.optimize import brentq
from scipy.special import roots_hermitenorm, erf, ndtr
from scipy.stats import rankdata, spearmanr

HERE = Path(__file__).resolve().parent


def population(scatter_ratio, correlation, order, a=.55):
    """Condition ln Y on D=ln X-ln Y. Integrate over two independent copies of D."""
    b = a*scatter_ratio
    c = a*b*correlation
    var_d = a*a+b*b-2*c
    beta = (c-b*b)/var_d
    h = sqrt((a*a*b*b-c*c)/var_d)
    z,w = roots_hermitenorm(order)
    w = w/w.sum()
    d = sqrt(var_d)*z
    kernel = 3*np.outer(w,w)*(ndtr(z[:,None])-ndtr(z[None,:]))
    def calc(log_k):
        if log_k==np.inf:
            mu = (1+beta)*d
        else:
            mu = beta*d + np.logaddexp(0,log_k+d)
        return np.sum(kernel*erf((mu[:,None]-mu[None,:])/(2*h)))
    if c < min(a*a,b*b):
        root = exp(brentq(calc,-20,20))
        small = (b*b-c)/(a*a-c)
    else:
        root = small = None
    vals = [calc(np.log(k)) for k in (.25,.5,1,2,4)]
    return dict(ratio_log_sd=scatter_ratio,log_corr=correlation,n=order,rho_limit_low=calc(-np.inf),
                rho_025=vals[0],rho_05=vals[1],rho_1=vals[2],rho_2=vals[3],rho_4=vals[4],
                rho_limit_high=calc(np.inf),critical_ratio=root,small_scatter_ratio=small)


def exact_pair_check():
    # Same factors need not be exchangeable. Midrank covariance handles ties.
    rng = np.random.default_rng(20261229)
    x,y = np.exp(rng.normal(size=(2,240))*np.array([[.55],[.99]]))
    td = np.exp(.15*rng.normal(size=len(x)))
    d = rankdata(x/y)/len(x)
    grid = np.exp(np.linspace(-7,7,81))
    errors = []
    rows = []
    for k in grid:
        s = (k*x+y)/td
        pair = 3*np.mean((d[:,None]-d[None,:])*np.sign(s[:,None]-s[None,:]))/(1-len(x)**-2)
        rho = spearmanr(x/y,s).statistic
        errors.append(abs(pair-rho))
        rows.append(dict(k=k,rho=rho,pair=pair))
    assert max(errors)<1e-12
    assert np.diff([r['rho'] for r in rows]).min()>=-1e-12
    pd.DataFrame(rows).to_csv(HERE/'pair_check.csv',index=False)


def examples():
    rows = []
    def add(case,x,y,td=1.,zr=.008,zs=.004,t=np.nan):
        x,y=np.asarray(x,float),np.asarray(y,float)
        mass = 2*x+y
        z = (2*x*zr+y*zs)/mass
        s = mass/td
        rho = spearmanr(s,z).statistic
        for i in range(len(x)):
            rows.append(dict(case=case,i=i,X=x[i],Y=y[i],tau_dep_Gyr=np.broadcast_to(td,x.shape)[i],
                             Z_retained=np.broadcast_to(zr,x.shape)[i],Z_supplied=np.broadcast_to(zs,x.shape)[i],
                             T_Gyr=np.broadcast_to(t,x.shape)[i],Z=z[i],SFR_per_pc2_Gyr=s[i],rho=rho))
    add("common",[2,1],[1,2])
    add("endpoints",[2,1],[1,2],zr=[.008,.010],zs=[.004,.006])
    add("depletion",[2,1],[1,2],td=[1.5,1.])
    t = np.array([.3,1.])
    age = 1/1.5-t/np.expm1(1.5*t)
    add("exposure",[2,1],[1,2],zr=.004+.001*t,zs=.003+.001*age,t=t)
    add("before_threshold",[2,1,4,3],[1,2,3,4])
    add("after_threshold",[2,4,3],[1,3,4])
    pd.DataFrame(rows).to_csv(HERE/'counterexamples.csv',index=False)


def clock():
    rows=[]
    initial,rate,q = 4.,4.,1.5
    critical_t = log1p(q*initial/rate)/q
    for t in [.005,.030,.30,critical_t,1.]:
        a = initial*exp(-q*t)
        b = rate*(-expm1(-q*t))/q
        rows.append(dict(T_Gyr=t,retained=a,supplied=b,k=a/b,formation_for_equal=q*initial/expm1(q*t),
                         required_initial_replenishment_Gyr=expm1(q*t)/q))
    assert abs(rows[3]['k']-1)<1e-12
    pd.DataFrame(rows).to_csv(HERE/'field_clock.csv',index=False)


if __name__=='__main__':
    low, high = [], []
    for r,c in product([1.,1.8],[-.5,0,.5,.8]):
        low.append(population(r,c,384))
        high.append(population(r,c,768))
    df = pd.DataFrame(high)
    delta = (df-pd.DataFrame(low)).abs()
    df['quadrature_delta_rho'] = delta.filter(like='rho_').max(axis=1)
    df['quadrature_delta_k'] = delta.critical_ratio
    print(df.to_string(index=False))
    df.to_csv(HERE/'gaussian.csv',index=False)
    exact_pair_check()
    examples()
    clock()
