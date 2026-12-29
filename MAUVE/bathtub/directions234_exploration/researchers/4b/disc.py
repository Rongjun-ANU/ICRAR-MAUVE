"""D4B frozen analytical roots, angularly averaged Gaussian covariance, checks."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import gammainc, gammaincinv, i0e

HERE = Path(__file__).resolve().parent
LN10 = np.log(10.)
HALF = gammaincinv(2, .5)
DENSITIES = (7.5,7.75,8.)
Q, RE, ALPHA = 1.14, 4.104, .208
BETA, SIGMA = .0005, .1


def fraction(x):
    return gammainc(2, np.maximum(x, 0.))


def log_mass(x, density, re=RE, alpha=ALPHA, q=Q):
    s0 = 10. - np.log10(2*np.pi*(re/HALF)**2)
    return 10. + (density-s0+q*x/LN10)/(1-2*alpha)


def geometry():
    # All changes are relative to the frozen primary case.
    variants = {
        "global_late":{}, "final_z0_disc":{"re":5.141,"alpha":.274},
        "q_lo_mean":{"q":Q-.07}, "q_hi_mean":{"q":Q+.07},
        "q_lo_spread":{"q":Q-.39}, "q_hi_spread":{"q":Q+.39},
        "size_lo":{"re":RE*10**(-.15)}, "size_hi":{"re":RE*10**.15},
        "edge2":{"edge":2.}, "edge3":{"edge":3.},
        "aperture_Re":{"edge":HALF/Q}, "weak_high":{"ratio":.5},
        "strong_high":{"ratio":2.}}
    for code,re,alpha,dre,da in [
            ("global",RE,ALPHA,.044,.004),("disc",5.141,.274,.065,.004)]:
        for sign in (+1,-1):
            variants[f"{code}_re{sign:+d}"] = dict(re=re+sign*dre,alpha=alpha)
            variants[f"{code}_alpha{sign:+d}"] = dict(re=re,alpha=alpha+sign*da)
    # Preserve the frozen web transcription and also use the original PDF's
    # printed standard error for the alternative relation. See report §3.
    for sign in (+1,-1):
        variants[f"disc_pdf_re{sign:+d}"] = dict(re=5.141+sign*.063,alpha=.274)
    rows=[]
    for case, opts in variants.items():
        p=dict(re=RE,alpha=ALPHA,q=Q,ratio=1.,edge=np.inf)
        p.update(opts)
        f=1./(1+p["ratio"])
        x=gammaincinv(2,f*fraction(p["edge"]))
        for density in DENSITIES:
            m=log_mass(x,density,p["re"],p["alpha"],p["q"])
            # Reintegrate the dimensional profiles in kpc for both checks.
            h=p["re"]*10**((m-10)*p["alpha"])/HALF
            c=10.**m/(2*np.pi*h*h)
            rc=h*np.log(c/10.**density)
            hs=h*p["q"]
            assert abs(quad(lambda r: 2*np.pi*r*c*np.exp(-r/h),0,np.inf)[0]/10**m-1)<1.e-9
            def integral(r):
                return quad(lambda r: r*np.exp(-r/hs),0,r)[0]
            actual=integral(rc)/integral(p["edge"]*hs)
            assert abs(actual-f)<1.e-9
            rows.append(dict(case=case,**p,logSigma=density,high_fraction=f,
                             x=rc/hs,logM=m,in_window=9<=m<=11,check_abs=abs(actual-f)))
    return pd.DataFrame(rows)


def radial_nodes(end,order):
    # Integrate r exp(-r) dr in units of SFR scale length.
    grid=np.linspace(0.,end,int(np.ceil(end))+1)
    u,w=np.polynomial.legendre.leggauss(order)
    delta=np.diff(grid)[:,None]/2
    r=(grid[:-1,None]+delta*(u+1.)).ravel()
    return r,(delta*w).ravel()*r*np.exp(-r)


def gaussian(ell,order):
    # Angular integral, scaled modified Bessel form prevents overflow.
    def bilinear(left,right):
        x,w=left
        y,v=right
        kernel=np.exp(-.5*((x[:,None]-y)/ell)**2)*i0e(x[:,None]*y/ell**2)
        return np.einsum("i,ij,j->",w,kernel,v)
    full=radial_nodes(36.,order)
    V=bilinear(full,full)
    # Independent Fourier integral using 2D exponential profile transform.
    V_fourier=quad(lambda k:ell**2*k*np.exp(-.5*(ell*k)**2)/(1+k*k)**3,0,
                   np.inf,epsabs=1e-13,epsrel=1e-12)[0]
    assert abs(V_fourier-V)<5.e-11
    def moments(x):
        part=radial_nodes(x,order)
        return V,bilinear(part,full),bilinear(part,part)
    return moments


def coherence(order):
    rows=[]
    for length in (0.,.2,1.,5.,np.inf):
        if length==0:
            # Variance coefficients per unit dimensionless independent area.
            def moments(x):
                return np.array([1.,fraction(2*x),fraction(2*x)])/(8.*np.pi)
        elif np.isinf(length):
            def moments(x):
                return 1.,fraction(x),fraction(x)**2
        else:
            moments=gaussian(length,order)
        for delta in [0.,.001]:
            def slope(x):
                V,J,_=moments(x)
                return (2*BETA+delta)*J/V - BETA - delta*fraction(x)
            x=brentq(slope,.01,6.,xtol=1e-13)
            assert abs(slope(x))<1.e-13
            if not delta and not length:
                assert abs(x-HALF/2)<1.e-11
            if np.isinf(length):
                assert abs(x-HALF)<1.e-11
            V,J,H= moments(x)
            assert 0<=J<=V and H>=J**2/V-1.e-13
            assert fraction(x)-1.e-11 <= J/V <= fraction(2*x)+1.e-11
            # At slope zero total scatter equals the residual about the fit.
            residual=(2*BETA+delta)*SIGMA*np.sqrt(max(0.,H-J**2/V))
            rows.append(dict(ell_over_hs=length,area_coefficient=(length==0),
                             deltaZ=delta, x=x, high_fraction=fraction(x), V=V,
                             J=J,H=H, rms_lnSFR=SIGMA*np.sqrt(V),rms_Z_at_zero=residual,
                             slope_at_equal_fraction=slope(HALF),
                             **{f"logM_s{d:.2f}":log_mass(x,d) for d in DENSITIES}))
    return pd.DataFrame(rows)


def compare(after):
    # Compare after obtaining every root. Do not use the held-out mass in
    # either geometry() or coherence(). No inverse solution for parameters.
    scale=10**10.5
    h=RE*(scale/1.e10)**ALPHA/HALF
    rows=[]
    for density in DENSITIES:
        x=np.log(scale/(2*np.pi*h**2*10**density))/Q
        for delta in (0.,.001):
            branch=after.loc[after.deltaZ==delta]
            minimum=branch.loc[branch.area_coefficient,f"logM_s{density:.2f}"].item()
            maximum=branch.loc[np.isinf(branch.ell_over_hs),f"logM_s{density:.2f}"].item()
            assert branch[f"logM_s{density:.2f}"].between(minimum,maximum).all()
            rows.append(dict(logSigma=density,deltaZ=delta,lower_logM=minimum,
                             upper_logM=maximum,x_at_logM10p5=x,high_fraction=fraction(x),
                             slope_lower=-BETA+2*BETA*fraction(x),
                             slope_upper=(2*BETA+delta)*fraction(2*x)-BETA-delta*fraction(x)))
    return pd.DataFrame(rows)


if __name__=="__main__":
    table=geometry()
    covariance=coherence(20)
    low_order=coherence(14)
    dif=(np.abs(low_order.x-covariance.x)).max()
    assert dif<1.e-8
    table.to_csv(HERE/"geometry.csv",index=False,float_format="%.13g")
    covariance["abs_dx_order14"]=np.abs(low_order.x-covariance.x)
    covariance.to_csv(HERE/"coherence.csv",index=False,float_format="%.13g")
    compare(covariance).to_csv(HERE/"bounds.csv",index=False,float_format="%.13g")
    print(table.pivot(index="case",columns="logSigma",values="logM"))
    print(covariance.to_string(index=False))
    print("max quadrature errors in f, delta x",table.check_abs.max(),dif)
