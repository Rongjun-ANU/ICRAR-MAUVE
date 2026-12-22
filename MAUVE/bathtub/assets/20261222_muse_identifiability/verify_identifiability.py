"""Checks for the four-quantity MUSE derivation and the Direction 1 review.

Uses the local Peng2026 log-ratio grids for the compact HII component only.
The absolute HOLMES and leakage spectra are deliberately illustrative.
No metallicity, U or component fractions are inferred for measured spaxels.
Run with ICRAR Python. Use --figures to write the three figures elsewhere.
"""
from pathlib import Path
import argparse
import csv
import sys

import numpy as np
from numpy.testing import assert_allclose
from astropy.io import fits
from scipy.interpolate import RegularGridInterpolator
from scipy.optimize import brentq, least_squares

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"20261222_muse_estimator"))
sys.path.insert(0,str(HERE.parent/"20261222_covariance_separation"))
from muse_estimator import minimum_variance, example_forecast
from verify_separation import gas_history, varying_leakage, HOLMES_EQUIVALENT, OLD

# N2, S2, O3, O1. Fixed components carried over from note 6 at its reference Z.
HOLMES=np.array([10**.25,10**.20,10**.50,.25])
LEAKED=np.array([.18,4*10**-1.2,1.2*10**-.5,.07])
FIRST=np.array([-.50,-3.30,.04,.20])  # log10 Z/Zref, log10 U, w_H, f_young
COLUMNS=["log_N2_NII6584_Halpha","log_S2_SII6717_6731_Halpha",
         "log_R3_OIII5007_Hbeta","log_O1_OI6300_Halpha"]


class CompactGrid:
    """Cellwise bilinear interpolation of the supplied *log ratio* columns."""
    def __init__(self,further,version="interpolated"):
        file=further/"Peng2026"/"photoionization_models"/f"photoionization_grid_{version}.fits"
        table=fits.getdata(file,1)
        table=table[(table["log_U"]>=-4.)&(table["log_U"]<=-.5)]
        ordering=np.lexsort((table["log_U"],table["log_Z_Zsun"]))
        self.z,self.u=np.unique(table["log_Z_Zsun"]),np.unique(table["log_U"])
        assert_allclose(table["log_Z_Zsun"][ordering],np.repeat(self.z,len(self.u)))
        assert_allclose(table["log_U"][ordering],np.tile(self.u,len(self.z)))
        self.values=np.stack([table[k][ordering] for k in COLUMNS],axis=1).reshape(len(self.z),len(self.u),4)
        assert np.isfinite(self.values).all()
        self.interpolator=RegularGridInterpolator((self.z,self.u),self.values,bounds_error=True)

    def compact(self,z,u):
        return 10**self.interpolator((z,u))

    def slopes(self,z,u):
        # Secants across the current cell are exact partials inside that cell.
        i,j=np.searchsorted(self.z,z),np.searchsorted(self.u,u)
        if not (0<i<len(self.z) and 0<j<len(self.u)) or z==self.z[i] or u==self.u[j]:
            raise ValueError("Evaluate inside a grid cell, check both sides at a knot")
        metal=(self.interpolator((self.z[i],u))-self.interpolator((self.z[i-1],u)))/(self.z[i]-self.z[i-1])
        ion=(self.interpolator((z,self.u[j]))-self.interpolator((z,self.u[j-1])))/(self.u[j]-self.u[j-1])
        return metal,ion

    def forward(self,point):
        z,u,w,f=point
        return (1-w)*(1-f)*self.compact(z,u)+w*HOLMES+(1-w)*f*LEAKED

    def log_derivatives(self,point):
        z,u,w,f=point
        compact=self.compact(z,u)
        metal,ion=self.slopes(z,u)
        linear=(1-w)*(1-f)*compact
        return np.column_stack([linear*metal,linear*ion,
                     (HOLMES-(1-f)*compact-f*LEAKED)/np.log(10),
                     (1-w)*(LEAKED-compact)/np.log(10)])/self.forward(point)[:,None]

    def solve(self,observations,guess):
        # All four ratios are matched jointly. Different starts check branch dependence.
        return least_squares(lambda x:np.log10(self.forward(x)/observations),guess,
            bounds=([self.z[0],self.u[0],0.,0.],[self.z[-1],self.u[-1],1.,1.]),
            jac=self.log_derivatives,gtol=1.e-14,xtol=1.e-14,ftol=1.e-14).x


def remove_light_changes(derivatives,first=(0,1)):
    """Refit both light fractions to keep two ratios fixed. Return other slopes."""
    rest=[k for k in range(4) if k not in first]
    top=derivatives[list(first)]
    bottom=derivatives[rest]
    compensate=-np.linalg.solve(top[:,2:],top[:,:2])
    return bottom[:,:2]+np.einsum("ij,jk->ik",bottom[:,2:],compensate)


def paired_residuals(templates,measured):
    """Given three spectra, match N2 and S2 in linear units. Return O3 and O1 errors."""
    compact,old,leak=templates
    old_shift=old-compact
    redistributed=leak-compact
    residual=measured-compact
    det=old_shift[...,0]*redistributed[...,1]-old_shift[...,1]*redistributed[...,0]
    good=np.abs(det)>1e-12
    safe=np.where(good,det,1.)
    w=(residual[...,0]*redistributed[...,1]-residual[...,1]*redistributed[...,0])/safe
    v=(old_shift[...,0]*residual[...,1]-old_shift[...,1]*residual[...,0])/safe
    difference=w[...,None]*old_shift+v[...,None]*redistributed-residual
    valid=good&(w>=0)&(v>=0)&(w+v<=1)
    return w,v,difference[...,2:],valid


def forecast(derivatives,errors):
    """Marginal local errors for all four parameters. errors is a log ratio covariance."""
    return np.array([minimum_variance(np.roll(derivatives,-i,axis=1),errors)[1] for i in range(4)])


def check_branch(grid,point,measured):
    jac=grid.log_derivatives(point)
    assert np.all((point[2:]>0)&(point[2:]<1))
    assert_allclose(grid.forward(point),measured,rtol=1e-11,atol=0)
    steps=1.e-6*np.eye(4)
    numerical=np.column_stack([(np.log10(grid.forward(point+e))-np.log10(grid.forward(point-e)))
                               /(2.e-6) for e in steps])
    assert_allclose(jac,numerical,atol=7.e-9,rtol=0)
    compact=grid.compact(*point[:2])
    w,v,errors,valid=paired_residuals([compact,HOLMES,LEAKED],measured)
    assert valid
    assert_allclose([w,v],[point[2],(1-point[2])*point[3]],atol=2e-12)
    assert_allclose(errors,0.,atol=3.e-12)
    # The residual after refitting N2 and S2 uses the other lines in log units.
    def refit(z,u):
        result=paired_residuals([grid.compact(z,u),HOLMES,LEAKED],measured)
        return np.log10(1+result[2]/measured[2:])
    direct=np.column_stack([(refit(*(point[:2]+e))-refit(*(point[:2]-e)))/(2.e-6)
                            for e in 1.e-6*np.eye(2)])
    changed=remove_light_changes(jac)
    assert_allclose(direct,changed,atol=7.e-9,rtol=0)
    assert_allclose(np.linalg.det(jac[:2,2:])*np.linalg.det(changed),np.linalg.det(jac),rtol=1.e-11)
    assert np.linalg.matrix_rank(jac)==4
    hold=np.linalg.solve(jac[:3,[0,2,3]],-jac[:3,1])
    lost=np.array([hold[0],1.,hold[1],hold[2]])
    effect=np.einsum("ij,j->i",jac,lost)
    assert_allclose(effect[:3],0.,atol=1.e-12)
    assert abs(effect[-1])>1e-6
    print("State",point,"log derivatives",jac,"adjusted O3, O1",changed,sep="\n")
    print("Light and adjusted determinants",np.linalg.det(jac[:2,2:]),np.linalg.det(changed))
    print("Drift per unit log U at fixed three",lost,"remaining O1 response",effect[-1])
    error=example_forecast()[:4,:4]
    for name,cov in [("equal",np.eye(4)*.02**2),("shared",error)]:
        simple=forecast(jac,cov)
        inverse=np.linalg.inv(jac)
        direct_error=np.sqrt(np.einsum("ij,jk,ik->i",inverse,cov,inverse))
        assert_allclose(simple,direct_error,rtol=1e-11)
        print(name,"four",simple)
    for use in [3,4]:
        augmented=np.vstack((jac[:use],[0.,0.,1.,0.]))
        plus=np.diag([.02**2]*use+[.005**2])
        print(use,"and independent old anchor",forecast(augmented,plus))
    return jac


def check_all_responses(rng):
    # All three component spectra now change with both composition and U.
    tested=0
    largest=0.
    for _ in range(300):
        spectra=10**rng.uniform(-1.8,.1,(3,4))
        slopes=rng.uniform(-1.2,1.2,(3,4,2))
        w,f=rng.uniform(.04,.85,2)
        weights=np.array([(1-w)*(1-f),w,(1-w)*f])
        lines=np.sum(weights[:,None]*spectra,axis=0)
        through=np.einsum("i,ij,ijk->jk",weights,spectra,slopes)
        young,old,leaked=spectra
        jac=np.column_stack((through,(old-(1-f)*young-f*leaked)/np.log(10),
                             (1-w)*(leaked-young)/np.log(10)))/lines[:,None]
        if np.linalg.cond(jac[:2,2:])>15:
            continue
        def refit(dx):
            trial=spectra*10**np.einsum("ijk,k->ij",slopes,dx)
            result=paired_residuals(trial,lines)
            assert result[3]
            return np.log10(1+result[2]/lines[2:])
        diff=np.column_stack([(refit(e)-refit(-e))/(2e-6) for e in np.eye(2)*1.e-6])
        adjusted=remove_light_changes(jac)
        largest=max(largest,np.max(abs(diff-adjusted))/max(1,np.max(abs(adjusted))))
        assert_allclose(diff,adjusted,atol=2e-7,rtol=2e-7)
        assert_allclose(np.linalg.det(jac[:2,2:])*np.linalg.det(adjusted),
                        np.linalg.det(jac),rtol=1e-10,atol=1e-12)
        tested+=1
    print("Varying templates",tested,"scaled derivative discrepancy",largest)
    assert tested>170

    # Two exactly parallel responses leave only their combination measurable.
    bad=np.eye(4)
    bad[:,1]=bad[:,0]+.2*bad[:,2]
    for forbidden in (0,1,2):
        try:
            minimum_variance(np.roll(bad,-forbidden,axis=1),np.eye(4))
        except ValueError:
            continue
        raise AssertionError("Dependent directions reported as identifiable")
    assert_allclose(minimum_variance(np.roll(bad,-3,axis=1),np.eye(4))[1],1.)
    # A pure density measurement consumes an extra free density direction.
    enlarged=np.zeros((4,5))
    enlarged[:3,:3]=np.eye(3)
    enlarged[3,4]=1.
    assert np.linalg.matrix_rank(enlarged)==4
    assert np.linalg.matrix_rank(enlarged[:,:4])==3


def disc(time,strip):
    z,sfr=gas_history(time,strip=strip)
    leak=varying_leakage(time,strip)
    old=HOLMES_EQUIVALENT*OLD/(sfr+HOLMES_EQUIVALENT*OLD)
    compact=(1-old)*(1-leak)
    return z,sfr,old,leak,compact


def check_fading(grid):
    # Exchange only light fractions in a controlled spectrum at fixed Z and U.
    def linear(point):
        return grid.log_derivatives(point)*np.log(10.)*grid.forward(point)[:,None]
    base=linear(FIRST)
    ratio=(1-FIRST[2])**3*(1-FIRST[3])**2
    for old in np.linspace(.001,.98,20):
        for leak in np.linspace(.01,.95,10):
            trial=linear([*FIRST[:2],old,leak])
            assert_allclose(np.linalg.det(trial)/np.linalg.det(base),
                            (1-old)**3*(1-leak)**2/ratio,rtol=1e-10)
    for w,f in [(1.,.2),(.3,1.)]:
        assert np.linalg.matrix_rank(linear([*FIRST[:2],w,f]))<4
    for gamma in [.8,1.4,2.]:
        start=disc(0.,gamma)[4][0]
        half=brentq(lambda t:disc(t,gamma)[4][0]-start/2,0.,18.)
        times=[0.,1.,3.314,3.999,half]
        z,sfr,old,leak,compact=disc(times,gamma)
        assert_allclose(compact[-1],start/2,atol=1e-12)
        print("Rate",gamma,"half compact",half,"weights",compact)
    print("Fading checks passed")


def check_counterexample(further):
    grid=CompactGrid(further)
    measured=grid.forward(FIRST)
    first=grid.solve(measured,[-.51,-3.285,.043,.18])
    second=grid.solve(measured,[-.31,-3.09,.012,.35])
    assert_allclose(first,FIRST,atol=1.e-12)
    assert second[0]-first[0]>.19
    print("Ratios",measured,"compact HII",grid.compact(*FIRST[:2]))
    for state in [FIRST,second]:
        check_branch(grid,state,measured)
    for pair in ([FIRST,second],[second,FIRST]):
        z,u,w,f=np.array(pair).T
        delta_sfr=np.log10(2*(1-w[1])/(1-w[0]))
        print("Equal-area covariance",(z[1]-z[0])*delta_sfr/4)
    native=CompactGrid(further,"native")
    alternate=native.solve(native.forward(FIRST),second)
    assert_allclose(native.forward(alternate),native.forward(FIRST),rtol=1e-11)
    assert alternate[0]-FIRST[0]>.19
    print("Native grid alternative",alternate)
    def changing_templates(x):
        z,u,w,f=x
        scaling=10**(.1*(z+.50)*np.array([1.,1.,-1.,1.]))
        return ((1-w)*(1-f)*grid.compact(z,u)+
                (w*HOLMES+(1-w)*f*LEAKED)*scaling)
    modified=least_squares(lambda x:np.log10(changing_templates(x)/measured),second,
                           bounds=([-.8,-4.,0.,0.],[.48,-1.,1.,1.]),
                           xtol=1e-14,gtol=1e-14,ftol=1e-14)
    assert modified.x[0]-FIRST[0]>.19
    for state in (FIRST,modified.x):
        assert_allclose(changing_templates(state),measured,rtol=1e-11)
    print("Changing diffuse spectra alternative",modified.x)
    check_fading(grid)
    return grid,second


def loss_field(compact,measured,old_error=None):
    """Minimum weighted linear ratio residual squared over the light triangle."""
    errors=.01*measured
    a=(HOLMES-compact)/errors
    b=(LEAKED-compact)/errors
    y=(measured-compact)/errors
    def dot(x,y):
        return np.sum(x*y,axis=-1)
    aa,bb,ab,ay,by=dot(a,a),dot(b,b),dot(a,b),dot(a,y),dot(b,y)
    if old_error is not None:
        aa+=1/old_error**2
        ay+=FIRST[2]/old_error**2
    det=aa*bb-ab**2
    assert (det>0).all()
    w=(bb*ay-ab*by)/det
    v=(aa*by-ab*ay)/det
    def evaluate(w,v):
        value=np.sum((a*np.asarray(w)[...,None]+b*np.asarray(v)[...,None]-y)**2,axis=-1)
        if old_error is not None:
            value+=((w-FIRST[2])/old_error)**2
        return value
    feasible=(w>=0)&(v>=0)&(w+v<=1)
    loss=np.where(feasible,evaluate(w,v),np.inf)
    edge=np.clip((ay-by-ab+bb)/(aa+bb-2*ab),0,1)
    return np.minimum.reduce([loss,evaluate(np.clip(ay/aa,0,1),0),
                    evaluate(0,np.clip(by/bb,0,1)),evaluate(edge,1-edge)])


def check_profiles(grid,second):
    measured=grid.forward(FIRST)
    for err in [None,.005]:
        for state in [FIRST,second,[-.62,-3.71],[.18,-2.32],[-.35,-3.2]]:
            c=grid.compact(*state[:2])
            value=loss_field(c,measured,err)
            def model(p):
                w,f=p
                ratios=(1-w)*((1-f)*c+f*LEAKED)+w*HOLMES
                out=(ratios-measured)/(.01*measured)
                return out if err is None else np.r_[out,(w-FIRST[2])/err]
            fit=least_squares(model,[.05,.15],bounds=(0,1),gtol=1e-13,xtol=1e-13,ftol=1e-13)
            assert_allclose(value,2*fit.cost,atol=1.e-9,rtol=1.e-10)
    print("Constrained profile tests passed")


def figures(folder,grid,second,further,counts):
    import matplotlib.pyplot as plt
    from matplotlib.ticker import PercentFormatter
    folder.mkdir(parents=True,exist_ok=True)
    ink,teal,blue,rust,grey="#142F44","#00736C","#365DA1","#BA4926","#60778A"
    plt.rcParams.update({"font.size":10.1,"text.color":ink,"axes.labelcolor":ink,"xtick.color":ink,
                        "ytick.color":ink,"axes.edgecolor":"#90ADB9","axes.spines.top":False,
                        "axes.spines.right":False,"axes.titlelocation":"left","axes.titleweight":"bold",
                        "axes.titlesize":11,"legend.frameon":False,"legend.fontsize":9.0,
                        "axes.grid":True,"grid.color":"#E4EDEF","axes.axisbelow":True})
    def save(fig,name):
        fig.savefig(folder/(name+".png"),dpi=250,facecolor="white")
        plt.close(fig)

    fig,(ax,bx)=plt.subplots(1,2,figsize=(9.1,4.12),layout="constrained")
    measured=grid.forward(FIRST)
    z=np.unique(np.r_[np.linspace(-.60,-.22,451),FIRST[0],second[0]])
    u=np.unique(np.r_[np.linspace(-3.55,-2.87,681),FIRST[1],second[1]])
    compact=grid.compact(z[None,:],u[:,None])
    _,_,mismatch,physical=paired_residuals([compact,HOLMES,LEAKED],measured)
    ax.set_title("a   Holding [N II] and [S II] fixed")
    ax.contourf(z,u,physical.astype(int),levels=[-.5,.5,1.5],colors=["#E6EDEF","#FFFFFF"],zorder=-4)
    for i,color,style,label in [(0,blue,"-","[O III] matched"),(1,rust,"--","[O I] matched")]:
        ax.contour(z,u,np.where(physical,mismatch[...,i],np.nan),levels=[0],colors=[color],
                   linewidths=2.3,linestyles=[style])
        ax.plot([],[],color=color,ls=style,lw=2.3,label=label)
    for point,label in [(FIRST,"A"),(second,"B")]:
        ax.scatter(*point[:2],c=ink,edgecolors="white",lw=.9,s=65,zorder=5)
        ax.annotate(label,point[:2],xytext=(-14,6),textcoords="offset points",weight="bold",fontsize=12)
    ax.set(ylabel=r"$\log_{10} U_{\rm HII}$",ylim=(u[0],u[-1]))
    ax.legend(loc="upper left",facecolor="white",framealpha=.93,frameon=True,edgecolor="none")
    bx.set_title("b   Adding an old-light measurement")
    for err,c,style,label in [(None,teal,"-","Four ratios"),(.005,rust,"--","Four ratios + HOLMES fraction")]:
        profile=np.min(loss_field(compact,measured,err),axis=0)
        bx.plot(z,profile,lw=2.4,ls=style,color=c,label=label)
        assert profile[z==FIRST[0]].item()<1e-16
        if err is None:
            assert profile[z==second[0]].item()<1e-16
    bx.set(ylabel="Minimum weighted squared residual",ylim=(-.8,28))
    for point,label in [(FIRST,"A"),(second,"B")]:
        bx.axvline(point[0],ls=":",lw=1,c=grey)
        bx.text(point[0]+.005,1.6,label,weight="bold",fontsize=11)
    bx.legend(loc="upper right",framealpha=.95,frameon=True,edgecolor="none")
    for a in (ax,bx):
        a.set(xlim=(z[0],z[-1]),xlabel=r"$\log_{10}(Z_{\rm gas}/Z_{\rm ref})$")
    save(fig,"two_solutions")

    fig,(ax,bx)=plt.subplots(1,2,figsize=(9.1,3.92),layout="constrained")
    ax.set_title("a   Young photons absorbed locally")
    bx.set_title("b   Compact H II contribution")
    t=np.linspace(0.,8.,450)
    for gamma,c,style in [(.8,blue,"--"),(1.4,teal,"-"),(2.,rust,"-.")]:
        _,_,old,leak,compact=disc(t,gamma)
        ax.plot(t,1-old[:,0],lw=2.25,ls=style,color=c,label=rf"{gamma:.1f} Gyr$^{{-1}}$")
        bx.plot(t,compact[:,0],lw=2.25,ls=style,color=c)
        half=brentq(lambda time:disc(time,gamma)[4][0]-compact[0,0]/2.,0,12)
        bx.scatter(half,compact[0,0]/2.,c=c,edgecolors="white",lw=.7,s=40,zorder=5)
    bx.axhline(compact[0,0]/2.,lw=1.3,ls=":",c=grey)
    bx.text(.25,.39,"Half the initial compact fraction",color=grey,fontsize=9.2)
    ax.legend(loc="lower left",title="H I stripping rate",title_fontsize=9.6)
    for a in (ax,bx):
        a.set(xlim=(0,8),ylim=(0,1.02),xlabel="Time since stripping began (Gyr)",
              ylabel="Fraction of total Balmer light")
        a.yaxis.set_major_formatter(PercentFormatter(1,decimals=0))
    save(fig,"fading")

    fig,(ax,bx)=plt.subplots(1,2,figsize=(9.1,3.98),layout="constrained")
    ax.set_title("a   Density response of the doublet")
    bx.set_title("b   Spaxels with all seven lines")
    with np.load(next(further.glob("pyneb_sii_6716_6731_density_lookup_te8000_13000_*.npz"))) as model:
        density=model["density_grid"]
        for temp,c,style in [(8000,blue,"--"),(10000,teal,"-"),(13000,rust,"-.")]:
            ratio=model["ratio_grid_2d"][model["temperature_grid"]==temp][0]
            ax.semilogx(density,ratio,color=c,lw=2,ls=style,label=f"{temp:,} K")
    ax.set(xlim=(20,10000),ylim=(.44,1.5),xlabel=r"Electron density (cm$^{-3}$)",
           ylabel="[S II] 6716 / 6731")
    ax.legend(loc="lower left")
    with counts.open() as stream:
        rows=list(csv.DictReader(stream))
    subs=sorted((int(r["seven_at_floor"])/int(r["with_oi"]),int(r["with_oi"])) for r in rows if int(r["with_oi"]))
    weighted=sum(int(r["seven_at_floor"]) for r in rows)/sum(int(r["with_oi"]) for r in rows)
    bx.bar(np.arange(1,len(subs)+1),[x[0] for x in subs],color=blue,width=.78)
    bx.axhline(weighted,color=rust,ls="--",lw=1.8,label=f"Pooled spaxels   {100*weighted:.1f}%")
    bx.set(xlim=(0,len(subs)+1),ylim=(0,1.035),xlabel="Galaxy rank by fraction at the floor",
           ylabel=r"Fraction at 20 cm$^{-3}$")
    bx.yaxis.set_major_formatter(PercentFormatter(1,decimals=0))
    bx.legend(loc="upper left")
    save(fig,"density")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--further",type=Path,default=HERE.parents[3]/"further")
    parser.add_argument("--counts",type=Path,default=HERE/"doublet_support.csv")
    parser.add_argument("--figures",type=Path)
    args=parser.parse_args()
    np.set_printoptions(precision=9,suppress=True)
    grid,second=check_counterexample(args.further)
    check_profiles(grid,second)
    check_all_responses(np.random.default_rng(8631))
    if args.figures:
        figures(args.figures,grid,second,args.further,args.counts)
    print("All checks passed")
