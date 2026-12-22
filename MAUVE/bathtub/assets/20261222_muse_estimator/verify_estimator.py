"""Reproduce the derivation checks. FITS inputs are only read by check_muse_support.py."""
import argparse
import csv
from pathlib import Path
import sys
import numpy as np
from numpy.testing import assert_allclose
from scipy.optimize import brentq

from muse_estimator import (
    REFERENCE_Z, COMPACT, HOLMES_CONTRAST, LEAK_CONTRAST,
    example_ratios, example_quadratic, example_invariant_region, example_forecast,
    example_log_responses, line_error_response, minimum_variance, signed_residual, profile_mixture,
)
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"20261222_covariance_separation"))
from verify_separation import ring_case, covariance, m13, varying_leakage, SFR_INITIAL

REF_RATIOS=example_ratios(REFERENCE_Z,.04,.20,4)
LOG_RESPONSE=example_log_responses(count=4)
THREE,SIGMA3=minimum_variance(LOG_RESPONSE[:3],example_forecast()[:3,:3])


def check_exact(rng):
    trials=20000
    z=REFERENCE_Z*10**rng.uniform(-.5,.5,trials)
    old=rng.random(trials)
    leak=rng.random(trials)
    old[:3],leak[:3]=[0,1,0],[0,0,1]
    old[3:1000]=0
    leak[1000:2000]=0
    leak[2000:3000]=1
    ratios=example_ratios(z,old,leak)
    estimate,w,p,valid=example_quadratic(ratios)
    assert valid.all() and example_invariant_region(ratios)[-1].all()
    for actual,target in [(estimate,z),(w,old),(p,(1-old)*leak)]:
        assert_allclose(actual,target,atol=5e-13,rtol=0)
    print("Known mixtures",trials,"max log Z error",np.abs(np.log10(estimate/z)).max())
    trial=COMPACT[:3]*10**rng.uniform(-2,2,(80000,3))
    flag=example_quadratic(trial)[-1]
    assert np.array_equal(example_invariant_region(trial)[-1],flag) and 0<flag.sum()<len(flag)
    print("Independent feasibility check",len(trial),"accepted",flag.sum())
    assert not example_quadratic([.1,.25,.3])[-1]

    # Root of the general plane equation and constrained fixed-Z fits.
    def templates(metallicity,count=3):
        return example_ratios(metallicity,np.array([0.,1.,0.]),np.array([0.,0.,1.]),count)
    for i in range(100):
        true=brentq(lambda inp:signed_residual(ratios[i],templates(inp)),.001,.10,xtol=1e-15)
        assert_allclose(true,z[i],atol=1e-13,rtol=0)
        four=example_ratios(z[i],old[i],leak[i],4)
        loss,weights=profile_mixture(four,templates(true,4),example_forecast()[:4,:4])
        assert loss<1e-19
        assert_allclose(weights,[(1-old[i])*(1-leak[i]),old[i],(1-old[i])*leak[i]],atol=1e-11)
    # Outside the model, simple Euclidean projection onto a known edge.
    loss,fit=profile_mixture([2.,2.,1.],[[1.,1.,1.],[2.,1.,1.],[1.,2.,1.]],np.eye(3))
    assert_allclose([loss,*fit],[.5,0,.5,.5],atol=1e-14)
    print("Plane roots and four-ratio profiles",100,"plus external edge passed")


def check_independent_slopes():
    """Different metallicity derivative for every component and line."""
    scales=COMPACT[:3]*np.array([[1.,1.,1.],HOLMES_CONTRAST[:3],LEAK_CONTRAST[:3]])
    powers=np.array([[1.1,.7,-.8],[.55,1.05,-.5],[.86,.8,-1.4]])
    def templates(log_relative):
        return scales*10**(powers*log_relative)
    def mixture(log_relative,old,leak):
        comp,aged,escaped=templates(log_relative)
        return aged*old+(1-old)*(comp*(1-leak)+escaped*leak)
    def point(log_relative,old,leak):
        flux=mixture(log_relative,old,leak)
        comp,aged,escaped=templates(log_relative)
        weighted=np.array([(1-old)*(1-leak),old,(1-old)*leak])
        enrichment=np.sum(weighted[:,None]*powers*templates(log_relative),axis=0)
        normal=np.cross(aged-comp,escaped-comp)
        derivative=-np.log(10)*np.sum(normal*enrichment)
        analytic=normal*flux/np.sum(normal*enrichment)
        def residual(log_trial):
            return signed_residual(flux,templates(log_trial))
        step=1e-6
        direct=(residual(log_relative+step)-residual(log_relative-step))/(2*step)
        assert_allclose(derivative,direct,rtol=1e-8)
        root=brentq(residual,log_relative-.01,log_relative+.01,xtol=1e-14)
        assert_allclose(root,log_relative,atol=1e-12,rtol=0)
        # Independent numerical slopes in log ratios, for the test of (30).
        here=np.array([log_relative,old,leak])
        numerical=np.column_stack([(np.log10(mixture(*(here+dx)))-np.log10(mixture(*(here-dx))))
                                   /(2*step) for dx in np.eye(3)*step])
        estimates,sigma=minimum_variance(numerical,example_forecast()[:3,:3])
        assert_allclose(estimates,analytic,rtol=2.e-8,atol=1.e-9)
        assert_allclose(sigma**2,np.einsum("i,ij,j->",analytic,example_forecast()[:3,:3],analytic),
                        rtol=2.e-8)
        return abs(direct/derivative-1)
    errors=[point(z,w,f) for z in np.linspace(-.3,.3,9) for w in (.01,.10,.35) for f in (.02,.3,.7)]
    print("Nine different slopes",len(errors),"max relative derivative error",max(errors))


def check_local():
    def forward(point):
        log_z,w,f=point
        return np.log10(example_ratios(10**log_z,w,f,4))
    ref=np.array([np.log10(REFERENCE_Z),.04,.20])
    step=1e-6
    derivatives=np.column_stack([(forward(ref+dx)-forward(ref-dx))/(2*step)
                                 for dx in np.eye(3)*step])
    assert_allclose(LOG_RESPONSE,derivatives,rtol=0,atol=1e-9)
    # Exact at fixed composition for affine contrasts, quadratic mismatch for local logs.
    print("Reference ratios",REF_RATIOS,"derivatives",LOG_RESPONSE,sep="\n")
    for dw,df in [(.04,.20),(.01,.05),(.005,.025),(.0025,.0125),(.16,.20)]:
        test=example_ratios(REFERENCE_Z,.04+dw,.20+df)
        projected=np.sum(THREE*np.log10(test/REF_RATIOS[:3]))
        assert abs(np.sum(THREE*(test/REF_RATIOS[:3]-1)))<1e-14
        print("Fraction shifts",dw,df,"local log residual",projected,
              "O3N2 residual",m13(test)-m13(REF_RATIOS))
    duplicate=np.column_stack((LOG_RESPONSE,LOG_RESPONSE[:,1]))
    assert_allclose(minimum_variance(duplicate,np.eye(4))[0],
                    minimum_variance(LOG_RESPONSE,np.eye(4))[0],atol=1e-12)
    for bad in (np.zeros((3,3)),np.column_stack((LOG_RESPONSE,LOG_RESPONSE[:,0]))):
        try:
            minimum_variance(bad,np.eye(len(bad)))
        except ValueError:
            continue
        raise AssertionError("Accepted degenerate metallicity response")


def forecast(oi_error,verbose=False):
    cov=example_forecast(oi_error)
    four,sigma4=minimum_variance(LOG_RESPONSE,cov[:4,:4])
    with_oi=np.r_[THREE,0.]
    residual=np.r_[-np.linalg.solve(LOG_RESPONSE[:3].T,LOG_RESPONSE[3]),1.]
    def both(a,b):
        return np.einsum("i,ij,j->",a,cov[:4,:4],b)
    def shared(a):
        return np.sum(a*cov[:4,4])
    scale=-both(with_oi,residual)/both(residual,residual)
    independent_error=with_oi-shared(with_oi)/shared(residual)*residual
    assert_allclose(four,with_oi+scale*residual,atol=1e-12)
    assert_allclose(sigma4**2,SIGMA3**2-both(with_oi,residual)**2/both(residual,residual),
                    atol=1e-14)
    assert abs(shared(independent_error))<1e-15
    for combination in [four,with_oi,independent_error]:
        assert_allclose(np.einsum("ij,i->j",LOG_RESPONSE,combination),[1,0,0],atol=1e-12)
    penalty=np.sqrt(both(independent_error,independent_error))
    if verbose:
        print("OI residual coefficients",residual)
        print("Error in SFR proxy",np.sqrt(cov[4,4]))
        for title,coef in [("Three",with_oi),("Four",four),("Zero shared",independent_error)]:
            print(title,coef,"sigma",np.sqrt(both(coef,coef)),"shared",shared(coef))
    return sigma4,penalty,shared(four),shared(with_oi),four[3]


def check_errors(rng):
    forecast(.08,True)
    # Raw flux errors passed through a nonlinear Balmer correction and doublet sum.
    wave=np.array([6562,4861,6583,6716,6730,5006,6300])/10000
    k=np.array([4.05+2.659*((-1.857+1.04/x) if x>=.63 else
                  (-2.156+1.509/x-.198/x**2+.011/x**3)) for x in wave])
    def measured(logs):
        flux=10**logs
        ebv=2.5*np.log10(np.maximum(1.,flux[0]/flux[1]/2.86))/(k[1]-k[0])
        a,b,n,blue,red,o,oi=flux*10**(.4*k*ebv)
        return np.log10([n/a,(blue+red)/a,o/b,oi/a,a])
    intrinsic=np.array([2.86,1.,.5,1.4,1.,.42,.01])
    for reddening,positive in [(.4,True),(-.1,False)]:
        start=np.log10(intrinsic)-.4*k*reddening
        numerical=np.column_stack([(measured(start+dx)-measured(start-dx))/(2e-6)
                                    for dx in np.eye(7)*1e-6])
        fraction=1.4/2.4 if positive else 10**start[3]/sum(10**start[3:5])
        assert_allclose(numerical,line_error_response(fraction,positive),atol=1e-9,rtol=0)
    errors=rng.normal(size=(200000,7))*[.02,.03,.03,.04,.05,.03,.08]
    perturbations=np.einsum('ij,kj->ik',errors,line_error_response())
    estimated=np.einsum('ij,j->i',perturbations[:,:3],THREE)
    sampled=np.mean(estimated*perturbations[:,-1])
    assert_allclose(sampled,np.sum(THREE*example_forecast()[:3,4]),rtol=.02)
    assert_allclose(estimated.std(),SIGMA3,rtol=.01)
    print("Linear error draws",len(errors),"sigma",estimated.std(),"shared",sampled)


def ring_tracks(times, structured=False):
    true,sfr,observed=ring_case(times,"varying",structured=structured)
    ratios=observed.ratios
    assert_allclose(ratios,example_ratios(true,observed.old_fraction,varying_leakage(times)))
    solved,_,_,ok=example_quadratic(ratios)
    assert ok.all()
    star=np.log10(sfr)
    truth=covariance(np.log10(true),star)
    exact=covariance(np.log10(solved),star)
    assert_allclose(exact,truth,rtol=0,atol=3e-17)
    fixed=covariance(np.sum(THREE*np.log10(ratios/REF_RATIOS[:3]),axis=-1),star)
    naive=covariance(m13(ratios),star)
    altered=ratios.copy()
    altered[...,1]*=(true/REFERENCE_Z)**.30
    misestimated=example_quadratic(altered)[0]
    wrong=covariance(np.log10(misestimated),star)
    return truth,exact,fixed,naive,wrong


def make_figures(folder,inputs):
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm
    from matplotlib.ticker import PercentFormatter
    from check_muse_support import RATIO_EDGES, PRODUCT_EDGES
    folder.mkdir(exist_ok=True,parents=True)
    ink,teal,rust,blue,grey="#18354C","#007771","#BA4D28","#3C65A4","#526B81"
    plt.rcParams.update({"font.size":10,"text.color":ink,"axes.labelcolor":ink,
                          "xtick.color":ink,"ytick.color":ink,"axes.edgecolor":"#9AB0BB",
                          "axes.spines.top":False,"axes.spines.right":False,
                          "axes.titlelocation":"left","axes.titleweight":"bold",
                          "axes.titlesize":11,"legend.frameon":False,
                          "legend.fontsize":9.2,"axes.grid":True,
                          "grid.color":"#E5ECEF","axes.axisbelow":True})
    def save(fig,name):
        fig.savefig(folder/(name+".png"),dpi=250,facecolor="white")
        plt.close(fig)

    fig,(left,right)=plt.subplots(1,2,figsize=(9,4.2),layout="constrained")
    old=np.linspace(0,.25,251)
    ratio=example_ratios(REFERENCE_Z,old,.20)
    exact,_,_,_=example_quadratic(ratio)
    local=np.sum(THREE*np.log10(ratio/REF_RATIOS[:3]),axis=-1)
    left.set_title("a   Fixed metallicity, changing light")
    left.plot(old,m13(ratio)-m13(REF_RATIOS),color=rust,lw=2.3,label="O3N2 response")
    left.plot(old,local,color=blue,lw=2.3,label="Fixed log weights")
    left.plot(old,np.log10(exact/REFERENCE_Z),color=teal,ls="--",lw=2.3,label="Full inversion")
    left.axvline(.04,color=grey,lw=1,ls=":")
    left.set(xlabel="HOLMES fraction of Balmer light",ylabel="Apparent change from reference (dex)",
             xlim=(0,.25),ylim=(-.028,.028))
    left.xaxis.set_major_formatter(PercentFormatter(1,decimals=0))
    left.legend(loc="lower right",handlelength=2.1)
    time=np.linspace(0,3,301)
    truth,full,fixed,single,wrong=ring_tracks(time)
    right.set_title("b   Stripping in Disc A at 4 kpc")
    right.axhline(0,color=ink,lw=1)
    for curve,label,colour,style in [(single,"O3N2 response",rust,"-"),(fixed,"Fixed log weights",blue,"-"),
                                      (full,"Full inversion",teal,"--"),(wrong,"Altered S2 slope",grey,":")]:
        right.plot(time,1.e5*(curve-truth),color=colour,lw=2.4,ls=style,label=label)
    right.set(xlabel="Time since stripping began (Gyr)",ylabel=r"Covariance error ($10^{-5}$ dex$^2$)",
              xlim=(0,3),ylim=(-5.8,4.8))
    right.legend(loc="upper left",handlelength=2.2)
    save(fig,"mixture_test")

    fig,(left,right)=plt.subplots(1,2,figsize=(9,3.9),layout="constrained")
    noise=np.linspace(.01,.18,171)
    sigma,penalty,cross_four,cross_three,oi=np.array([forecast(n) for n in noise]).T
    left.set_title("a   Precision of log metallicity")
    right.set_title("b   Error shared with total Hα SFR")
    for x,y,label,colour,style in [(np.full_like(noise,SIGMA3),cross_three,"Three ratios",blue,"--"),
                                    (sigma,cross_four,"Four, least variance",teal,"-"),
                                    (penalty,0*noise,"Four, zero shared error",rust,"-.")]:
        left.plot(noise,x,label=label,color=colour,lw=2.2,ls=style)
        right.plot(noise,y*1e4,color=colour,lw=2.2,ls=style)
    for ax in [left,right]:
        ax.set(xlabel="Uncertainty in log [O I] flux (dex)",xlim=(.01,.18))
        ax.axvline(.08,c=grey,lw=1,ls=":")
        ax.set_xticks([.02,.06,.10,.14,.18])
    left.set(ylabel="Standard deviation (dex)",ylim=(0,.145))
    left.legend(loc="upper left")
    right.set(ylabel=r"Error covariance ($10^{-4}$ dex$^2$)",ylim=(-8.6,1.1))
    right.text(.10,-3.65,"Cancelling the light fractions\nleaves shared Balmer errors",color=grey,ha="center",va="center",
               bbox={"fc":"white","ec":"none","pad":3})
    save(fig,"precision")

    with (inputs/"muse_support.csv").open() as stream:
        rows=list(csv.DictReader(stream))
    hist=np.loadtxt(inputs/"ratio_histogram.csv",delimiter=",")
    assert hist.shape==(RATIO_EDGES.size-1,PRODUCT_EDGES.size-1)
    assert hist.sum()<=sum(int(r["six"]) for r in rows)
    fig,(left,right)=plt.subplots(1,2,figsize=(9,4.6),width_ratios=[1.1,1],layout="constrained")
    left.set_title("a   Two tests independent of metallicity")
    left.grid(False)
    surface=left.pcolormesh(RATIO_EDGES,PRODUCT_EDGES,np.ma.masked_equal(hist.T,0),
                            norm=LogNorm(vmin=1,vmax=hist.max()),cmap="viridis")
    colourbar=fig.colorbar(surface,ax=left,location="bottom",pad=.01,aspect=34,shrink=.86)
    colourbar.set_label("Spaxels per cell",fontsize=9)
    colourbar.ax.tick_params(labelsize=9)
    part=np.linspace(0,1,1001)
    for i,(w,f) in enumerate([(0*part,part),(part,0*part),(part,1+0*part)]):
        n,s,o=example_ratios(REFERENCE_Z,w,f).T
        left.plot(s/n,np.log10(n*o*10**1.5),color="white",lw=3.4)
        left.plot(s/n,np.log10(n*o*10**1.5),color="#D94720",lw=1.8,label="Illustrative family" if i==0 else None)
    left.set(xlabel="[S II] doublet / [N II] 6583",ylabel=r"$\log_{10}$ (N2 × O3 / $10^{-1.5}$)")
    left.legend(loc="upper right")
    right.set_title("b   Coverage by galaxy")
    subset=sorted([r for r in rows if int(r["six"])],key=lambda r:int(r["with_oi"])/int(r["six"]))
    ranks=np.arange(1,len(subset)+1)
    for key,label,colour,marker in [("with_oi","[O I] available",teal,"o"),
                                    ("in_example_family","Inside illustrative family",rust,"^")]:
        fraction=[int(r[key])/int(r["six"]) for r in subset]
        right.scatter(ranks,fraction,color=colour,s=29,marker=marker,label=label,edgecolors="white",lw=.4)
    right.set(xlabel="Galaxy rank by [O I] coverage",ylim=(-.05,1.06),xlim=(0,len(subset)+1),
              ylabel="Fraction of six-line spaxels")
    right.yaxis.set_major_formatter(PercentFormatter(1,decimals=0))
    right.legend(loc="upper left",bbox_to_anchor=(-.025,-.16),borderaxespad=0)
    save(fig,"muse_support")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--figures",type=Path,help="Output directory for three PNGs")
    parser.add_argument("--inputs",type=Path,default=HERE,help="Directory of both coverage CSVs")
    args=parser.parse_args()
    rng=np.random.default_rng(6315)
    np.set_printoptions(precision=10)
    check_exact(rng)
    check_independent_slopes()
    check_local()
    check_errors(rng)
    print("Disc A SFR at onset",SFR_INITIAL)
    for structured in [False,True]:
        tracks=ring_tracks(np.linspace(0,3,301),structured)
        print("Structured",structured,"max absolute covariance error",
              np.max(np.abs(tracks[0]-tracks[1])))
        print("1 Gyr physical, exact, local, O3N2, altered S2",np.array(tracks)[:,100])
    if args.figures:
        make_figures(args.figures,args.inputs)
    print("Checks passed")
