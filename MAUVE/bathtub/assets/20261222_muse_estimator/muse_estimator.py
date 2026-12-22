"""Estimators and feasibility checks for mixed MUSE spectra.

The functions prefixed example_ implement an illustrative response for tests.
No function here is an empirical total metal mass fraction calibration.
Inputs are foreground-corrected line ratios in linear units except where noted.
Ratio order: [N II]6583/Ha, [S II](6716+6731)/Ha, [O III]5007/Hb, optionally
[O I]6300/Ha. All logarithms are base ten. Fractions are Balmer light fractions.
"""
import numpy as np
from scipy.linalg import solve_triangular

# The first three ratios reproduce the previous synthetic experiment.
# The optional OI template is a separate sensitivity experiment.
REFERENCE_Z = .014
COMPACT = 10.**np.array([-1.,-1.2,-.5,-2.])
HOLMES_CONTRAST = np.array([10.**1.25,10.**1.40,10.,25.])
LEAK_CONTRAST = np.array([1.8,4.,1.2,7.])
EXPONENTS = np.array([1.,1.,-1.,1.])/.428


def example_ratios(z, holmes, young_leakage, count=3, powers=None):
    """Forward model. young_leakage is the fraction of *young* Balmer light."""
    if count not in (3,4):
        raise ValueError("Use three or four ratios")
    if powers is None:
        powers = EXPONENTS[:count]
    z,w,f=np.broadcast_arrays(z,holmes,young_leakage)
    if np.any(~np.isfinite([z,w,f])) or np.any((z<=0)|(w<0)|(w>1)|(f<0)|(f>1)):
        raise ValueError("Invalid composition or light fraction")
    factors=(1+w[...,None]*(HOLMES_CONTRAST[:count]-1)
             +((1-w)*f)[...,None]*(LEAK_CONTRAST[:count]-1))
    return COMPACT[:count]*(z[...,None]/REFERENCE_Z)**powers*factors


def example_invariant_region(ratios, tol=5e-12):
    """Membership in the three-template family, without estimating Z.

    Returns the S2/N2 ratio in compact reference units, normalised N2*O3,
    membership in the first interval, and joint membership. Uses the two
    ends of the segment cut from the Balmer-light triangle at fixed S2/N2.
    """
    ratios=np.asarray(ratios,dtype=float)
    if ratios.shape[-1]!=3 or not np.all(np.isfinite(ratios)&(ratios>0)):
        raise ValueError("Three positive ratios required")
    n,s,o=np.moveaxis(ratios/COMPACT[:3],-1,0)
    relative=s/n
    product=n*o
    n_old,s_old,o_old=HOLMES_CONTRAST[:3]-1
    n_leak,s_leak,o_leak=LEAK_CONTRAST[:3]-1
    permitted=(relative>=1-tol)&(relative<=4/1.8+tol)
    # Values outside the first interval are rejected regardless of the second.
    r=np.where(permitted,relative,1.)
    offset=(r-1)/(s_leak-r*n_leak)
    slope=(r*n_old-s_old)/(s_leak-r*n_leak)
    max_old=np.full_like(r,1.)
    np.divide(-offset,slope,out=max_old,where=slope<0)
    compact_edge=np.full_like(r,1.)
    np.divide(1-offset,1+slope,out=compact_edge,where=slope>-1)
    max_old=np.minimum(max_old,compact_edge)
    max_leaked=offset+max_old*slope
    minimum=(1+n_leak*offset)*(1+o_leak*offset)
    maximum=(1+n_old*max_old+n_leak*max_leaked)*(1+o_old*max_old+o_leak*max_leaked)
    # Scale floating point tolerance to the product at the simplex boundary.
    allowed=permitted&(product>=minimum*(1-tol))&(product<=maximum*(1+tol))
    return relative, product, permitted, allowed


def example_quadratic(ratios):
    """Exact solution of the noise-free *illustrative* three-ratio problem.

    Returns Z, total HOLMES and total leaked fractions, and a feasibility flag.
    Refuses to assign metallicities to impossible mixtures. The boundary w=1
    admits a spectral Z under these templates but no local log young SFR.
    """
    rat=np.asarray(ratios,dtype=float)
    if rat.shape[-1]!=3:
        raise ValueError("Need N2, S2, O3")
    normal=np.cross(HOLMES_CONTRAST[:3]-1,LEAK_CONTRAST[:3]-1)
    n,s,o=np.moveaxis(rat/COMPACT[:3],-1,0)
    const=normal[0]*n+normal[1]*s
    leading=normal[2]*o
    discriminant=normal.sum()**2-4*leading*const
    good=(np.all(np.isfinite(rat)&(rat>0),axis=-1)&(const<0)&(discriminant>=0))
    response=(normal.sum()+np.sqrt(np.where(good,discriminant,0.)))/(2*np.where(good,leading,1.))
    response=np.where(good,response,1.)
    # Solve N2 and O3 for the two non-compact fractions, then test S2.
    n_excess=n/response-1
    o_excess=o*response-1
    n_old,_,o_old=HOLMES_CONTRAST[:3]-1
    n_leak,_,o_leak=LEAK_CONTRAST[:3]-1
    det=n_old*o_leak-o_old*n_leak
    w=(n_excess*o_leak-o_excess*n_leak)/det
    leaked=(n_old*o_excess-o_old*n_excess)/det
    reconstructed_s=response*(1+(HOLMES_CONTRAST[1]-1)*w+(LEAK_CONTRAST[1]-1)*leaked)
    good=good&(w>=-1e-11)&(leaked>=-1e-11)&(w+leaked<=1+1e-11)&np.isclose(
        reconstructed_s,s,rtol=1e-10,atol=1e-11)
    return (np.where(good,REFERENCE_Z*response**.428,np.nan),
            np.where(good,w,np.nan),np.where(good,leaked,np.nan),good)


def signed_residual(ratios, templates):
    """Trial-Z plane test. Template rows are compact, HOLMES, leaked."""
    compact,old,leaked=np.asarray(templates,dtype=float)
    normal=np.cross(old-compact,leaked-compact)
    if normal.shape!=(3,) or not np.any(normal):
        raise ValueError("Independent contrasts in three ratios required")
    return np.einsum("...i,i->...",np.asarray(ratios)-compact,normal)


def profile_mixture(ratios, templates, linear_covariance):
    """Minimum quadratic loss at fixed Z over the closed light triangle.

    Use a covariance in linear ratio units. Evaluate over the full abundance
    grid and retain all competitive branches. Degenerate templates can yield
    multiple minimisers. The returned fractions give one such minimiser.
    """
    values=np.asarray(ratios,dtype=float)
    model=np.asarray(templates,dtype=float)
    if model.shape!=(3,values.size) or values.ndim!=1:
        raise ValueError("One measured spectrum and three template rows required")
    factor=np.linalg.cholesky(linear_covariance)
    offsets=solve_triangular(factor,(model-values).T,lower=True).T
    candidates=[]
    fractions=np.eye(3)
    for i,j in [(0,1),(0,2),(1,2)]:
        direction=offsets[j]-offsets[i]
        scale=np.sum(direction**2)
        distance=np.clip(-np.sum(direction*offsets[i])/scale,0.,1.) if scale else 0.
        candidates.append(fractions[i]*(1-distance)+fractions[j]*distance)
    solution=np.linalg.lstsq((offsets[1:]-offsets[0]).T,-offsets[0],rcond=None)[0]
    if np.min(solution)>=0 and solution.sum()<=1:
        candidates.append(np.r_[1-solution.sum(),solution])
    losses=np.sum(np.einsum('ij,jk->ik',candidates,offsets)**2,axis=1)
    best=np.argmin(losses)
    return losses[best],candidates[best]


def example_log_responses(holmes=.04,young_leakage=.20,count=3):
    """Columns differentiate log ratios by log Z, total HOLMES, young leakage."""
    factors=example_ratios(REFERENCE_Z,holmes,young_leakage,count)/COMPACT[:count]
    return np.column_stack((EXPONENTS[:count],
        (HOLMES_CONTRAST[:count]-1-young_leakage*(LEAK_CONTRAST[:count]-1))/(np.log(10)*factors),
        (1-holmes)*(LEAK_CONTRAST[:count]-1)/(np.log(10)*factors)))


def minimum_variance(responses, log_covariance, cutoff=1e-11):
    """First response is d log line ratio / d log Z. Null the rest.

    Supports redundant nuisance columns. Returns weights and uncertainty in
    dex, conditioning on the templates and a positive definite covariance.
    """
    factor=np.linalg.cholesky(log_covariance)
    white=solve_triangular(factor,np.array(responses,dtype=float),lower=True)
    chemistry=white[:,0]
    nuisance=white[:,1:]
    norms=np.linalg.norm(nuisance,axis=0)
    nuisance=nuisance[:,norms>0]/norms[norms>0]
    basis,singular,_=np.linalg.svd(nuisance,full_matrices=False)
    basis=basis[:,singular>cutoff]
    coeff=np.einsum("ij,i->j",basis,chemistry)
    available=chemistry-np.einsum("ij,j->i",basis,coeff)
    size=np.linalg.norm(available)
    if size<=cutoff*np.linalg.norm(chemistry):
        raise ValueError("No identifiable first-order metallicity response")
    weights=solve_triangular(factor.T,available/size**2,lower=False)
    return weights,1/size


def line_error_response(sulphur_fraction=1.4/2.4, use_decrement=True):
    """Local sensitivities to raw log flux errors for the positive dust branch.

    Rows give the four log ratios then the log total-Ha SFR proxy. Columns
    give log Ha, Hb, NII, SII6716, SII6730, OIII, OI. sulphur_fraction is
    the corrected 6716 contribution to the corrected doublet.
    """
    if not 0<=sulphur_fraction<=1:
        raise ValueError("Invalid doublet fraction")
    wave=np.array([.6562,.4861,.6583,.6716,.6730,.5006,.6300])
    k=4.05+2.659*np.where(wave<.63,-2.156+1.509/wave-.198/wave**2+.011/wave**3,
                           -1.857+1.040/wave)
    correction=np.eye(7)
    if use_decrement:
        correction+=np.outer(k/(k[1]-k[0]),correction[0]-correction[1])
    ha,hb,nitrogen,blue,red,high,neutral=correction
    doublet=sulphur_fraction*blue+(1-sulphur_fraction)*red
    return np.stack([nitrogen-ha,doublet-ha,high-hb,neutral-ha,ha])


def example_forecast(oi_error=.08):
    """Synthetic local covariance from independent log flux errors."""
    jac=line_error_response()
    errors=np.array([.02,.03,.03,.04,.05,.03,oi_error])
    return np.einsum("ij,j,kj->ik",jac,errors**2,jac)
