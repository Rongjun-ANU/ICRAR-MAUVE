"""Design checks on fixed observed support, no stage effect fit."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
from mock import read,blocks
from physics import TABLES

METRICS=['mean','gradient','scatter','sector','cov']
ANGLES=np.arange(0,180,15)

def distribution(d,z,length,angle,z_is_m13):
    """Sufficient statistics for full estimate and leave-one-sky-cell-out errors."""
    area=d['n_annuli'][:,2:6].astype(float)*np.isfinite(z[:,None])
    z=np.nan_to_num(z)-8.5
    s=d['logsfr']
    neff=area*(d['n_eff']/d['n'])[:,None]
    count=neff.sum(0)
    w=area[:,1]
    plus=np.cos(d['phi']-np.deg2rad(angle))>0
    half=min(neff[plus,1].sum(),neff[~plus,1].sum())
    group=d['group'+str(length)]
    def sums(arr):
        return np.bincount(group,weights=arr)
    def jack(arrays,stat,mask):
        if not mask: return np.nan,np.nan
        parts=np.stack([sums(item) for item in arrays])
        parts=parts[:,np.any(parts!=0,axis=0)]
        k=parts.shape[1]
        if k<4: return np.nan,np.nan
        totals=parts.sum(1,keepdims=True)
        est=stat(*totals)[0]
        with np.errstate(divide='ignore',invalid='ignore'):
            estimates=stat(*(totals-parts))
        if np.isfinite(estimates).all(): return est,np.std(estimates)*np.sqrt(k-1)
        return np.nan,np.nan
    def gradient(*cols):
        m=np.array(cols[:4])/np.array(cols[4:])
        x=np.arange(4)*.25-.375
        return (m*x[:,None]).sum(0)/(x*x).sum()
    row={'n_eff_ring':count[1],'weaker_half':half}
    ok=count[1]>=10
    estimators=[
        ([w*z,w],lambda u,a:8.5+u/a,ok),
        ([*(area*z[:,None]).T,*area.T],gradient,count.min()>=10),
        ([w*z,w*z*z,w],lambda u,v,a:np.sqrt(np.maximum(0,v/a-(u/a)**2)),ok),
        ([w*z*plus,w*plus,w*z*(~plus),w*(~plus)],lambda u,a,v,b:u/a-v/b,half>=5),
        ([w*z*s,w*z,w*s,w],lambda v,u,b,a:v/a-u*b/a**2,ok)]
    for metric,(cols,func,gate) in zip(METRICS,estimators):
        row[metric],row['se_'+metric]=jack(cols,func,gate)
    if ok and z_is_m13:
        weights=w/w.sum()
        row['cov_noise']=np.sum(weights*(1-weights)*d['cov_z_sfr'])
        row['var_noise']=np.sum(weights*(1-weights)*d['ez']**2)
        row['formal_mean']=np.sqrt(np.sum((weights*d['ez'])**2))
    return row

def calibrate(sample):
    # Empirical pre-peak scatter and orientations. Every supported galaxy is
    # equally likely. Opposite directions occur with equal probability.
    rng=np.random.default_rng(1229)
    models=pd.read_csv(TABLES/'discs.csv')
    ref=models.query('selection=="all" and model=="wind" and time==1').iloc[0]
    gated=models.query('selection=="common" and model=="wind" and time==1').iloc[0]
    result=[]
    for (diag,length),subset in sample.groupby(['indicator','block_pc']):
        for metric in METRICS:
            good=subset[subset[metric].notna()]
            if metric=='sector':
                # At least half of prospective orientations have both sides.
                good=good.groupby('galaxy',group_keys=False).filter(lambda g:len(g)>=len(ANGLES)//2)
            else:
                good=good[good.angle==0]
            counts=[good[good.stage==i].galaxy.nunique() for i in (1,2,3)]
            pool=[g[metric].to_numpy() for _,g in good[good.stage==1].groupby('galaxy')]
            if len(pool)<2: continue
            def draws(n):
                ids=rng.integers(len(pool),size=(20000,n))
                a=np.empty_like(ids,float)
                for i,x in enumerate(pool):
                    a[ids==i]=rng.choice(x,size=(ids==i).sum())
                if metric=='sector':
                    a*=rng.choice([-1,1],size=a.shape)
                return a.mean(1)
            for i in [2,3]:
                if counts[i-1]<1: continue
                noise=draws(counts[i-1])-draws(counts[0])
                cutoff=np.quantile(abs(noise),.95)
                signal=ref['delta_'+metric]
                visible_signal=gated['delta_'+metric]
                se=good[good.stage==1].groupby('galaxy')['se_'+metric].median().median()
                # Signed shift needed to clear the absolute null cutoff in the expected
                # direction in 80% of repeated comparisons (one metric at a time).
                sufficient=cutoff-np.quantile(noise*np.sign(signal),.20)
                result.append(dict(indicator=diag,block_pc=length,metric=metric,comparison=i,
                    pre=counts[0],later=counts[i-1],pre_jack=se,
                    null_sd=noise.std(),null95=cutoff,shift80=sufficient,
                    full_signal=signal,visible_signal=visible_signal,
                    ratio=abs(visible_signal)/sufficient,
                    power_full=np.mean((noise+signal)*np.sign(signal)>cutoff),
                    power_visible=np.mean((noise+visible_signal)*np.sign(visible_signal)>cutoff)))
    return pd.DataFrame(result)

def run(cache):
    rows=[]
    meta=pd.read_csv(TABLES/'coverage.csv')
    for gal in meta.itertuples():
        d=read(cache,gal.galaxy)
        for length in (300,600):
            d['group'+str(length)]=blocks(d,length)
            for indicator,z in [('M13',d['z']),('D16',d['d16'])]:
                for angle in ANGLES:
                    rows.append(dict(galaxy=gal.galaxy,stage=gal.stage,angle=angle,indicator=indicator,
                        block_pc=length,**distribution(d,z,length,angle,indicator=='M13')))
    sample=pd.DataFrame(rows)
    sample.to_csv(TABLES/'support.csv',index=False,float_format='%.10g')
    result=calibrate(sample)
    result.to_csv(TABLES/'sensitivity.csv',index=False,float_format='%.9g')
    print(result.query("indicator=='M13' and block_pc==300").round(6).to_string(index=False))

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--bins',type=Path,required=True)
    run(parser.parse_args().bins)
