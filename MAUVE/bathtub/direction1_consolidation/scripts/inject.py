"""Overlay the paired dex changes on observed support. Never invert a spectrum."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from physics import TABLES, LIMIT, state
from discs import field
from mock import read
from sensitivity import METRICS

def metrics(z,s,w,front,ne):
    # Four rows (radii), one column per ID, shared direction within each ID.
    estimates=np.full(5,np.nan)
    count=(ne*w).sum(1)
    if count.min()>=10:
        x=np.arange(4)*.25-.375
        estimates[1]=np.sum(x*(w*z).sum(1)/w.sum(1))/np.sum(x*x)
    if count[1]>=10:
        m=w[1]/w[1].sum()
        a,b=z[1],s[1]
        estimates[0]=np.sum(m*a)
        estimates[2]=np.sqrt(np.sum(m*(a-estimates[0])**2))
        estimates[4]=np.sum(m*(a-estimates[0])*(b-np.sum(m*b)))
        n=ne*w[1]
        if min(n[front].sum(),n[~front].sum())>=5:
            estimates[3]=np.average(a[front],weights=m[front])-np.average(a[~front],weights=m[~front])
    return estimates

def trial(d,angle,name):
    p,cos,pulse=field(name,720)
    idx=(np.mod(d['phi']-np.deg2rad(angle),2*np.pi)*720/(2*np.pi)).astype(int)
    a,b=(state(p,1.,i,pulse) for i in [False,True])
    def offset(k):
        return np.log10(b[k]/a[k])[:,idx]
    base=d['n_annuli'][:,2:6].T
    ne=d['n_eff']/d['n']
    z,s=np.broadcast_arrays(d['z'],d['logsfr'],base)[:2]
    front=cos[idx]>0
    dz,ds=offset('z'),offset('sfr')
    # Isolate attenuation of the signal by angular selection in the model.
    # Keep precisely the same sectors on both sides of each difference.
    for key,area in [('observed',base),('overlap',base*(b['sfr'][:,idx]>LIMIT))]:
        before=metrics(z,s,area,front,ne)
        after=metrics(z+dz,s+ds,area,front,ne)
        yield dict(angle=angle,model=name,selection=key,**dict(zip(METRICS,after-before)))

def run(cache):
    meta=pd.read_csv(TABLES/'coverage.csv')
    results=[]
    for name in meta[meta.stage==1].galaxy:
        data=read(cache,name)
        for model in ('wind','similar','short'):
            for angle in range(0,360,15):
                for row in trial(data,angle,model):
                    results.append(dict(galaxy=name,**row))
    df=pd.DataFrame(results)
    df.to_csv(TABLES/'injections.csv',index=False,float_format='%.10g')
    rows=[]
    for (model,selection),g in df.groupby(['model','selection']):
        for k in METRICS:
            vals=g.groupby('galaxy')[k].agg(['count','mean','std'])
            vals=vals[vals['count']>=12]
            if vals.empty: continue
            # Quantiles of per-galaxy means across supported orientations.
            m=vals['mean']
            rows.append(dict(model=model,selection=selection,metric=k,n=len(m),mean=m.mean(),
                median=m.median(),p16=m.quantile(.16),p84=m.quantile(.84),
                rms_angle=np.sqrt(np.mean(vals['std']**2)),n_positive=(m>0).sum()))
    summary=pd.DataFrame(rows)
    summary.to_csv(TABLES/'recovery.csv',index=False,float_format='%.10g')
    print(summary.query("model=='wind'").round(6).to_string(index=False))

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--bins',type=Path,required=True)
    run(parser.parse_args().bins)
