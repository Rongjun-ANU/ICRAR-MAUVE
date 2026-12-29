"""Independent annuli, angular half-planes and support changes. No radial transport."""
import numpy as np
import pandas as pd
from physics import TABLES, Region, state, LIMIT, BALMER
from itertools import product

# index 1 = 0.875 Re, observable aperture. Gradients use all four annuli.
RADII = np.arange(.625,1.5,.25)[:,None]
MODELS = dict(axis={}, wind=dict(wind=.85), inherited=dict(wind=.85,az=-.055),
    positive=dict(wind=.85,az=.055), radial=dict(wind=.85,slope=.6),
    combined=dict(wind=.85,az=-.055,slope=.6),
    richer_side=dict(wind=.85,side=.30), poor=dict(wind=.85,f=.4),
    similar=dict(wind=.85,f=.95), rich=dict(wind=.85,f=1.2),
    hi_wave=dict(wind=.85,hiamp=.35), weak_side=dict(wind=.85,hiamp=-.35),
    flat_ratio=dict(wind=.85,flat=True), shallow=dict(wind=.85,grad=-.04),
    short=dict(wind=.85,pulse=.30), high_yield=dict(wind=.85,y=.049,ret=.466),
    flat_rate=dict(wind=.85,uniform=True),
    fast=dict(wind=.85,scale=2.,h=12.,m=4.,dep=1.,conv=1.,f=.95))

def field(name,angles=360):
    opts=MODELS[name].copy()
    pulse=opts.pop("pulse",None)
    theta=(np.arange(angles)+.5)*2*np.pi/angles
    cos=np.cos(theta)
    x=RADII-.875
    m=opts.get('m',6.)*np.exp(-1.7*x)
    h=(opts.get('h',8.) if not opts.get('flat') else m*8/6)*(1+opts.get('hiamp',0)*cos)
    s=opts.get('scale',1.)*(2 if opts.get('uniform') else 2+2.5*x)*(1+opts.get('wind',0)*cos)
    z=.014*10**(opts.get('grad',-.1)*x+opts.get('az',0)*cos)
    f=opts.get('f',.7)+opts.get('slope',0)*x+opts.get('side',0)*cos
    return Region(hi=h,h2=m,strip=s,dep=opts.get('dep',1.5),conv=opts.get('conv',2.),eta=.9,ret=opts.get('ret',.4),
                  yield_locked=opts.get('y',.010),z0=z,f=f),cos,pulse

def stats(a,cos,mask):
    # Equal azimuthal area at each fixed r. No empty sectors silently dropped.
    z,s=np.log10(a['z']),np.log10(a['sfr'])
    def mean(q,m=mask):
        return np.sum(np.where(m,q,0.),axis=-1)/np.maximum(m.sum(axis=-1),1)
    def half(m):
        return np.where(m.sum(-1)>0,mean(z,m),np.nan)
    avg=mean(z)
    u=z-avg[...,None]
    v=s-mean(s)[...,None]
    covered=mask.sum(-1)>0
    def central(arr):
        return np.where(covered[:,1],arr[:,1],np.nan)
    area=mask*RADII
    weights=area/np.maximum(area.sum((1,2),keepdims=True),1.e-20)
    slope=(RADII[:,0]-1)/np.sum((RADII[:,0]-1)**2)
    return dict(mean=central(avg),sfr=central(mean(s)),
        gradient=np.where(covered.all(-1),avg@slope,np.nan),
        scatter=central(np.sqrt(mean(u*u))),cov=central(mean(u*v)),
        sector=central(half(mask&(cos>0))-half(mask&(cos<0))),
        area_logz=np.where(covered.any(-1),(weights*z).sum((1,2)),np.nan),
        gas_logz=np.log10(np.divide((area*a["metals"]).sum((1,2)),(area*a["h2"]).sum((1,2)),
            out=np.full(len(z),np.nan),where=covered.any(-1))),
        area_sfr=np.where(covered.any(-1),(weights*s).sum((1,2)),np.nan))

def run_model(name,n=360,t=None):
    if t is None: t=np.round(np.arange(0,3.001,.025),5)
    p,cos,pulse=field(name,n)
    a,b=(state(p,t[:,None,None],i,pulse) for i in [False,True])
    # The physics can lack an angular dimension for a uniform input.
    for result in (a,b):
        for k in result: result[k]=np.broadcast_to(result[k],(len(t),4,n))
    full=np.ones_like(b['z'],dtype=bool)
    visible=b['sfr']>LIMIT
    base=dict(model=name,time=t,ring_visible=visible[:,1].mean(-1),
              ring_balmer=(b['sfr'][:,1]>=BALMER).mean(-1),
              all_rings_min=visible.mean(-1).min(-1),
              area_visible=(RADII*visible).sum((1,2))/(n*RADII.sum()))
    frames=[]
    for selection,ma,mb in [('all',full,full),('common',visible,visible),
                            ('own',a['sfr']>LIMIT,visible)]:
        row=dict(**base,selection=selection)
        ra,rb=stats(a,cos,ma),stats(b,cos,mb)
        for key in ra:
            row[key+'_A']=ra[key]
            row[key+'_B']=rb[key]
            row['delta_'+key]=rb[key]-ra[key]
        frames.append(pd.DataFrame(row))
    return pd.concat(frames,ignore_index=True)

def old(name,n=720):
    # Independently vary both inherited terms of the two archived discs.
    cos=np.cos((np.arange(n)+.5)*2*np.pi/n)
    def profile(r):
        z=.014*10**(-.04*(r-4)-.06*cos*('angle' in name))
        f=.5+.12*(r-4)*('radial' in name)
        return Region(hi=16*np.exp(-(r-4)/3),h2=10*np.exp(-(r-4)/3),conv=2.,dep=2.,
                      strip=1.4+.18*(r-4)+.6*cos,eta=.4,z0=z,f=f)
    def measure(strip):
        def logs(r):
            a=state(profile(r),1.,strip)
            return np.log10(a['z']),np.log10(a['sfr']*np.ones(n))
        h=1e-4
        z,s=logs(4)
        return np.array([z.mean(),s.mean(),(logs(4+h)[0]-logs(4-h)[0]).mean()/(2*h),
                         z.std(),z[cos>0].mean()-z[cos<0].mean(),np.mean((z-z.mean())*(s-s.mean()))])
    a,b=measure(False),measure(True)
    return [dict(case=name,branch=branch,**dict(zip(
        ['mean','sfr','gradient_kpc','scatter','sector','cov'],vals)))
        for vals,branch in [(a,'A'),(b,'B'),(b-a,'BA')]]

if __name__=='__main__':
    pd.concat([run_model(n) for n in MODELS]).to_csv(TABLES/'discs.csv',index=False,float_format='%.10g')
    pd.DataFrame(sum([old(n) for n in ['uniform','angle','radial','angle_radial']],[])).to_csv(
        TABLES/'original_discs.csv',index=False,float_format='%.10g')
    pd.DataFrame([dict(model=k,**v) for k,v in MODELS.items()]).to_csv(TABLES/'disc_overrides.csv',index=False)
