"""Freeze local spectroscopy. Change the support and luminosity weights separately."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
from physics import TABLES

LINES=('ha','hb','o3','n2','s1','s2')

def dot(x,y):
    """Explicit reductions avoid platform BLAS floating-status flags."""
    return np.einsum('...i,i->...',x,y)

def read(cache,name):
    with np.load(cache/(name+'.npz')) as ar:
        return {k:ar[k] for k in ar.files}

def blocks(d,length):
    # projected sky cells, 0.2 arcsec at 16.5 Mpc = 16 pc
    coords=np.stack([d['x'],d['y']],axis=1)*16.
    return np.unique(np.floor(coords/length).astype(int),axis=0,return_inverse=True)[1]

def integrated(sums):
    ha,hb,o,n,s1,s2=np.moveaxis(sums,-1,0)
    index=np.log10(o/hb/(n/ha))
    m=8.533-.214*index
    proxy=np.log10(n/(s1+s2))+.264*np.log10(n/ha)
    d=8.77+proxy+.45*(proxy+.30)**5
    assert np.all((index>=-1.1)&(index<=1.7)&(d>=7.63)&(d<=9.23))
    return m,d

def weights(cache,name='NGC4254',stage=3):
    d=read(cache,name)
    p=pd.read_csv(TABLES/'coverage_profiles.csv')
    g=pd.read_csv(TABLES/'coverage_galaxy_profiles.csv')
    target=p[(p.stage==stage)&(p.variable=='radius_re')].sort_values('left')
    donor=g[(g.galaxy==name)&(g.variable=='radius_re')].sort_values('left')
    assert np.allclose(target.left,np.arange(8)*.25) and donor.eligible.all()
    # Thin each annulus until the target fraction of the donor stellar area remains.
    prob=(target.f_chem.to_numpy()/donor.f_chem.to_numpy())
    assert ((prob>=0)&(prob<=1)).all()
    a=d['n_annuli']
    assert np.array_equal(a.sum(0),donor.n_chem.to_numpy())
    assert np.isfinite(d['d16'][d['n_profile']>0]).all()
    return d,a,prob,donor,target

def summarize(d,area,light):
    """area: selected pixels (possibly fractional) by gas ID and 0.25 Re annulus."""
    n=area.sum(1)
    z=d['z']
    s=d['logsfr']
    assert (area>=0).all() and (area<=d['n_annuli']).all()
    count=area.sum(0)
    valid=count>0
    flux=np.column_stack([d[k] for k in LINES])
    w=dot(area,light)
    sums=dot(flux.T,w)
    m13,d16=integrated(sums)
    mflat,dflat=integrated(dot(flux.T/flux[:,0],n))
    centers=np.arange(8)*.25+.125
    mean=dot(area[:,valid].T,z)/count[valid]
    grad=np.polyfit(centers[valid],mean,1)[0] if valid.sum()>1 else np.nan
    within=0.
    cov=0.
    for col,avg in zip(area[:,valid].T,mean):
        within+=dot(col,(z-avg)**2)
        cov+=dot(col,(z-avg)*(s-np.average(s,weights=col)))
    ring=area[:,3]
    front=np.cos(d['phi'])>0
    def part(select):
        return np.average(z[select],weights=ring[select]) if ring[select].sum()>0 else np.nan
    return dict(area=n.sum(),bins=(n>0).sum(),mean=dot(n,z)/n.sum(),ha_mean=np.average(z,weights=w*d['ha']),
                slope=grad,scatter=np.sqrt(within/n.sum()),cov=cov/n.sum(),
                sector=part(front)-part(~front),integrated=m13,d16=d16,
                unit_ha=mflat,unit_ha_d16=dflat,**dict(zip(LINES,sums)))

def run(cache):
    d,a,prob,donor,target=weights(cache)
    radial=pd.DataFrame(dict(center=target.center.to_numpy(),usable=donor.n_usable.to_numpy(),
        donor=donor.f_chem.to_numpy(),target=target.f_chem.to_numpy(),keep=prob,
        expected=(a*prob).sum(0)/donor.n_usable.to_numpy(),
        m13=dot(a.T,d['z'])/a.sum(0),ha=dot(a.T,d['ha'])))
    assert np.allclose(radial.expected,radial.target)
    radial.to_csv(TABLES/'mock_radial.csv',index=False)
    one=np.ones(8)
    rows=[]
    for label,area,light in [('observed',a,one),('post_profile',a*prob,one),
             ('post_and_tilt',a*prob,10**(-.3*radial.center.to_numpy())),
             ('edge_at_Re',a*(radial.center.to_numpy()<1),one)]:
        rows.append(dict(mask=label,**summarize(d,area,light)))
    for length in (300,600):
        rng=np.random.default_rng(20261229+length)
        group=blocks(d,length)
        for i in range(300):
            # One uniform draw per sky cell. All pixels of a given gas bin share
            # the draw, with the local retention threshold of each annulus.
            u=rng.random(group.max()+1)[group]
            area=a*(u[:,None]<prob)
            rows.append(dict(mask=f'patch_{length}',draw=i,**summarize(d,area,one)))
    df=pd.DataFrame(rows)
    for k in ('area','ha'):
        df[k+'_fraction']=df[k]/df[k].iloc[0]
    for k in ('mean','ha_mean','slope','scatter','cov','sector','integrated',
              'd16','unit_ha','unit_ha_d16'):
        df['delta_'+k]=df[k]-df[k].iloc[0]
    df.to_csv(TABLES/'mock.csv',index=False,float_format='%.10g')
    print(df.iloc[:4,:13].round(6).to_string(index=False))

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--bins',type=Path,required=True)
    run(parser.parse_args().bins)
