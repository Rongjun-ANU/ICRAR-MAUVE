"""Independent equations, limiting cases, legacy examples and table integrity."""
import sys
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
from numpy.testing import assert_allclose as close
from scipy.integrate import solve_ivp
from physics import (ASSETS, TABLES, Region, compare, state, boundary, crossing,
                     CASES, EPS, DEPTHS, replace, LIMIT)
from discs import run_model, MODELS, old
from mock import weights, integrated, read, LINES
sys.path.insert(0,str(ASSETS/'20261222_direction1'))
sys.path.insert(0,str(ASSETS/'20261222_spatial_metallicity'))
import verify_and_plot as local
import verify_spatial as spatial

def equations(p,t,pulse):
    # Evolve HI, H2, metals, lost gas, metals carried out, newly produced metals.
    def step(u,x):
        h,m,z=x[:3]
        sf=m/p.dep
        supply=h/p.conv
        removed=p.strip*h if pulse is None or u<pulse else 0.
        locked=(1-p.ret)*sf
        loss=locked+p.eta*sf
        formed=p.yield_locked*locked
        sink=loss*z/m if m>0 else 0.
        return [-removed-supply,supply-loss,formed+p.f*p.z0*supply-sink,
                removed+loss,sink+p.z0*p.f*removed,formed]
    initial=[p.hi,p.h2,p.h2*p.z0,0.,0.,0.]
    sol=solve_ivp(step,(0,t[-1]),initial,t_eval=t,rtol=1e-12,atol=1e-14,method='DOP853')
    assert sol.success
    h,m,z,loss,metal_loss,formed=sol.y
    close(h+m+loss,p.hi+p.h2,rtol=2e-11,atol=2e-11)
    close(p.z0*p.f*h+z+metal_loss-formed,p.z0*(p.h2+p.f*p.hi),rtol=2e-11,atol=2e-12)
    return sol.y[:3]

def physics_checks():
    rng=np.random.default_rng(1229)
    cases=list(CASES.values()) + [Region(strip=1+delta) for delta in (0.,1e-11,-1e-11)]
    cases+=[Region(hi=0),Region(h2=0),Region(hi=0,h2=0),Region(yield_locked=0),
            Region(z0=0),Region(strip=0)]
    for _ in range(100):
        cases.append(Region(*rng.uniform([.2,.4,.8,.8,0,0,.25,.004,.006,.1],
                                        [12,40,4,4,9,1.4,.47,.05,.021,1.2])))
    errs=[]
    grid=np.linspace(0,3,61)
    for p in cases:
        ref=local.Region(p.hi,p.h2,p.z0,p.f*p.z0,p.yield_locked,p.ret,p.eta,p.dep,p.conv,p.strip)
        for pulse in (None,.3):
            a=state(p,grid,pulse=pulse)
            cols=np.array([a[k] for k in ['hi','h2','metals']])
            numeric=equations(p,grid,pulse)
            close(cols,numeric,rtol=2e-9,atol=3e-10)
            good=numeric[1]>1.e-6
            dz=np.max(np.abs(a['z'][good]-numeric[2,good]/numeric[1,good]),initial=0)
            assert np.isnan(a['z'][cols[1]==0]).all() and dz<1.e-8
            err=np.max(np.abs(cols-numeric),axis=1)
            errs.append([*err,dz])
            if pulse is None:
                legacy=local.solution(ref,grid)
                close(cols,legacy[:3],rtol=5e-11,atol=1e-13)
                close(a['z'],legacy[3],rtol=5e-11,atol=1e-13,equal_nan=True)
        if p.hi*p.h2*p.z0*p.strip*p.yield_locked>0:
            data=compare(p,grid[1:])
            if p.f<=1:
                diff=data['z_B']-data['z_A']
                upper=(data['z_A']-p.f*p.z0)*(data['sfr_A']/data['sfr_B']-1.)
                assert np.all((diff>0)&(diff<upper))
            assert np.all(np.diff(data['dex_sfr_BA'])<0)
            for branch in ['A','B','BA']:
                for e in EPS:
                    lo,hi=boundary(p,grid[1:],branch,e)
                    # Clipped domain endpoints belong unless the chemical limit is exact.
                    inside=(p.f>lo)&((p.f<hi)|((p.f==1.2)&(hi==1.2)))
                    assert np.array_equal(inside,abs(data['dex_z_'+branch])<e),(p,branch,e)
                for d in DEPTHS:
                    t=crossing(p,branch,d)
                    if np.isfinite(t):
                        close(compare(p,t)['dex_sfr_'+branch],-d,atol=2.e-12)
                    else: assert data['dex_sfr_'+branch][-1]>-d
    close(state(CASES['constant'],grid)['z'],.014,atol=1e-14)
    # An absolute supply fraction is still defined for metal-free initial gas.
    p=Region(z0=0.)
    ref=local.Region(p.hi,p.h2,0.,.008,p.yield_locked,p.ret,p.eta,p.dep,p.conv,p.strip)
    close(state(p,grid,supply_z=.008)['metals'],local.solution(ref,grid)[2],
          rtol=5e-11,atol=1e-13)
    # Independent leading coefficients at finite, decreasing t.
    for f in (.5,1.,1.2):
        p=Region(f=f)
        t=np.array([.001,.0005,.00025])
        c=compare(p,t)
        scale=p.strip*p.supply/p.h2
        close(c['dex_sfr_BA']/t**2,-scale/(2*np.log(10)),rtol=.003)
        if f==1:
            close((c['z_B']-c['z_A'])/t**3,p.enrich*scale/3,rtol=.003)
        else: close(c['dex_z_BA']/c['dex_sfr_BA'],f-1,rtol=.004)
    print("Histories",len(cases),"x 2 durations x 61 times. Max absolute HI, H2, metals, Z",np.max(errs,0))
    return len(cases),np.max(errs,0)

def disc_checks():
    for i,name in enumerate(['uniform','angle_radial']):
        expected=spatial.synthetic_statistics(1.,bool(i))
        row=old(name)[2]
        close([row[k] for k in ['gradient_kpc','scatter','cov','mean']],
              (expected[0]-expected[1]).ravel(),atol=1e-10)
    # Recheck the matching and curvature claim (spatial note §17).
    q=Region(hi=16,h2=10,dep=2,conv=2,eta=.4,strip=np.linspace(0,3.2,65),f=.5)
    var=state(q,2.)
    unit=state(replace(q,hi=1.,strip=1.4),2.)
    retained=q.h2*np.exp(-q.loss*2)
    fix=state(replace(q,hi=(var['h2']-retained)/(unit['h2']-retained),strip=1.4),2.)
    close(var['h2'],fix['h2'],atol=1e-11)
    for obj,straight in [(var,False),(fix,True)]:
        slopes=np.diff(obj['metals'])/np.diff(obj['h2'])
        if straight: close(slopes,slopes[0],atol=1e-11)
        else: assert (np.diff(slopes)>0).all()
    for name in MODELS:
        def trial(n):
            result=run_model(name,n,t=np.array([.3,1.,2.]))
            return result[result.selection=='all']
        s1,s2=trial(360),trial(720)
        close(s1[['delta_mean','delta_gradient','delta_scatter','delta_sector','delta_cov']],
              s2[['delta_mean','delta_gradient','delta_scatter','delta_sector','delta_cov']],atol=3e-6)
    print('Archived discs, curvature and 360/720 angular sampling verified.')

def selection_checks(cache):
    df=pd.read_csv(TABLES/'coverage.csv')
    assert df.groupby('stage').size().tolist()==[9,5,16]
    for g in df.itertuples():
        data=read(cache,g.galaxy)
        assert len(set(data['id']))==len(data['id'])==g.bins
        assert data['n'].sum()==g.n_chem
        close(data['n_eff'].sum(),g.n_eff)
    d,a,prob,donor,target=weights(cache)
    rows=pd.read_csv(TABLES/'mock.csv')
    for i,weights_i in enumerate([np.ones(8),prob,prob*10**(-.3*(np.arange(8)*.25+.125)),(np.arange(8)<4)]):
        # Independent raw, per-annulus weighted sums from individual unique IDs.
        total=np.array([sum((w*col*d[k]).sum() for w,col in zip(weights_i,a.T)) for k in LINES])
        close(total,rows.loc[i,list(LINES)].values.astype(float),rtol=2e-9)
        close(integrated(total),rows.loc[i,['integrated','d16']].values.astype(float),atol=1e-8)
    assert rows.iloc[1].delta_integrated>0 and rows.iloc[1].area_fraction<.1
    print("30 catalogues and 4 deterministic flux sums verified.")

def census():
    p=pd.read_csv(TABLES/'crossings.csv.gz')
    for name in ['A','B','BA']:
        close(p['dex_sfr_'+name],p['dex_h2_'+name],atol=1e-8)
        close(p['dex_sfr_'+name]+p['dex_z_'+name+'_example'],
              p['dex_metals_'+name+'_example'],atol=2e-8)
    close(p.f_example,.95)
    for e in EPS:
        inside=(p[f'f_min_{e}']<.95)&(p[f'f_max_{e}']>.95)
        sample=np.select([p.branch=='A',p.branch=='B'],
                         [p.dex_z_A_example,p.dex_z_B_example],default=p.dex_z_BA_example)
        assert np.array_equal(inside,abs(sample)<e)
    # Full factorial size computed separately; each A is duplicated across stripping rates.
    rows=[]
    for bounded in (False,True):
        a=p[p.supply_to_sink.between(.5,2)] if bounded else p
        for keys,g in a.groupby(['ret','yield_locked','z0','branch','loss']):
            v=g[g.strict_A if keys[3]=='A' else g.strict_B]
            for tol in EPS:
                lo=v[f'f_min_{tol}']
                hi=v[f'f_max_{tol}']
                at_095=(lo<.95)&(hi>.95)
                rows.append(dict(zip(['ret','yield_locked','z0','branch','loss'],keys))|
                      dict(near_balance=bounded,tolerance=tol,crossed=len(g),visible=len(v),
                           possible=(lo<1).sum(),at_half=((lo<.5)&(hi>.5)).sum(),
                           at_08=((lo<.8)&(hi>.8)).sum(),at_095=at_095.sum(),
                           at_095_also_faded=(at_095 & (v.dex_sfr_B<=-keys[4])).sum(),
                           min_lower_edge=lo.min()))
    pd.DataFrame(rows).to_csv(TABLES/'grid_summary.csv',index=False,float_format='%.9g')

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--bins',type=Path,required=True)
    args=parser.parse_args()
    n,errors=physics_checks()
    disc_checks()
    selection_checks(args.bins)
    census()
    pd.DataFrame([dict(histories=n,epochs=61,durations=2,
        **dict(zip(['max_hi','max_h2','max_metals','max_z'],errors)))]).to_csv(
        TABLES/'verification.csv',index=False)
