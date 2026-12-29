"""Crossings + visibility and co-existence intervals for the matched histories."""
from physics import (Region,CASES,DEPTHS,EPS,Emission,SFR_INITIAL,TABLES,
                     compare,boundary,crossing,asdict,line_limit)
import numpy as np
import pandas as pd
import itertools

def timeseries():
    frames,intervals,params,events = [],[],[],[]
    for name,base in CASES.items():
        params.append(dict(case=name,**asdict(base),supply_to_sink=base.supply/base.h2/base.loss,
                           initial_dz=base.enrich-base.z0*(1-base.f)*base.supply/base.h2))
        for pulse in (None,.3):
            mode = 'constant' if pulse is None else 'episode'
            t=np.linspace(0,3,3001)
            data=compare(base,t,pulse)
            frame=pd.DataFrame(data)
            frame['case'],frame['mode']=name,mode
            frames.append(frame.iloc[::10])
            for branch in ('A','B','BA'):
                z,s = data['dex_z_'+branch],data['dex_sfr_'+branch]
                visible=data['strict_A'] if branch=='A' else data['strict_B']
                def first_cross(arr,k):
                    i=np.flatnonzero(arr>=k)
                    if not i.size: return np.nan
                    j=i[0]
                    return t[j-1]+(t[j]-t[j-1])*(k-arr[j-1])/(arr[j]-arr[j-1])
                events.append(dict(case=name,mode=mode,branch=branch,
                    **{'time_loss_'+str(k):first_cross(-s,k) for k in DEPTHS},
                    **{'time_abs_dz_'+str(k):first_cross(abs(z),k) for k in EPS},
                    last_visible=t[visible].max() if visible.any() else np.nan))
                for d,e in itertools.product(DEPTHS,EPS):
                    for gate in (False,True):
                        ok=(-s>=d)&(abs(z)<e)&(visible if gate else True)
                        ends=np.diff(np.r_[False,ok,False].astype(int))
                        i,j=np.where(ends==1)[0],np.where(ends==-1)[0]-1
                        intervals.append(dict(case=name,mode=mode,branch=branch,loss=d,tolerance=e,
                            require_visible=gate,n_intervals=len(i),span_gyr=(j-i).sum()*.001,
                            intervals_gyr=' | '.join(f'{t[l]:.3f}-{t[h]:.3f}' for l,h in zip(i,j))))
    pd.concat(frames).to_csv(TABLES/'tracks.csv',index=False,float_format='%.9g')
    for rows,filename in [(intervals,'windows'),(params,'cases'),(events,'timing')]:
        pd.DataFrame(rows).to_csv(TABLES/(filename+'.csv'),index=False,float_format='%.9g')
    gates=[]
    for old,mode in itertools.product((1e8,2e8,4e8,8e8),('strict','class2')):
        limits=Emission(old=old).limits(mode)
        gates.append(dict(old=old,mode=mode,sfr_min=line_limit(old,mode),
                          **{k:v*SFR_INITIAL for k,v in limits.items()}))
    pd.DataFrame(gates).to_csv(TABLES/'visibility.csv',index=False)

def settings_grid():
    # Fixed columns imply ratio and initial imbalance. Keep published yield pairs.
    chem=[(.4,.010,.014),(.4,.005,.014),(.4,.010,.007),(.4,.010,.021),
          (.307,.012,.020),(.305,.023,.020),(.466,.049,.020),(.439,.044,.020)]
    gas=itertools.product([2,6,8,10,12],[1,2,4,10,20,40],[1.,2.,4.],
                          [1.,2.,4.],[.5,2.,4.,6.],[0.,.4,.9,1.4])
    return np.array([(*g,*c) for g,c in itertools.product(gas,chem)])

def grid():
    settings=settings_grid()
    p=Region(*settings.T)
    base=dict(zip(list(asdict(Region()))[:-1],settings.T))
    base.update(ratio=p.hi/p.h2,supply_to_sink=p.supply/p.loss/p.h2)
    frames=[]
    for branch,d in itertools.product(('A','B','BA'),DEPTHS):
        t=crossing(p,branch,d)
        data=compare(p,t)
        tab=pd.DataFrame(dict(**base,time=t,branch=branch,loss=d))
        for key in ['sfr_A','sfr_B','h2_A','h2_B','dex_sfr_A','dex_sfr_B','dex_sfr_BA',
                    'dex_h2_A','dex_h2_B','dex_h2_BA','retained_A','retained_B',
                    'age_A','age_B','balmer_A','balmer_B','strict_A','strict_B']:
            tab[key]=data[key]
        # Explicit point experiment in addition to the continuous f bounds.
        tab['f_example']=p.f
        for key in ['z_A','z_B','metals_A','metals_B','dex_z_A','dex_z_B','dex_z_BA',
                    'dex_metals_A','dex_metals_B','dex_metals_BA']:
            tab[key+'_example']=data[key]
        for e in EPS:
            lo,hi=boundary(p,t,branch,e)
            tab[f'f_min_{e}'],tab[f'f_max_{e}']=lo,hi
        frames.append(tab.dropna(subset=['time']))
    pd.concat(frames).to_csv(TABLES/'crossings.csv.gz',index=False,float_format='%.9g',
                               compression=dict(method='gzip',mtime=0))
    rows=[]
    for name,p in CASES.items():
        for branch,d in itertools.product(('A','B','BA'),DEPTHS):
            t=crossing(p,branch,d)
            row=dict(case=name,branch=branch,loss=d,**compare(p,t))
            for e in EPS:
                row[f'f_min_{e}'],row[f'f_max_{e}']=boundary(p,t,branch,e)
            rows.append(row)
    pd.DataFrame(rows).to_csv(TABLES/'case_crossings.csv',index=False,float_format='%.9g')
    pd.DataFrame([dict(loss=d,tolerance=e,contrast_max=(1-10**-e)/(1-10**-d),
                       contrast_min=(1-10**e)/(1-10**-d))
                  for d,e in itertools.product(DEPTHS,EPS)]).to_csv(
                      TABLES/'contrast.csv',index=False,float_format='%.10g')

if __name__=='__main__':
    timeseries()
    grid()
