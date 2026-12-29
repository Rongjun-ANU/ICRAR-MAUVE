"""Count available controls only. No environmental association is fitted."""
import argparse
from pathlib import Path
from itertools import product
import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment
from mock import read
from physics import TABLES

def run(cache):
    m=pd.read_csv(TABLES/'coverage.csv').set_index('galaxy')
    counts={}
    edges=np.arange(7.25,9.26,.25)
    for galaxy in m.index:
        d=read(cache,galaxy)
        v=d['n_eff']*d['n_annuli'][:,3]/d['n']
        v*=((d['sn_min']>=5)&(d['fwhm_pc']<=120))
        counts[galaxy]=np.histogram(d['logmass'],bins=edges,weights=v)[0]
    pre=m.index[m.stage==1]
    rows=[]
    for j in (2,3):
        later=m.index[m.stage==j]
        for dex in (.15,.20,.30):
            eligible=np.zeros((len(later),len(pre)),dtype=int)
            for i,g in enumerate(later):
                for k,h in enumerate(pre):
                    shared=(counts[g]>=5)&(counts[h]>=5)
                    diff=abs(m.loc[g,'mass_global']-m.loc[h,'mass_global'])
                    eligible[i,k]=int(diff<=dex and shared.sum()>=2)
                    rows.append(dict(stage=j,tolerance=dex,galaxy=g,control=h,delta_mass=diff,
                        n_common=shared.sum(),common_left=' '.join(map(str,edges[:-1][shared])),
                        eligible=eligible[i,k]))
            i,k=linear_sum_assignment(-eligible)
            print(j,dex,'later systems',int(eligible.any(1).sum()),'non-reused pairs',eligible[i,k].sum())
    pd.DataFrame(rows).to_csv(TABLES/'matches.csv',index=False,float_format='%.10g')

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--bins',type=Path,required=True)
    run(parser.parse_args().bins)
