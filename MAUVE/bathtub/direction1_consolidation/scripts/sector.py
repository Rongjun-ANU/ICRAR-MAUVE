"""Paper II NGC 4654 projected quadrants. One feasibility check on frozen support."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from physics import TABLES
from mock import read,blocks

def pilot(cache):
    d=read(cache,'NGC4654')
    g=pd.read_csv(TABLES.parent.parents[2]/'further/MAUVE_effective_radii.csv').query(
        "galaxy=='NGC4654'").iloc[0]
    pa=(g.pa_deg_east_of_north+np.rad2deg(np.arctan2(
        np.sin(d['phi'])*g.b_re_arcsec,np.cos(d['phi'])*g.a_re_arcsec)))%360
    sides=[pa>=270,(pa>=90)&(pa<180)]
    logmass=d['logmass']
    group=blocks(d,300)
    rows=[]
    for sn in (3,5):
        w=d['n_annuli'][:,3]*np.isfinite(d['d16'])*(d['sn_min']>=sn)
        for matched in (False,True):
            edges=np.arange(7.25,9.26,.25) if matched else [7.25,9.25]
            fields=[]
            for l,r in zip(edges,edges[1:]):
                pair=[w*m*(logmass>=l)*(logmass<r) for m in sides]
                ne=[np.sum(v*d['n_eff']/d['n']) for v in pair]
                if min(ne)>=5:
                    fields.append(pair)
            if not fields: continue
            a=np.array(fields)
            output=dict(sn=sn,matched=matched,strata=len(fields))
            for i,side in enumerate(['NW','SE']):
                used=a[:,i].sum(0)
                output.update({side+'_pixels':used.sum(),side+'_bins':np.sum(used>0),
                               side+'_eff':np.sum(used*d['n_eff']/d['n'])})
            keep=np.unique(group[a.sum((0,1))>0])
            for key in ('z','d16','logsfr','logmass','r','fwhm_pc','sn_min'):
                def measure(omit):
                    area=a*(group!=omit)
                    values=np.nansum(area*d[key],axis=2)/area.sum(2)
                    return np.mean(values[:,0]-values[:,1])
                output[key]=measure(-1)
                output['jack_'+key]=np.std([measure(i) for i in keep])*np.sqrt(len(keep)-1)
            rows.append(output)
    df=pd.DataFrame(rows)
    print(df.round(5).to_string(index=False))
    df.to_csv(TABLES/'sector_check.csv',index=False,float_format='%.10g')

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--bins',type=Path,required=True)
    pilot(parser.parse_args().bins)
