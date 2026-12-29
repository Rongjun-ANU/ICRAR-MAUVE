"""Read-only check of the Paper I Figure 5 operator. Write small CSVs beside this script."""
from pathlib import Path
from zipfile import ZipFile
from hashlib import sha256
import re
import json
import fitz
from astropy.io import fits
import numpy as np
import pandas as pd
from scipy.stats import spearmanr, rankdata

HERE = Path(__file__).resolve().parent
MAUVE = HERE.parents[3]
EXT = MAUVE.parent / "extended"
PAPER = MAUVE / "MAUVE Rongjun Zgas-Sigma_SFR paper"
REL = PAPER / "MAUVE_MUSE_Zgas_SigmaSFR"
NOTE = "20260413_Plot_Paper_1_EW.ipynb"
FIG = "MAUVE_MUSE_SpearmanRho_vs_SigmaM_AllGalaxies_ExclNGC4383_EW.pdf"
GAL = sorted(p.name.split('_')[0] for p in EXT.glob('*_SPATIAL_BINNING_maps_extended.fits')
             if not p.name.startswith('NGC4383_'))
IND = ['O3N2_M13', 'O3N2_C20', 'D16', 'PG16']
assert len(GAL) == 13


def maps(i, gal):
    with (fits.open(EXT/f'{gal}_SPATIAL_BINNING_maps_extended.fits') as st,
          fits.open(EXT/f'{gal}_gas_BIN_maps_extended.fits') as gas,
          fits.open(EXT/f'{gal}_proxy_EW_maps.fits') as ew):
        assert 'O_H_O3N2_M14_HII' not in gas
        mass = st['LOGMASS_SURFACE_DENSITY'].data
        assert mass.shape == gas['LOGSFR_SURFACE_DENSITY_HII'].data.shape == ew['PROXY_EWHA'].data.shape
        subset = np.isfinite(mass) & (np.isfinite(gas["LOGSFR_SURFACE_DENSITY_HII"].data) |
                                     np.isfinite(gas["LOGSFR_SURFACE_DENSITY_SF"].data))
        d = dict(g=i, m=mass[subset], binid=st['BINID'].data[subset], ew=ew['PROXY_EWHA'].data[subset])
        for mask in ['HII', 'SF']:
            d[mask] = gas['LOGSFR_SURFACE_DENSITY_'+mask].data[subset]
            for ind in IND:
                d[ind+mask] = gas['O_H_'+ind+'_'+mask].data[subset]
        d['s2'] = gas['HA6562_SIGMA'].data[subset]**2 - gas['HA6562_SIGMA_CORR'].data[subset]**2
        for bpt in ['NII_BPT','SII_BPT']:
            d[bpt] = gas[bpt].data[subset]
        return pd.DataFrame({k: v.astype(v.dtype.newbyteorder('='),copy=False) if isinstance(v,np.ndarray) else v
                             for k,v in d.items()})


def select(data, ind=IND[0], mask='HII', ew=True, sigma=True, secure=False):
    ok = np.isfinite(data[mask]) & np.isfinite(data[ind+mask])
    if ew:
        ok &= np.isfinite(data.ew) & (data.ew > 6)
    if sigma:
        ok &= (data.s2 > 0) & (np.sqrt(data.s2.where(data.s2 > 0)) < 45)
    if secure:
        ok &= (data.NII_BPT == 1) & (data.SII_BPT == 1)
    return data.loc[ok,['g','m',mask,ind+mask,'binid']].rename(columns={mask:'x', ind+mask:'y'})


def clip(z):
    u = np.unique(z)
    return (z >= u.mean()-3*u.std()) & (z <= u.mean()+3*u.std())


def weighted_rank(z, w):
    _, idx = np.unique(z, return_inverse=True)
    counts = np.bincount(idx,weights=w)
    percent = (np.cumsum(counts)-.5*counts)[idx]
    return (percent-.5)/np.sqrt(np.sum(w*(percent-.5)**2))


def track(data, name, n=6, edges=None, centered=False, full=False, clipping=True, weight='pixel', byhost=None):
    m, x, y, g, bid = (data[k].to_numpy() for k in ['m','x','y','g','binid'])
    if edges is None:
        bounds = [m.min(),m.max()] if full else np.percentile(m,[2.5,97.5])
        edges = np.linspace(*bounds,n+1)
    rows = []
    for j, (lo, hi) in enumerate(zip(edges[:-1],edges[1:]),1):
        ok = (m >= lo) & ((m < hi) if j < n else (m <= hi))
        if ok.sum() < 3:
            continue
        u, v, host, bins = x[ok], y[ok], g[ok], bid[ok]
        if centered:
            for k in np.unique(host):
                u[host==k] -= u[host==k].mean()
                v[host==k] -= v[host==k].mean()
        else:
            u, v = u-u.mean(), v-v.mean()
        sel = (clip(u) & clip(v)) if clipping else np.ones(len(u),bool)
        u,v,host,bins = u[sel],v[sel],host[sel],bins[sel]
        if u.size < 3:
            continue
        e = np.arange(u.min(),u.max()+.2,.2)
        trends = sum(np.unique(v[(u>=a)&(u<b)]).size>=20 for a,b in zip(e[:-1],e[1:]))
        if trends < 3:
            continue
        cnt = np.bincount(host)
        w = np.ones(u.size)/u.size
        if weight=='galaxy':
            w = 1./(cnt[host]*np.count_nonzero(cnt))
        if weight=='bin':
            assert (bins >= 0).all() and (bins < 10**7).all()
            _, ix, freq = np.unique(host*10**7+bins.astype(np.int64),return_inverse=True,return_counts=True)
            w = 1./(freq[ix]*len(freq))
        p = np.nan
        if weight == 'pixel':
            rho, p = spearmanr(u,v)
            a,b = (rankdata(z) for z in [u,v])
            a,b = (a-a.mean())/a.std(),(b-b.mean())/b.std()
        else:
            a,b = weighted_rank(u,w),weighted_rank(v,w)
            rho = np.sum(w*a*b)
        within = between = 0.
        for k in np.unique(host):
            h = host==k
            mu, mv = np.average(a[h],weights=w[h]), np.average(b[h],weights=w[h])
            term = np.sum(w[h]*(a[h]-mu)*(b[h]-mv))
            shift = w[h].sum()*mu*mv
            within += term
            between += shift
            if byhost is not None:
                byhost.append(dict(sample=name,i=j,galaxy=GAL[k],n=h.sum(),distinct_bins=np.unique(bins[h]).size,
                                   w=w[h].sum(),within=term,between=shift))
        assert np.isclose(within+between,rho,atol=2e-10)
        rows.append(dict(sample=name,i=j,lo=lo,hi=hi,x=(lo+hi)/2,n_pre=ok.sum(),n=sel.sum(),
                         galaxies=np.count_nonzero(cnt),largest=GAL[cnt.argmax()],fraction_largest=cnt.max()/cnt.sum(),
                         n_unique_oh=np.unique(v).size,n_trends=trends,rho=rho,within=within,between=between,
                         p_nominal=p))
    return rows


def vector(blob,page):
    """Invert affine coordinates from Figure 5 grid, ticks 7 to 9 and y step 0.2."""
    pdf = fitz.open(stream=blob,filetype='pdf')
    strokes = [r for r in pdf[page].get_drawings() if r['type']=='s']
    grid = [r['rect'] for r in strokes if .68<r['color'][0]<.70]
    xs = sorted(r.x0 for r in grid if r.height>120)
    ys = sorted(r.y0 for r in grid if r.width>250)
    assert len(xs)==5 and len(ys) in (6,7)
    def ticks(a,values):
        fit = np.polyfit(a,values,1)
        assert np.max(abs(np.polyval(fit,a)-values))<1e-5
        return fit
    xx = ticks(xs,np.arange(7,9.01,.5))
    yy = ticks(ys,.6-.2*np.arange(len(ys)))
    [curve] = [r['items'] for r in strokes if len(r['items'])==5 and r['color']==(0.,0.,0.)]
    xy = np.array([[p.x,p.y] for p in [curve[0][1]]+[item[2] for item in curve]])
    return np.array([np.polyval(xx,xy[:,0]),np.polyval(yy,xy[:,1])]).T


def check_figures(base):
    tag = "MAUVE_Rongjun_Zgas_Sigma_SFR_paper"
    with ZipFile(PAPER/(tag+".zip")) as z:
        assert z.read("main.tex")== (MAUVE.parent/'further'/'paper1.tex').read_bytes()
        archive = z.read("Figs/"+FIG)
    inputs = {'manuscript_zip':(archive,0), 'manuscript_pdf':((PAPER/(tag+".pdf")).read_bytes(),10),
              'release':((REL/'Plot_Paper_1'/FIG).read_bytes(),0),
              'extended':((EXT/'Plot_Paper_1'/FIG).read_bytes(),0)}
    cells = {s:json.loads((p/NOTE).read_text())['cells'] for s,p in [('release',REL),('extended',EXT)]}
    for idx in (6,9):
        assert cells['release'][idx]['source']==cells['extended'][idx]['source']
    series = {}
    for s,(blob,pg) in inputs.items():
        pairs = vector(blob,pg)
        if s=='manuscript_zip':
            ref = pairs
        if s=='manuscript_pdf':
            assert np.max(np.abs(ref-pairs))<2e-6
        if s=='extended':
            assert np.max(np.abs(np.array([[r["x"],r["rho"]] for r in base])-pairs))<2e-6
        counts = [None]*6
        if s in cells:
            printed = ''.join(''.join(o.get('text','')) for o in cells[s][6]['outputs'])
            lines = re.findall(r'Global bin \d+ \(([0-9.]+)\): n=(\d+), r=([-0-9.]+)', printed)
            assert len(lines)==6
            counts=[int(l[1]) for l in lines]
            assert np.allclose([float(l[2]) for l in lines],pairs[:,1],atol=.0005)
            if s=='extended':
                assert counts==[r['n_pre'] for r in base]
        series[s]=[dict(sample=s,i=i+1,x=x,rho=r,n_pre=counts[i],dx_from_zip=x-ref[i,0],
                        drho_from_zip=r-ref[i,1],sha256=sha256(blob).hexdigest()) for i,(x,r) in enumerate(pairs)]
    return [r for seq in series.values() for r in seq]


def crossings(rows):
    table = []
    for name,group in pd.DataFrame(rows).groupby("sample",sort=False):
        x,y = group['x'].to_numpy(),group.rho.to_numpy()
        ix = np.flatnonzero(y[1:]*y[:-1]<0)
        if len(ix)==0:
            table.append(dict(sample=name,changes=0))
        for i in ix:
            table.append(dict(sample=name,changes=len(ix),left=x[i],right=x[i+1],rho_left=y[i],rho_right=y[i+1],
                              interpolation=x[i]-y[i]*(x[i+1]-x[i])/(y[i+1]-y[i])))
    return table


def check_individual(curves):
    records=[]
    for label,root in [('release',REL),('extended',EXT)]:
        cell = json.loads((root/NOTE).read_text())['cells'][6]
        printed = ''.join(''.join(o.get('text','')) for o in cell['outputs'])
        for line in printed.splitlines():
            if line.startswith('Processing '):
                gal = line.split()[1]
            m=re.match(r'\s+Bin (\d+) \(([0-9.]+)\): n=(\d+), r=([-0-9.]+) \(p=([+e0-9.-]+)\)',line)
            if m:
                j,x,count,rho,p = m.groups()
                records.append(dict(version=label,sample=gal,i=int(j),x=float(x),n_pre=int(count),
                                    rho=float(rho),p_nominal=float(p)))
    saved = pd.DataFrame(records)
    saved.to_csv(HERE/'cached_individual.csv',index=False)
    fresh = pd.DataFrame(curves)
    current = saved[saved.version=='extended']
    assert current['sample'].tolist()==fresh['sample'].tolist() and current.i.tolist()==fresh.i.tolist()
    assert np.allclose(current.rho,fresh.rho,atol=.0005)
    assert np.array_equal(current.n_pre,fresh.n_pre)


def run():
    data = pd.concat([maps(i,gal) for i,gal in enumerate(GAL)],ignore_index=True)
    std = select(data)
    byhost=[]
    base = track(std,'pooled',byhost=byhost)
    print(pd.DataFrame(base).to_string(index=False),flush=True)
    vect = check_figures(base)
    pd.DataFrame(vect).to_csv(HERE/'figure5.csv',index=False)
    edges = [base[0]['lo']]+[r['hi'] for r in base]
    counts, curves, moran = [], [], []
    for k,gal in enumerate(GAL):
        sub = std[std.g==k].copy()
        this = track(sub,gal)
        curves.extend(this)
        n2,s2 = (data.loc[sub.index,key] for key in ['NII_BPT','SII_BPT'])
        complete=(n2>=0)&(s2>=0)
        counts.append(dict(galaxy=gal,n=len(sub),distinct_bins=sub.binid.nunique(),n_valid_spearman=len(this),
                           shown=len(this)>2,secure_both=((n2==1)&(s2==1)).sum(),
                           nondetection_or_invalid=(~complete).sum(),ambiguous_detected=(complete&((n2==0)|(s2==0))).sum(),
                           other_detected=(complete&((n2>1)|(s2>1))).sum()))
        b = np.linspace(sub.m.min(),sub.m.max(),13)
        mid = np.searchsorted(b[1:-1],sub.m,side='right')
        for key in ('x','y'):
            sub[key] -= sub[key].groupby(mid).transform('mean')
        moran.append(sub)
    pd.DataFrame(counts).to_csv(HERE/'selection.csv',index=False)
    pd.DataFrame(curves).to_csv(HERE/'galaxies.csv',index=False)
    check_individual(curves)
    curves = list(base)
    for name,opts in [('twelve',dict(n=12)),('twelve_minmax',dict(n=12,full=True)),
                      ('galaxy_means',dict(centered=True)),('equal_galaxy',dict(weight='galaxy')),
                      ('equal_bin',dict(weight='bin')),('unclipped',dict(clipping=False))]:
        curves += track(std,name,byhost=byhost if name=='equal_galaxy' else None,**opts)
    curves += track(pd.concat(moran),'moran_offsets',edges=edges)
    for name,opts in [('no_EW',dict(ew=False)),('no_dispersion',dict(sigma=False)),('no_both',dict(ew=False,sigma=False)),
                      ('secure',dict(secure=True))]:
        sub=select(data,**opts)
        curves+=track(sub,name)
        curves+=track(sub,name+'_fixed',edges=edges,byhost=byhost if name=='secure' else None)
    detected=(data.NII_BPT>=0)&(data.SII_BPT>=0)
    curves+=track(std.loc[detected.loc[std.index]],'detected_fixed',edges=edges)
    for mask in ('HII','SF'):
        both = np.logical_and.reduce([np.isfinite(data[i+mask]) for i in IND])
        for ind in IND:
            curves += track(select(data, ind, mask),ind+'_'+mask)
            if mask=='HII':
                curves += track(select(data[both],ind,mask),ind+'_common',edges=edges)
    for k,gal in enumerate(GAL):
        curves+=track(std[std.g!=k],'omit_'+gal)
    pd.DataFrame(curves).to_csv(HERE/'profiles.csv',index=False)
    pd.DataFrame(byhost).to_csv(HERE/'contributions.csv',index=False)
    pd.DataFrame(crossings(vect+curves)).to_csv(HERE/'crossings.csv',index=False)
    print('Saved verified profiles and sensitivity checks.')


if __name__ == '__main__':
    run()
