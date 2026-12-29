"""All seven figures. PDF for print and same-source PNG for Markdown."""
import argparse
from pathlib import Path
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
import numpy as np
import pandas as pd
from physics import (ROOT,TABLES,Region,CASES,EPS,compare,replace,state,LIMIT,boundary)
from mock import weights,blocks

FIG=ROOT/'figures'
FIG.mkdir(exist_ok=True)
INK='#163048'
TEAL='#007d76'
BLUE='#26599e'
OCHRE='#c35615'
PURPLE='#84507f'
GREY='#647487'
PALE='#e7eef3'
STAGES=[BLUE,'#12805b','#c54c3c']
mpl.rcParams.update({'font.size':10,'font.family':'DejaVu Sans','axes.titlesize':10.8,
    'axes.titleweight':'bold','axes.labelsize':10,'axes.labelcolor':INK,'axes.titlecolor':INK,
    'text.color':INK,'xtick.color':INK,'ytick.color':INK,'axes.edgecolor':'#91a1ae',
    'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.7,'axes.axisbelow':True,
    'axes.grid':True,'grid.color':PALE,'grid.linewidth':.7,'legend.fontsize':9.3,
    'legend.frameon':False,'xtick.labelsize':9.4,'ytick.labelsize':9.4,'pdf.fonttype':42,
    'mathtext.fontset':'dejavusans','lines.linewidth':2.,'legend.handlelength':2.1,
    'axes.titlepad':8,'savefig.bbox':'tight','savefig.pad_inches':.08})

def dat(name): return pd.read_csv(TABLES/(name+'.csv'))
def save(fig,name):
    for fmt in ('pdf','png'):
        fig.savefig(FIG/(name+'.'+fmt),dpi=260,facecolor='white')
    plt.close(fig)
def title(ax,i,s):
    ax.set_title(chr(97+i)+'   '+s,loc='left')
def line(ax,y=0): ax.axhline(y,color=GREY,lw=.9,zorder=1)
def key(fig,handles,labels,n=3,top=1.):
    fig.legend(handles,labels,ncol=n,loc='lower center',bbox_to_anchor=(.5,top),
               columnspacing=1.6)
def axes(n=2,h=4.9):
    fig,ax=plt.subplots(n,2,figsize=(8,h),squeeze=False)
    fig.subplots_adjust(wspace=.34,hspace=.60,left=.1,right=.98,top=.94,bottom=.12)
    return fig,ax.ravel()

def evolution():
    fig,ax=axes(h=5.3)
    t=np.linspace(0,2.2,401)
    data=compare(Region(),t)
    cut=t[data['strict_B']][-1]
    for i,(k,scale,label,ylabel) in enumerate([
        ('sfr',1000,'Star formation',r'$\Sigma_{\rm SFR}$  ($10^{-3}\ M_\odot\,{\rm yr}^{-1}\,{\rm kpc}^{-2}$)'),
        ('h2',1,'Molecular reservoir',r'$\Sigma_{\rm H_2}$  ($M_\odot\,{\rm pc}^{-2}$)'),
        ('metals',1,'Metals in molecular gas',r'$\Sigma_Z$  ($M_\odot\,{\rm pc}^{-2}$)'),
        ('z',1,'Metal mass fraction',r'$\log_{10}[Z_{\rm gas}(t)/Z_{\rm gas}(0)]$')]):
        a=ax[i]
        title(a,i,label)
        a.axvspan(cut,2.2,color=PALE,zorder=-3)
        for branch,c,ls in [('A',BLUE,'--'),('B',OCHRE,'-')]:
            val=data[k+'_'+branch]*scale if k!='z' else data['dex_z_'+branch]
            a.plot(t,val,ls,color=c)
            a.scatter(1.,np.interp(1.,t,val),color=c,s=26,ec='white',lw=.6,zorder=4)
        a.set(xlim=(0,2.2),ylabel=ylabel,ylim=(0,None))
        if i>1: a.set_xlabel('Exposure time (Gyr)')
    ax[0].axhline(LIMIT*1e3,color=GREY,ls=':',lw=1.4)
    key(fig,ax[0].lines[:2]+[mpl.patches.Patch(facecolor=PALE)],
        ['Starvation','Starvation + stripping','Below illustrative H II limit in B'],top=.985)
    save(fig,'01_histories')

def limits():
    fig,ax=axes(1,3.15)
    fig.subplots_adjust(bottom=.21,top=.88,wspace=.3)
    t=np.linspace(.001,3.,601)
    ref=Region()
    for j,branch in enumerate(['B','BA']):
        a=ax[j]
        title(a,j,['From the initial state','Relative to starvation'][j])
        x=-compare(ref,t)['dex_sfr_'+branch]
        for eps,col in zip(EPS[::-1],['#bedcde','#5ca9a6','#0d6565']):
            lo,hi=boundary(ref,t,branch,eps)
            a.fill_between(x,lo,hi,color=col,lw=0,label=f'< {eps:.2f} dex')
        for loss in (.3,.5,1.): a.axvline(loss,color=INK,lw=.9,ls=':')
        a.axhline(1.,c=GREY,ls='--',lw=1.)
        a.axvline(np.interp(1.104,t,x),color=OCHRE,lw=1.7)
        a.set(xlim=(0,1.06),ylim=(0,1.2),xticks=[0,.3,.5,.75,1.],
              xlabel='SFR suppression (dex)')
        a.grid(False)
    ax[0].set_ylabel(r'Supply ratio  $Z_\Phi/Z_{\rm gas}(0)$')
    key(fig,list(ax[0].collections)+[Line2D([],[],color=OCHRE)],
        ['< 0.10 dex','< 0.05 dex','< 0.03 dex','H II limit in B'],n=4,top=1.02)
    save(fig,'02_boundaries')

def contrast():
    fig,ax=axes(h=5.5)
    f=np.linspace(.3,1.2,251)
    for i,hi in enumerate([2.,8.,12.,]):
        p=Region(hi=hi,f=f)
        d=compare(p,np.full_like(f,1.))
        for j,branch in enumerate(['B','BA']):
            ax[j].plot(f,d['dex_z_'+branch],color=[BLUE,TEAL,OCHRE][i],
                    ls=['--','-',':'][i],label=r'$\Sigma_{\rm HI}(0)=$ '+str(int(hi)))
    for i,a in enumerate(ax[:2]):
        title(a,i,['Absolute enrichment at 1 Gyr','Stripping offset at 1 Gyr'][i])
        a.set(xlim=(.3,1.2),xticks=[.3,.5,.7,.9,1.1],xlabel=r'Supply ratio  $Z_\Phi/Z_{\rm gas}(0)$',
              ylabel=r'$\Delta\log_{10}Z_{\rm gas}$ (dex)')
        a.axhspan(-.05,.05,color=PALE,zorder=-3)
        a.axvline(1,c=GREY,lw=.9)
        line(a)
    key(fig,ax[0].lines[:3],[l.get_label() for l in ax[0].lines[:3]],top=1.)
    t=np.linspace(0,2.,501)
    title(ax[2],2,'Changing the yield')
    title(ax[3],3,'Changing the exposure')
    for case,col,ls in [('stellar_yield',PURPLE,'-.'),('reference',TEAL,'-'),('low_yield',BLUE,'--')]:
        p=CASES[case]
        ax[2].plot(t,compare(p,t)['dex_z_BA'],ls,color=col,label=f'y = {p.yield_locked:.3f}')
    for pulse,col,ls,lbl in [(None,TEAL,'-','Sustained'),(.3,OCHRE,'--','0.3 Gyr episode')]:
        d=compare(Region(),t,pulse)
        ax[3].plot(t,d['dex_z_BA'],ls,color=col,label=lbl)
        j=np.where(d['dex_sfr_BA']<=-.3)[0][0]
        ax[3].scatter(t[j],d['dex_z_BA'][j],s=35,color=col,ec='white',lw=.6,zorder=5)
    for a in ax[2:]:
        a.set(xlim=(0,2.),ylim=(0,None),xlabel='Time (Gyr)',ylabel='Matched offset (dex)')
        a.axhline(.05,lw=.9,ls=':',color=GREY)
        a.legend(loc='upper left',fontsize=8.4)
    save(fig,'03_contrast')

def spatial():
    d=dat('discs')
    fig,ax=axes(3,7.2)
    fig.subplots_adjust(top=.96,hspace=.51,wspace=.35,bottom=.08)
    for i,(metric,desc,unit,factor) in enumerate([
        ('mean','Ring mean','dex',1),('gradient','Radial gradient',r'dex per $R_{\rm e}$',1),
        ('scatter','Azimuthal scatter','dex',1),('sector','Stronger minus weaker side','dex',1),
        ('cov','Local covariance',r'$10^{-3}$ dex$^2$',1000),('sfr','Star formation','dex',1)]):
        a=ax[i]
        title(a,i,desc)
        line(a)
        for m,c,ls in [('wind',TEAL,'-'),('combined',OCHRE,'--'),('short',BLUE,'-.'),('fast',PURPLE,':')]:
            g=d.query("model==@m and selection=='all' and time<=2")
            a.plot(g.time,g['delta_'+metric]*factor,c=c,ls=ls,lw=2.1)
        a.axvline(1,c=GREY,ls=':',lw=.9)
        a.set(ylabel='Change ('+unit+')',xlim=(0,2))
        if i>3: a.set_xlabel('Time (Gyr)')
    key(fig,ax[0].lines[1:5],['Asymmetric','Inherited + radial','0.3 Gyr episode','Fast supply'],n=4,top=1.01)
    save(fig,'04_spatial')

def sensitivity():
    fig=plt.figure(figsize=(8,5.55))
    gs=fig.add_gridspec(2,2,height_ratios=[1,1.15],hspace=.62,wspace=.36)
    a,b,t=fig.add_subplot(gs[0,0]),fig.add_subplot(gs[0,1]),fig.add_subplot(gs[1,:])
    title(a,0,'Inherited structure')
    d=dat('discs')
    for name,c,ls in [('wind',TEAL,'-'),('inherited',OCHRE,'--')]:
        g=d.query("model==@name and selection=='all' and time<=2")
        a.plot(g.time,g.delta_scatter,color=c,ls=ls,label='Uniform' if name=='wind' else 'Inherited')
    a.set(xlabel='Time (Gyr)',ylabel='Scatter change (dex)',xlim=(0,2))
    a.legend(loc='upper left',fontsize=8)
    title(b,1,'Loss of outer sectors')
    for sel,c,ls in [('all',TEAL,'-'),('common',OCHRE,'--')]:
        g=d.query("model=='wind' and selection==@sel and time<=2")
        b.plot(g.time,g.delta_gradient,color=c,ls=ls,label='Full' if sel=='all' else 'Surviving')
    b.set(xlabel='Time (Gyr)',ylabel=r'Change (dex per $R_{\rm e}$)',xlim=(0,2))
    b.legend(loc='lower left',fontsize=8)
    line(a);line(b)
    title(t,2,'Expected signal relative to a galaxy-level detection threshold')
    bench=dat('sensitivity').query("block_pc==300 and indicator=='M13' and comparison==2").set_index('metric')
    recovered=dat('recovery').query("selection=='overlap' and model=='wind'").set_index('metric')
    x=[0,1,2,3,4]
    keys=['mean','gradient','scatter','sector','cov']
    for sig,c,off,label in [(bench.full_signal,BLUE,-.13,'Uniform ring, full support'),
                  (recovered['mean'],OCHRE,.13,'Injected on pre-peak maps, surviving sectors')]:
        y=(abs(sig)/bench.shift80).loc[keys]
        t.bar(np.array(x)+off,y,width=.25,color=c,label=label)
    t.axhline(1.,color=INK,lw=1.,ls='--')
    t.set(xticks=x,xticklabels=['Mean','Gradient','Scatter','Sector contrast','Covariance'],
          ylabel=r'$|\mathrm{signal}|$ / shift for 80% recovery',ylim=(0,1.48))
    t.legend(loc='upper center',ncol=2,fontsize=8.3)
    save(fig,'05_selection')

def coverage():
    fig,ax=axes(h=5.5)
    data=dat('coverage_profiles')
    obs=dat('coverage')
    for i,group in enumerate(['Pre-peak','Close to peak','Post-peak']):
        col=STAGES[i]
        for j,variable in enumerate(['radius_re','log_sigma_star']):
            g=data[(data.stage==i+1)&(data.variable==variable)]
            if j: g=g[g.left.between(7.25,9.)]
            a=ax[j]
            a.plot(g.center,g.f_chem*100,color=col,marker=['o','s','^'][i],ms=4.5,label=group)
            a.fill_between(g.center,g.f_chem_p16*100,g.f_chem_p84*100,alpha=.11,color=col)
        g=obs[obs.stage==i+1]
        for j,stat in enumerate(['n_eff','ez_median']):
            a=ax[j+2]
            x=i+np.linspace(-.19,.19,len(g))
            a.scatter(x,g[stat],color=col,marker=['o','s','^'][i],s=23,alpha=.8)
            a.plot([i-.26,i+.26],[g[stat].median()]*2,c=INK,lw=1.7)
    for i,desc in enumerate(['Radial coverage','Local stellar density','Spatial sampling','Propagated line errors']):
        title(ax[i],i,desc)
    for a in ax[:2]: a.set(ylabel='Usable area with O3N2 (%)',ylim=(0,75))
    ax[0].set(xlabel=r'Radius  $R/R_{\rm e}$',xlim=(0,2.))
    ax[1].set(xlabel=r'$\log_{10}[\Sigma_\star / (M_\odot\,{\rm kpc}^{-2})]$',xlim=(7.25,9.25))
    ax[2].set(yscale='log',ylabel='Nominal resolution elements')
    ax[3].set(ylabel='Median M13 uncertainty (dex)',ylim=(0,None))
    for a in ax[2:]:
        a.set(xticks=[0,1,2],xticklabels=['Pre','Close','Post'],xlim=(-.5,2.5))
    key(fig,*ax[0].get_legend_handles_labels(),top=1.)
    save(fig,'06_coverage')

def truncation(cache):
    d,a,p,donor,target=weights(cache)
    group=blocks(d,300)
    keep=np.random.default_rng(20261529).random(group.max()+1)[group,None]<p
    fig,ax=axes(2,h=6.6)
    fig.subplots_adjust(hspace=.47,wspace=.37,top=.93,bottom=.15)
    for i,w in enumerate([a.sum(1),(a*keep).sum(1)]):
        title(ax[i],i,['NGC 4254   ·   measured','Same disc   ·   one mask'][i])
        mask=w>0
        x=d['r']*np.cos(d['phi'])
        y=d['r']*np.sin(d['phi'])
        im=ax[i].scatter(x[mask],y[mask],c=d['z'][mask],s=1.5+.17*w[mask],
                    cmap='viridis',vmin=8.49,vmax=8.65,edgecolor='none',rasterized=True)
        ax[i].set(aspect='equal',xlim=(-2.06,2.06),ylim=(-2.06,2.06),
                  xticks=range(-2,3),yticks=range(-2,3),xlabel=r'Major axis ($R_{\rm e}$)',
                  ylabel=r'Scaled minor axis ($R_{\rm e}$)')
    pos=ax[1].get_position()
    cax=fig.add_axes([pos.x1+.024,pos.y0,.014,pos.height])
    fig.colorbar(im,cax=cax,label=r'M13  $12+\log_{10}(\mathrm{O/H})$')
    title(ax[2],2,'Fraction of reliable area')
    for tab,c,desc in [(donor,'#00dbc2','NGC 4254'),(target,OCHRE,'Post-peak target')]:
        ax[2].plot(tab.center,tab.f_chem*100,c=c,marker='o',mec=INK,mew=.6,ms=5,label=desc)
    ax[2].set(xlim=(0,2),ylim=(0,96),xlabel=r'Radius  $R/R_{\rm e}$',ylabel='Chemical coverage (%)')
    ax[2].legend(loc='center right',fontsize=8.1)
    title(ax[3],3,'Integrated shift from selection')
    mock=dat('mock')
    g=mock[mock['mask']=='patch_300']
    edges=np.arange(-.012,.068,.0025)
    for k,lbl,c in [('delta_integrated','O3N2',TEAL),('delta_d16','D16',PURPLE)]:
        ax[3].hist(g[k],bins=edges,histtype='stepfilled',color=c,alpha=.7,label=lbl)
        ax[3].axvline(mock[k].iloc[1],color=c,ls='--',lw=1.6)
    ax[3].set(xlabel='Change in integrated abundance (dex)',ylabel='Mask realisations')
    ax[3].legend(loc='upper right',fontsize=8.4)
    save(fig,'07_truncation')

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--bins',type=Path,required=True)
    cache=parser.parse_args().bins
    evolution()
    limits()
    contrast()
    spatial()
    sensitivity()
    coverage()
    truncation(cache)
