"""Static diagnostic figures for the PI notes from the saved tables."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator

root=Path(__file__).resolve().parents[1]
teal,red,ink,pale,gold='#00786c','#c05536','#1a344a','#dae6eb','#966619'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'text.color':ink,
    'axes.labelcolor':ink,'xtick.color':ink,'ytick.color':ink,'axes.edgecolor':ink,
    'axes.titlecolor':ink,'axes.spines.top':False,'axes.spines.right':False,
    'axes.titleweight':'bold','axes.titlesize':10,'legend.fontsize':8,'legend.frameon':False,
    'axes.axisbelow':True,'axes.grid':True,'grid.color':pale,'grid.linewidth':.5,
    'lines.linewidth':1.8,'pdf.fonttype':42})

def load(file):
    return pd.read_csv(root/(file+'.csv'))

def panels(a,b,h=2.85):
    fig,axes=plt.subplots(1,2,figsize=(7.4,h),layout='constrained')
    for ax,title in zip(axes,(a,b)):
        ax.set_title(title,loc='left',pad=8)
        ax.xaxis.set_major_locator(MaxNLocator(5))
    return fig,*axes

def save(fig,name):
    for ext in ['pdf','png']:
        fig.savefig(root/'figures'/(name+'.'+ext),dpi=230,bbox_inches='tight',pad_inches=.04)
    plt.close(fig)

fig,a,b=panels('A   Gas content and present supply','B   Selection bias over half a cycle',2.63)
d=load('tables/period')
for sel,lab,col in [(d.time<np.pi,'First half',red),(d.time>=np.pi,'Second half',teal)]:
    a.plot(d.gas[sel],d.supply[sel],color=col,label=lab)
a.legend(loc='upper left',handlelength=1.1)
a.set(xlabel='Molecular column',ylabel='Supply rate')
d=load('tables/stationarity').query("sample=='first half'")
labels=['Uniform','Gas','Excess','High excess','Low excess','Product']
for j,r in enumerate(d.itertuples()):
    b.plot([r.true_rate,r.stationary_rate],[j,j],color=ink,alpha=.55,zorder=1)
b.scatter(d.true_rate,range(6),label='Actual',color=teal,s=25,zorder=2)
b.scatter(d.stationary_rate,range(6),label='Inferred',color=red,marker='D',s=21,zorder=2)
b.set(yticks=range(6),yticklabels=labels,ylim=(5.6,-1.6),xlabel='Weighted mean supply')
b.legend(ncol=2,loc='upper center',handletextpad=.2)
save(fig,'stationarity')

fig,a,b=panels('A   A conversion clock','B   Other physical clocks')
density=r'$\log_{10}\, \Sigma_\star$  [$M_\odot$ kpc$^{-2}$]'
d=load('tables/clock_curves')
for r,col in [(1,ink),(4,teal),(8,red)]:
    z=d[d.rms_ratio==r]
    a.plot(z.log_density,z.covariance,label='rms ratio '+str(r),color=col)
a.set(xlim=(5,11),ylim=(-.14,.48),ylabel='Covariance / supply variance')
a.legend(ncol=1,loc='upper right',frameon=True,framealpha=.92,borderpad=.35)
d=load('researchers/3a/baseline')
for mode,col in [('one_way',ink),('gross',red)]:
    for clock,style in [('ff','-'),('orbit','--')]:
        z=d[(d.closure==mode)&(d.clock==clock)]
        b.plot(z.x,z.actual,style,color=col,label=('Net' if mode=='one_way' else 'Gross')+
               (', free fall' if clock=='ff' else ', orbital'))
b.set(xlim=(7,9),ylim=(-.55,1.05),ylabel='Covariance / gas variance')
b.legend(ncol=2,columnspacing=.5,handlelength=1.4,handletextpad=.3,loc='upper right')
for ax in (a,b):
    ax.axhline(0,lw=.8,color=ink)
    ax.axvspan(7.5,8,fc=pale,zorder=-3,alpha=.65)
    ax.set_xlabel(density)
save(fig,'clocks')

fig,a,b=panels('A   Which curve is reproduced?','B   Common input footprint',3)
d=load('researchers/3b/profiles')
f=load('researchers/3b/figure5')
z=f[f['sample']=='manuscript_zip']
a.plot(z.x,z.rho,'o-',color=ink,label='Paper I, Fig. 5',ms=4)
for label,s,col,style in [('Live reconstruction','pooled',teal,'s--'),('Secure flags','secure_fixed',red,'^-')]:
    z=d[d['sample']==s]
    a.plot(z.x,z.rho,style,color=col,label=label,ms=4)
for s,col,style in [('O3N2_M13',teal,'o-'),('O3N2_C20',ink,'x--'),('D16',red,'^-'),('PG16',gold,'s-')]:
    z=d[d['sample']==s+'_common']
    b.plot(z.x,z.rho,style,color=col,label=s.replace('_',' '),ms=4)
for ax in (a,b):
    ax.axhline(0,lw=.8,color=ink)
    ax.set(xlabel=density,ylabel='Spearman rank correlation',ylim=(-.44,.62))
    ax.legend(loc='lower right',frameon=True,framealpha=.94)
save(fig,'ranks')

fig,a,b=panels('A   Formal population slope','B   Required duration at median gas')
d=load('researchers/4a/population')
for case,label,c,style in [('FIRE','Mass only',ink,'-'),('wind','Warm wind',teal,'-'),('wind_SFR_hi','Shallower SFR exponent',red,'--')]:
    z=d[(d['case']==case)&(d.offset_dex==0)]
    a.plot(z.logM,z.slope_logZ,style,color=c,label=label)
    b.plot(z.logM,z.ideal_age_at_medians_Gyr,style,color=c)
a.axhline(0,color=ink,lw=.8)
a.set(ylabel='Slope in dex per dex',ylim=(-.46,.21))
a.legend(loc='lower right')
b.axhspan(0,13.8,color=pale)
b.axhline(13.8,color=ink,lw=.8)
b.text(9.04,16,'13.8 Gyr ceiling',fontsize=8)
b.set(ylabel='Time since onset (Gyr)',ylim=(0,None))
for ax in (a,b): ax.set_xlabel(r'$\log_{10}(M_\star/M_\odot)$')
save(fig,'ages')

fig,a,b=panels('A   Dense share of the response','B   Mass at the conditional zero')
x=np.linspace(0,4,301)
F=lambda x:1-(1+x)*np.exp(-x)
a.fill_between(x,F(x),F(2*x),color=pale)
a.plot(x,F(2*x),color=red,label='Independent patches')
a.plot(x,F(x),color=teal,label='Coherent disc')
a.axhline(.5,color=ink,lw=.8,ls=':')
a.set(xlabel='Threshold radius / SFR scale length',ylabel='Covariance weight',ylim=(0,1.04))
a.legend(loc='lower right')
d=load('researchers/4b/bounds').query('deltaZ==0')
b.fill_between(d.logSigma,d.lower_logM,d.upper_logM,color=pale)
b.plot(d.logSigma,d.lower_logM,color=red)
b.plot(d.logSigma,d.upper_logM,color=teal)
b.axhline(10.5,lw=1,ls=':',color=ink)
b.text(7.51,10.54,'Global benchmark',fontsize=8)
b.set(xlabel=r'Input $\log_{10}\,\Sigma_{\star,\rm inv}$',ylabel=r'Output $\log_{10}(M_\star/M_\odot)$',ylim=(9,10.85))
save(fig,'geometry')
