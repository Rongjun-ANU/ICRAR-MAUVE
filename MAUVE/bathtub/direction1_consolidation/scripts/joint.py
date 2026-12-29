"""Coexistence throughout a 10 Myr grid. Continuous contrast feasibility at each epoch."""
import numpy as np
import pandas as pd
from physics import Region,TABLES,DEPTHS,EPS,boundary,state,LIMIT
from sweep import settings_grid

def run():
    rows=[]
    settings=settings_grid()
    for ret,y,z in np.unique(settings[:,6:],axis=0):
        block=settings[np.all(settings[:,6:]==[ret,y,z],axis=1)]
        p=Region(*block.T[:,:,None])
        q=(p.supply/p.h2/p.loss)[:,0]
        t=np.arange(1,301)[None,:]*.01
        a,b=state(p,t,False),state(p,t,True)
        for eps in EPS:
            la,ua=boundary(p,t,'B',eps)
            lm,um=boundary(p,t,'BA',eps)
            for depth in DEPTHS:
                abs_loss=b['h2']<=p.h2*10**(-depth)
                rel_loss=b['h2']<=a['h2']*10**(-depth)
                vis=b['sfr']>LIMIT
                gates={'B':(abs_loss,la,ua),'BA':(rel_loss,lm,um),
                       'joint':(abs_loss&rel_loss,np.maximum(la,lm),np.minimum(ua,um))}
                for label,(drop,lower,upper) in gates.items():
                    for balanced in [True,False]:
                        use=(q>=.5)&(q<=2.) if balanced else q>0
                        def count(mask):
                            return np.any(mask,axis=1)[use].sum()
                        possible=np.maximum(.3,lower)<np.minimum(1.,upper)
                        visible=drop&vis
                        row=dict(ret=ret,yield_locked=y,z0=z,branch=label,loss=depth,tolerance=eps,
                                 near_balance=balanced,N=use.sum(),dropped=count(drop),
                                 possible=count(drop&possible),visible=count(visible),
                                 possible_visible=count(visible&possible))
                        for f in [.5,.8,.95,1.]:
                            cond=(lower<f)&(upper>f)
                            row['at_'+str(f)]=count(visible&cond)
                        rows.append(row)
    data=pd.DataFrame(rows)
    data.to_csv(TABLES/'joint.csv',index=False)
    print(data.query('yield_locked==.010 and z0==.014 and near_balance and tolerance==.05').to_string(index=False))

if __name__=='__main__':
    run()
