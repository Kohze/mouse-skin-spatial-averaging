"""Post hoc profile sensitivity for the fixed 3.2-6.4 Mb contrast. No model selection."""
import exposure_scale as e
from itertools import product
import numpy as np
import pandas as pd
def main():
    v=pd.read_csv(e.old/'data/tiles_processed.tsv.gz',sep='\t')
    q=pd.read_csv(e.old/'data/sites_grid.tsv.gz',sep='\t').dropna()
    q=q[q.pos%150<149].copy()
    q['pos0']=q.pos//150*150
    g=q.groupby(['row','pos0'])
    keep=g.mean()
    keep['n']=g.size()
    fixed=v[['row','pos0']].join(keep,on=['row','pos0'])
    groups={'main':[], 'young':[], 'shared':[]}
    stages=['d6','d30','d180','m12','m18','m24']
    for stage in stages:
        for grid in [None,fixed]:
            pred,*_=e.study(v,stage,grid)
            for mode,z in pred.items():
                groups[mode].append(z[2000]['margin']-z[1]['margin'])
    sets=e.labels(10,5)
    pools=e.labels(4,2)
    base=pd.read_csv(e.out/'separation_stages.tsv',sep='\t')
    out=[]
    for mode,G in groups.items():
        draw=sets@np.array(G).mean(0)@pools[0]
        allfour=np.array([sets@x@pools.T for x in G])
        ref=base[(base['mode']==mode)&(base.endpoint=='margin')].set_index('stage')
        np.testing.assert_allclose(allfour[:,0,0],ref.loc[stages,'change'],atol=1e-8)
        for k in [6,5]:
            Z=allfour[:k]
            obs=Z[:,0,0].mean()
            age=Z[:,:,0].mean(axis=0)
            if k==6:np.testing.assert_allclose(age,draw,atol=1e-8)
            allocations=np.array(list(product(*Z[:,0,:]))).mean(1)
            signs=np.array(list(product([-1,1],repeat=k)))@Z[:,0,0]/k
            counts=[]
            for dist in [age,allocations,signs]:
                counts.extend([int((abs(dist)>=abs(obs)-1e-9).sum()),len(dist)])
            out.append([mode,k,obs,Z[:,0,0].min(),Z[:,0,0].max(),*counts])
    report=pd.DataFrame(out,columns='panel collections mean_change_pp2 smallest largest age_extreme age_total exposure_extreme exposure_total sign_extreme sign_total'.split())
    print(report.round(5).to_string(index=False))
    report.to_csv(e.root/'Profile-sensitivity.tsv',index=False,sep='\t',float_format='%.11g')
if __name__=='__main__':main()

