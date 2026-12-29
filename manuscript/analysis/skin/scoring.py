"""Separate changes in scoring from changes in fitting at fixed pair weights."""
import separation as s
import numpy as np
import pandas as pd

stages=['d6','d30','d180','m12','m18','m24']
def grids():
    v=pd.read_csv(s.old/'data/tiles_processed.tsv.gz',sep='\t')
    q=pd.read_csv(s.old/'data/sites_grid.tsv.gz',sep='\t').dropna()
    q=q[q.pos%150<149].copy()
    q['pos0']=q.pos//150*150
    g=q.groupby(['row','pos0'])
    keep=g.mean()
    keep['n']=g.size()
    fixed=v[['row','pos0']].join(keep,on=['row','pos0'])
    for stage in stages:
        for mode,d in [('main',v),('shared',fixed)]:
            t=v.copy()
            for name,end in zip(s.m.E,['C1','C2','P1','P2']):
                t[name]=d[stage+'_'+end]
            t['m24n']=d[stage+'n'] if mode=='main' else d.n
            yield mode,stage,s.panel(s.m.make(t))

def predict(G,n,A,cols,ch):
    # Convert estimated coefficients back to original units before use on either grid.
    R=np.empty((len(A),2))
    for k in range(19):
        T=G[np.arange(19)!=k].sum(0)
        scale=np.sqrt(np.clip(T.diagonal()[cols],0,None)/(n.sum()-n[k]))
        scale[scale<1e-8]=1
        H=T[np.ix_(cols,cols)]+np.diag(scale**2*10*n.sum()/len(A))
        co=np.linalg.solve(H,T[np.ix_(cols,[0,2])])
        Z=A[ch==k]
        R[ch==k]=100*(Z[:,[0,2]]-Z[:,cols]@co)
    return R

def terms(R,block,i,j,ch,n):
    def groupmean(D):
        return np.bincount(block,weights=D)/np.bincount(block)
    u,v=R.T
    a,b=groupmean(u),groupmean(v)
    cov=groupmean(u*v)-a*b
    def sums(x):return np.bincount(ch[i],weights=x,minlength=19)
    I,J=block[i],block[j]
    raw=sums((u[i]-u[j])*(v[i]-v[j]))
    avg=sums((a[I]-a[J])*(b[I]-b[J]))
    within=sums(cov[I]+cov[J])
    rep=avg+within
    # Directly enumerate all possible representatives of 12 selected block pairs.
    for t in np.linspace(0,len(i)-1,12,dtype=int):
        one,two=np.flatnonzero(block==I[t]),np.flatnonzero(block==J[t])
        if I[t]==J[t]:raise AssertionError
        exact=((u[one,None]-u[two])*(v[one,None]-v[two])).mean()
        formula=(a[I[t]]-a[J[t]])*(b[I[t]]-b[J[t]])+cov[I[t]]+cov[J[t]]
        np.testing.assert_allclose(exact,formula,rtol=0,atol=1e-9)
    return np.stack((raw,avg,within,rep))

def matrix(panel):
    A,x,ch,groups,names=panel
    block=pd.factorize(ch.astype('int64')*10**9+x//2000000)[0]
    i,j=s.indices(x,ch,3200,6400)
    base,seq,hist=groups
    out=[]
    for width in [1,2000]:
        G,n=s.grams(s.smooth(A,x,ch,width),ch,i,j)
        vals=[]
        for cols in [np.r_[base,seq],np.r_[base,hist],np.r_[base,seq,hist]]:
            R=predict(G,n,A,cols,ch)
            vals.append(terms(R,block,i,j,ch,n))
        es,eh,ef=vals
        out.append(np.stack([es-eh,es-ef,eh-ef]))
    return np.stack(out),n

def main():
    targets=pd.read_csv(s.out/'separation_stages.tsv',sep='\t').set_index(['mode','stage','endpoint'])
    rows=[]
    for mode,stage,p in grids():
        z,n=matrix(p)
        weights=np.vstack([np.ones(19),s.boot])
        def record(op,values):
            x=(weights@values)/(weights@n)
            rows.append([mode,stage,target,len(p[0]),int(n.sum()),op,x[0],*np.quantile(x[1:],[.025,.975])])
            return x[0]
        for j,target in enumerate(['margin','histone','sequence']):
            a,b,w,q=z[0,j]
            c,d,r,t=z[1,j]
            base=record('raw_fit_raw_score',a)
            record('raw_fit_mean_score',b)
            record('mean_fit_raw_score',c)
            full=record('mean_fit_mean_score',d)
            record('score_under_raw_fit',b-a)
            record('refit_under_mean_score',d-b)
            record('refit_under_raw_score',c-a)
            record('score_under_mean_fit',d-c)
            record('interaction',d-c-b+a)
            record('observed_change',d-a)
            record('raw_fit_uniform_representatives',q)
            record('mean_fit_uniform_representatives',t)
            record('raw_fit_endpoint_change',q-a)
            record('raw_fit_within_removed',-w)
            record('mean_fit_endpoint_change',t-c)
            record('mean_fit_within_removed',-r)
            np.testing.assert_allclose([base,full],targets.loc[(mode,stage,target),['original','averaged']].values.astype(float),atol=2e-8,rtol=0)
            np.testing.assert_allclose(q-a-w,b-a,atol=1e-8)
            np.testing.assert_allclose(t-c-r,d-c,atol=1e-8)
    df=pd.DataFrame(rows,columns='mode stage endpoint windows pairs comparison estimate lo hi'.split())
    s.save(df,'scoring')
    print(df.query("mode=='main' and stage=='m24' and endpoint=='margin'")[['comparison','estimate','lo','hi']].round(5).to_string(index=False))
    print(df.query("endpoint=='margin'").pivot(index=['mode','stage'],columns='comparison',values='estimate')[['observed_change','score_under_raw_fit','score_under_mean_fit','refit_under_raw_score','refit_under_mean_score']].round(4))
if __name__=='__main__':main()

