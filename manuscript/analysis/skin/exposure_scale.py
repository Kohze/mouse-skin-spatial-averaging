"""Profile-level resampling of the absolute change in relative covariance contributions."""
from separation import *
from itertools import combinations,product
def labels(n,n0):
    lists=list(combinations(range(n),n0))
    q=np.full((len(lists),n),-1/(n-n0))
    q[np.arange(len(lists))[:,None],np.array(lists)]=1/n0
    return q
def leave(n,n0):
    out=[]
    for i in range(n):
        pos=np.arange(n)<n0
        keep=np.arange(n)!=i
        out.append((pos&keep)/sum(pos&keep)-((~pos)&keep)/sum((~pos)&keep))
    return np.stack(out)
def gram_fit(G,n,cols,N,ny=14):
    total=G.sum(axis=0)
    out=np.zeros((ny,ny))
    for c in range(19):
        T=total-G[c]
        scale=np.sqrt(np.clip(T.diagonal()[cols],0,None)/(n.sum()-n[c]))
        scale[scale<1e-8]=1
        H=T[np.ix_(cols,cols)]+np.diag(scale**2*10*n.sum()/N)
        co=np.linalg.solve(H,T[cols,:ny])
        P=np.eye(len(T),ny)
        P[cols]=-co
        out+=P.T@G[c]@P
    return out[:10,10:]*1e4/n.sum()
def study(v,stage,fixed):
    t=v.copy()
    cols=[stage+'_'+l for l in ['C1','C2','P1','P2']]
    for col,name in zip(cols,m.E):
        t[name]=v[col] if fixed is None else fixed[col]
    t['m24n']=v[stage+'n'] if fixed is None else fixed.n
    t=m.make(t)
    Z,x,c,groups,names=panel(t)
    y=t.groupby('row')[m.A+m.E].mean()
    loc=m.a0.loc[y.index,['chr','start','end']].sort_values(['chr','start'])
    assert np.array_equal(x,((loc.start+loc.end-1)//2).values)
    profiles=y.loc[loc.index].values
    ag=labels(10,5)[0]
    ex=labels(4,2)[0]
    np.testing.assert_allclose(profiles[:,:10]@ag,Z[:,0],atol=1e-9)
    np.testing.assert_allclose(profiles[:,10:]@ex,Z[:,2],atol=1e-9)
    X=np.column_stack([profiles,Z[:,3:]])
    base,seq,hist=[ids+11 for ids in groups]
    young=np.array([k for k in hist if names[k-11].startswith(('tail_H3K9me2Y','tail_H3K27me3Y','win_K9Y_','win_K27Y_'))])
    assert len(young)==12
    i,j=indices(x,c,3200,6400)
    answers={'shared' if fixed is not None else 'main':hist}
    if fixed is None:answers['young']=young
    pred={k:{} for k in answers}
    for width in (1,2000):
        G,n=grams(smooth(X,x,c,width),c,i,j)
        es=gram_fit(G,n,np.r_[base,seq],len(x))
        for mode,h in answers.items():
            eh=gram_fit(G,n,np.r_[base,h],len(x))
            ef=gram_fit(G,n,np.r_[base,seq,h],len(x))
            pred[mode][width]={'margin':es-eh,'sequence':eh-ef,'histone':es-ef,'total':G.sum(0)[:10,10:14]*1e4/n.sum()}
    return pred,len(x),len(t),len(i)
def main():
    v=pd.read_csv(old/'data/tiles_processed.tsv.gz',sep='\t')
    q=pd.read_csv(old/'data/sites_grid.tsv.gz',sep='\t').dropna()
    q=q[q.pos%150<149].copy()
    q['pos0']=q.pos//150*150
    g=q.groupby(['row','pos0'])
    keep=g.mean()
    keep['n']=g.size()
    fixed=v[['row','pos0']].join(keep,on=['row','pos0'])
    labels4=labels(4,2)
    a=labels(10,5)
    age=a[0];ex=labels4[0]
    test=[];stages=[];values=[];single=[];checks=[]
    all_m={}
    for stage in ['d6','d30','d180','m12','m18','m24']:
        for grid in [None,fixed]:
            pred,n,t,p=study(v,stage,grid)
            for mode,z in pred.items():
                for kind in ['margin','histone','sequence','total']:
                    x=z[1][kind];y=z[2000][kind]
                    stat=y-x
                    m0=age@x@ex;m1=age@y@ex
                    all_m.setdefault((mode,kind),[]).append(stat)
                    null=age@stat@labels4.T
                    stages.append([mode,stage,kind,n,t,p,m0,m1,m1-m0,np.mean(np.abs(null)>=abs(m1-m0)-1e-10)])
                    if kind=='margin':
                        for j in range(4):values.append([mode,stage,m.E[j][4:],*(age@X[:,j] for X in [x,y,stat])])
                        for l,h in product([0,1],[2,3]):
                            single.append([mode,stage,l+1,h-1,age@(stat[:,l]-stat[:,h])])
    for (mode,kind),items in all_m.items():
        draws=np.array([age@Q@labels4.T for Q in items])
        null=np.array(list(product(*draws))).mean(axis=1)
        assert len(null)==46656
        av=np.mean(items,axis=0)
        obs=age@av@ex
        np.testing.assert_allclose(obs,null[0],atol=1e-9)
        tail=leave(10,5)@av@ex
        stage=(6*obs-draws[:,0])/5
        pvalue=(np.abs(null)>=abs(obs)-1e-10).mean()
        test.append([mode,kind,obs,int(sum(draws[:,0]>0)),len(null),round(pvalue*len(null)),pvalue,tail.min(),tail.max(),stage.min(),stage.max()])
    z=pd.DataFrame(stages,columns='mode stage endpoint windows tiles pairs original averaged change p'.split())
    f=pd.DataFrame(test,columns='mode endpoint mean n_positive allocations extreme p tail_min tail_max stage_min stage_max'.split())
    save(z,'stages')
    save(f,'allocations')
    save(pd.DataFrame(values,columns='mode stage pool original averaged change'.split()),'pools')
    save(pd.DataFrame(single,columns='mode stage control exposed shift'.split()),'singles')
    current=pd.read_csv(out/'separation_estimates.tsv',sep='\t').query("mode=='primary' and lo==3200 and contrast=='tail_exposure'").set_index('width')
    check=z.query("stage=='m24' and mode=='main'").set_index('endpoint')
    for ep,col in [('histone','hist_abs'),('sequence','seq_abs'),('total','total'),('margin','margin_abs')]:
        np.testing.assert_allclose(check.loc[ep,['original','averaged']].values.astype(float),current.loc[[1,2000],col],atol=2e-8)
    print(z.query("endpoint=='margin'").round(4).to_string(index=False))
    print(f[f.endpoint!='total'].round(6).to_string(index=False))
if __name__=='__main__':main()
