"""Exact same- versus different-window evaluation of held-out, fine-resolution residuals."""
from scoring import s,grids,predict
import numpy as np
import pandas as pd

def compare(UV,block,multiplicity,I,J,grp):
    u,v=UV.T
    a,b,p=[np.bincount(block,weights=w)/multiplicity for w in [u,v,u*v]]
    c=p-a*b
    avg=(a[I]-a[J])*(b[I]-b[J])
    same=avg+c[I]+c[J]
    other=avg-c[I]/(multiplicity[I]-1)-c[J]/(multiplicity[J]-1)
    # Verify all ordered, non-overlapping products in a deterministic sample of block pairs.
    for t in np.linspace(0,len(I)-1,7,dtype=int):
        L,R=np.flatnonzero(block==I[t]),np.flatnonzero(block==J[t])
        if len(L)*len(R)>1600:continue
        X,Y=np.repeat(L,len(R)),np.tile(R,len(L))
        outer=np.outer(u[X]-u[Y],v[X]-v[Y])
        skip=(X[:,None]!=X[None,:])&(Y[:,None]!=Y[None,:])
        np.testing.assert_allclose([outer[skip].mean(),outer.mean(),outer.trace()/len(X)],
                                   [other[t],avg[t],same[t]],atol=2e-8,rtol=0)
    return np.stack([np.bincount(grp,weights=vec,minlength=19) for vec in (same,avg,other,other-same)])

def main():
    out=[]
    for mode,stage,(A,x,ch,groups,names) in grids():
        block=pd.factorize(ch.astype('int64')*10**9+x//2000000)[0]
        m=np.bincount(block)
        i,j=s.indices(x,ch,3200,6400)
        G,n=s.grams(A,ch,i,j)
        good=(m[block[i]]>1)&(m[block[j]]>1)
        u,v=i[good],j[good]
        assert (block[u]!=block[v]).all()
        def agg(UV):return compare(UV,block,m,block[u],block[v],ch[u])
        base,seq,hist=groups
        es,eh,ef=[agg(predict(G,n,A,cols,ch)) for cols in (np.r_[base,seq],np.r_[base,hist],np.r_[base,seq,hist])]
        W=np.vstack((np.ones(19),s.boot))
        totals=W@np.bincount(ch[u],minlength=19)
        assert np.all(totals>0)
        for k,r in [('margin',es-eh),('histone',es-ef),('sequence',eh-ef),('total',agg(100*A[:,[0,2]]))]:
            for op,q in zip(['same','independent','distinct','distinct_minus_same'],r):
                val=(W@q)/totals
                out.append([mode,stage,len(i),len(u),len(np.unique(np.r_[block[u],block[v]])),k,op,val[0],*np.quantile(val[1:],[.025,.975])])
    t=pd.DataFrame(out,columns='mode stage eligible retained blocks endpoint comparison estimate lo hi'.split())
    s.save(t,'distinct')
    print(t.query("endpoint=='margin' and comparison=='distinct'").round(4).to_string(index=False))
    print(t.query("mode=='main' and stage=='m24'").pivot(index='comparison',columns='endpoint',values='estimate').round(5))
if __name__=='__main__':main()

