"""Separate physical distance from spatial averaging in mouse methylation contrasts."""
import os,sys
from pathlib import Path
for k in ('MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS'):os.environ[k]='1'
import numpy as np,pandas as pd
root=Path(__file__).resolve().parent
old=root.parent/'fidelity'
(old/'tmp').mkdir(exist_ok=True)
sys.path.insert(0,str(old))
import attribution as m
from scipy.sparse import coo_matrix
from scipy.stats import rankdata
out=root/'results'
def tab(name):return pd.read_csv(old/'results'/(name+'.tsv'),sep='\t')
def save(rows,name):
    pd.DataFrame(rows).to_csv(out/('separation_'+name+'.tsv'),sep='\t',float_format='%.11g',index=False)
def panel(t):
    pred=m.prepare(m.a0).loc[t.row].reset_index(drop=True)
    for k in ['rankScore','wt']:t[k]=t[k].fillna(t[k].median())
    base=['tail_inputY','m24n']
    seq=['gc','ncg','rankScore','soloW','w','isolated','wt']
    hist=['tail_H3K9me2Y','tail_H3K27me3Y','D30_H2AZC','Y1_H3K4me1C','Y1_H3K27acC']
    for group,keys in [(base,m.mapping+['tail_MML_bases']+m.timing),(seq,m.seq),(hist,m.contexts+m.active)]:
        for k in keys:
            t['win_'+k]=pred[k].fillna(pred[k].median())
            group.append('win_'+k)
    names=m.other+base+seq+hist
    assert len(set(names))==len(names)
    y=t.groupby('row')[names].mean()
    loc=m.a0.loc[y.index,['chr','start','end']].copy()
    loc['mid']=(loc.start+loc.end-1)//2
    loc=loc.sort_values(['chr','mid'])
    a=y.loc[loc.index].to_numpy()
    ch=pd.factorize(loc.chr)[0]
    assert np.isfinite(a).all() and len(set(ch))==19
    return a,loc.mid.to_numpy(dtype=np.int64),ch,[np.array([names.index(k) for k in piece]) for piece in (base,seq,hist)],names
pairs=[(0,2,'tail_exposure'),(0,1,'tail_whole'),(1,2,'whole_exposure')]
boot=np.random.default_rng(10826).multinomial(19,np.full(19,1/19),size=3000)
def indices(mid,ch,lo,hi):
    xx=mid+ch.astype('int64')*10**9
    assert (np.diff(xx)>0).all()
    l,r=[np.searchsorted(xx,xx+x*1000) for x in (lo,hi)]
    n=r-l
    i=np.repeat(np.arange(len(xx)),n)
    j=np.repeat(l-n.cumsum()+n,n)+np.arange(len(i))
    assert np.all(ch[i]==ch[j]) and np.all((mid[j]-mid[i]>=lo*1000)&(mid[j]-mid[i]<hi*1000))
    return i,j
def smooth(A,mid,ch,width,offset=0):
    if width==1:return A
    key=pd.factorize((mid+offset)//(width*1000)+ch.astype('int64')*10**9)[0]
    return pd.DataFrame(A).groupby(key).transform('mean').to_numpy()
def grams(A,ch,i,j,balanced=False):
    # Graph Laplacian avoids making a dense pair-by-feature matrix.
    n=len(A)
    degree=np.bincount(np.r_[i,j],minlength=n)
    w=(1/degree[i]+1/degree[j])/2 if balanced else np.ones(len(i))
    D=coo_matrix((w,(i,j)),shape=(n,n)).tocsr()
    lap=np.bincount(np.r_[i,j],weights=np.tile(w,2),minlength=n)[:,None]*A-D@A-D.T@A
    G=np.stack([A[ch==c].T@lap[ch==c] for c in range(19)])
    counts=np.bincount(ch[i],weights=w,minlength=19)
    return (G+G.transpose(0,2,1))/2,counts
def fit(G,counts,cols,penalty,weight):
    # Total pair weight at full panel equals number of windows, constant across bins.
    S=G.sum(axis=0)
    errs=[]
    for c in range(len(G)):
        T=S-G[c]
        norm=np.sqrt(np.clip(T.diagonal()[cols],0,None)/(counts.sum()-counts[c]))
        norm[norm<1e-8]=1
        H=T[np.ix_(cols,cols)]/np.outer(norm,norm)
        rhs=T[cols,:3]/norm[:,None]
        B=np.linalg.solve(H+np.eye(len(cols))*penalty*counts.sum()/weight,rhs)/norm[:,None]
        P=np.eye(len(T),3)
        P[cols]=-B
        errs.append(P.T@G[c]@P)
    return np.stack(errs)
nested={}
summary=[];pieces=[];draws={};comparisons=[]
def run(A,mid,ch,groups,mode,lo,hi,width,penalty=10,balanced=False,offset=0,eligible=None):
    i,j=indices(mid,ch,lo,hi)
    if eligible is not None:
        keep=eligible[i]&eligible[j];i,j=i[keep],j[keep]
    sm=smooth(A,mid,ch,width,offset)
    G,n=grams(sm,ch,i,j,balanced)
    base,seq,hist=groups
    es,eh,ef=[fit(G,n,c,penalty,len(A)) for c in (np.r_[base,seq],np.r_[base,hist],np.r_[base,seq,hist])]
    if mode=='primary' and width==1 and lo>=25:
        for omit in range(19):
            train=np.arange(19)!=omit
            subG=G[train]
            a,b=[fit(subG,n[train],c,penalty,int(sum(ch!=omit))) for c in (np.r_[base,seq],np.r_[base,hist])]
            for u,v,tag in pairs:
                nested[tag,lo,omit]=(a[:,u,v]-b[:,u,v]).sum()
    for u,v,lab in pairs:
        den=G[:,u,v]
        diff=es[:,u,v]-eh[:,u,v]
        hgain=(es[:,u,v]-ef[:,u,v]).sum()/den.sum()
        sgain=(eh[:,u,v]-ef[:,u,v]).sum()/den.sum()
        obs=diff.sum()/den.sum()
        np.testing.assert_allclose(obs,hgain-sgain,atol=1e-10)
        replicate=100*(boot@diff)/(boot@den)
        jk=100*(diff.sum()-diff)/(den.sum()-den)
        draws[mode,lo,width,lab]=np.r_[obs*100,replicate]
        support=np.unique(np.r_[i,j])
        r=dict(mode=mode,lo=lo,hi=hi,width=width,contrast=lab,pairs=len(i),windows=len(support),chromosomes=sum(n>0),
               covariance=den.sum()/n.sum(),hist=100*hgain,seq=100*sgain,margin=obs*100,L=np.quantile(replicate,.025),U=np.quantile(replicate,.975),
               omit_min=jk.min(),omit_max=jk.max(),min_boot_cov=(boot@den/(boot@n)).min(),positive_chromosomes=sum(diff>0),
               first_R2diff_pp=100*(es[:,u,u]-eh[:,u,u]).sum()/G[:,u,u].sum(),second_R2diff_pp=100*(es[:,v,v]-eh[:,v,v]).sum()/G[:,v,v].sum())
        for title,part in [('total',den),('seq_abs',eh[:,u,v]-ef[:,u,v]),('hist_abs',es[:,u,v]-ef[:,u,v]),('margin_abs',diff)]:
            absolute=10000*part.sum()/n.sum()
            aboot=10000*(boot@part)/(boot@n)
            r[title]=absolute
            r[title+'_L'],r[title+'_U']=np.quantile(aboot,[.025,.975])
            if mode=='primary' and lo==3200:
                if width==1:draws['abs'+title,lo,width,lab]=np.r_[absolute,aboot]
                else:
                    change=np.r_[absolute,aboot]-draws['abs'+title,lo,1,lab]
                    r[title+'_diff']=change[0]
                    r[title+'_diff_L'],r[title+'_diff_U']=np.quantile(change[1:],[.025,.975])
        summary.append(r)
        for c in range(19):
            pieces.append([mode,lo,hi,width,lab,c,n[c],den[c],diff[c]])
def compare(mode,lo,w0,lo2,w1,lab,mode2=None):
    x=draws[mode2 or mode,lo2,w1,lab]-draws[mode,lo,w0,lab]
    comparisons.append(dict(first=mode,second=mode2 or mode,contrast=lab,lo1=lo,lo2=lo2,width1=w0,width2=w1,delta=x[0],L=np.quantile(x[1:],.025),U=np.quantile(x[1:],.975)))
edges=[1,10,25,50,100,200,400,800,1600,3200,6400,12800,25600,51200]
widths=[1,10,25,50,100,250,500,1000,2000]
def main():
    v=pd.read_csv(old/'data/tiles_processed.tsv.gz',sep='\t')
    A,x,ch,groups,names=panel(m.make(v))
    assert len(A)==11640
    print(A.shape,np.quantile(np.diff(x)[np.diff(ch)==0],[0,.25,.5,.75,1]),flush=True)
    for lo,hi in zip(edges,edges[1:]):
        run(A,x,ch,groups,'primary',lo,hi,1)
    for lo in (3200,6400,12800,25600):
        for w in widths[1:]:run(A,x,ch,groups,'primary',lo,lo*2,w)
    for _,_,lab in pairs:
        compare('primary',100,1,3200,1,lab)
        compare('primary',10,1,25600,1,lab)
        for lo in (3200,6400,12800,25600):compare('primary',lo,1,lo,2000,lab)
    save(summary,'estimates')
    print(pd.DataFrame(summary).query("contrast=='tail_exposure' and (width==1 or lo==3200)")[['lo','width','pairs','windows','hist','seq','margin','L','U','first_R2diff_pp','second_R2diff_pp']].round(2).to_string(index=False),flush=True)
    # Change one measurement at a time on exactly the same pairs.
    base,seq,hist=groups
    cols=np.arange(A.shape[1])
    smooth2=smooth(A,x,ch,2000)
    for mode,selected in [('outcomes',np.arange(3)),('predictors',cols[3:]),('sequence',seq),('histone',hist),('controls',base)]:
        tmp=A.copy()
        tmp[:,selected]=smooth2[:,selected]
        run(tmp,x,ch,groups,mode,3200,6400,1)
        for _,_,lab in pairs:compare('primary',3200,1,3200,1,lab,mode)
    for offset in (500000,1000000,1500000):
        mode='shift'+str(offset)
        run(A,x,ch,groups,mode,3200,6400,2000,offset=offset)
        for _,_,lab in pairs:compare('primary',3200,1,3200,2000,lab,mode)
    local=np.array([k for k in hist if not names[k].startswith('win_') or names[k].endswith('_local')])
    assert len(local)==12
    for mode in ('local','ranks','balanced','clean','remote','lowpen','highpen','same'):
        Z,X,C,G=A,x,ch,groups
        if mode in ('ranks','clean','remote'):Z,X,C,G,_=panel(m.make(v,1,mode))
        if mode=='local':G=[base,seq,local]
        ok=None
        if mode=='same':
            ok=np.ones(len(A),bool)
            for lo in (100,3200):
                ii,jj=indices(x,ch,lo,2*lo)
                ok&=np.bincount(np.r_[ii,jj],minlength=len(A))>0
            while True:
                keep=ok.copy()
                for lo in (100,3200):
                    ii,jj=indices(x,ch,lo,2*lo)
                    e=ok[ii]&ok[jj]
                    keep&=np.bincount(np.r_[ii[e],jj[e]],minlength=len(A))>0
                if np.array_equal(ok,keep):break
                ok=keep
            Z,X,C=A[ok],x[ok],ch[ok]
        for lo,w in [(100,1),(3200,1),(3200,2000)]:
            run(Z,X,C,G,mode,lo,lo*2,w,penalty={'lowpen':1,'highpen':100}.get(mode,10),balanced=mode=='balanced')
        for _,_,lab in pairs:
            compare(mode,100,1,3200,1,lab)
            compare(mode,3200,1,3200,2000,lab)
    # Match the broader feature footprint with GC and CpG fractions and
    # include all reference input tracks in both models.
    grid=m.make(v)
    order=m.a0.loc[np.sort(grid.row.unique()),['chr','start','end']].sort_values(['chr','start'])
    assert np.array_equal(((order.start+order.end-1)//2).values,x)
    flanks=pd.read_csv(old/'data/sequence_rings.tsv.gz',sep='\t').loc[order.index]
    inp=['inputY_near','inputY_far','inputY_outer','inputO_near','inputO_local','inputO_ring','inputO_far','inputO_outer','Input_Y_0','Input_Y_5000','Input_Y_50000','Input_O_0','Input_O_5000','Input_O_50000']
    xp=m.a0.loc[order.index,inp]
    xp=xp.fillna(m.a0.loc[grid.row,inp].median())
    wide=np.column_stack([A,xp.to_numpy(),flanks.to_numpy()])
    assert np.isfinite(wide).all()
    gwide=(np.r_[base,np.arange(A.shape[1],A.shape[1]+len(inp))],np.r_[seq,np.arange(A.shape[1]+len(inp),wide.shape[1])],hist)
    for lo,w in [(100,1),(3200,1),(3200,2000)]:
        run(wide,x,ch,gwide,'expanded',lo,2*lo,w)
    for _,_,lab in pairs:
        compare('expanded',100,1,3200,1,lab)
        compare('expanded',3200,1,3200,2000,lab)
    # Copy a random representative to every anchor in each 2 Mb block.
    # This repeats endpoints as in block averaging without taking a mean.
    key=pd.factorize(ch.astype('int64')*10**9+x//2000000)[0]
    starts=np.flatnonzero(np.r_[True,np.diff(key)!=0])
    counts=np.bincount(key)
    assert np.array_equal(starts,np.cumsum(counts)-counts)
    print('Occupied blocks',len(counts),flush=True)
    rep_rng=np.random.default_rng(358801)
    for j in range(200):
        rep=starts+rep_rng.integers(counts)
        assert np.array_equal(key[rep[key]],key)
        run(A[rep[key]],x,ch,groups,'representative%03d'%j,3200,6400,1)
    # Equal-sized sets of windows pooled without preserving their physical neighbourhood.
    rng=np.random.default_rng(974735)
    for j in range(100):
        p=np.arange(len(A))
        for c in range(19):p[ch==c]=rng.permutation(p[ch==c])
        fake=smooth(A[p],x,ch,2000)[np.argsort(p)]
        run(fake,x,ch,groups,'shuffle%03d'%j,3200,6400,1)
    for _,_,lab in pairs:
        for i in range(len(edges)-2):
            compare('primary',edges[i],1,edges[i+1],1,lab)
    # Test a simple sharp transition against a ramp in log distance. Each shape
    # is fitted only to training chromosomes, using their out-of-fold residuals.
    shape(pd.DataFrame(pieces,columns='mode lo hi width contrast chromosome_index weight denominator difference'.split()))
    save(summary,'estimates')
    save(comparisons,'tests')
    save(pd.DataFrame(pieces,columns='mode lo hi width contrast chromosome_index weight denominator difference'.split()),'chromosomes')
def shape(z):
    # Nested refits exclude the outer test chromosome from the inner ridge fits.
    subset=z.query("mode=='primary' and width==1 and lo>=25")
    curves=[]
    for _,_,lab in pairs:
        tab0=subset[subset.contrast==lab]
        den,num=[tab0.pivot(index='lo',columns='chromosome_index',values=k).values for k in ['denominator','difference']]
        assert len(den)==11
        x=np.arange(len(den))
        # Unit steps between bins, or linear ramps covering at least three bin intervals.
        for typ in ['step','ramp']:
            Z=[];bounds=[]
            for l in range(1,len(x)-2):
                for h in range(l+1,len(x)-1):
                    if (typ=='step' and h-l==1) or (typ=='ramp' and h-l>=3):
                        Z.append(np.column_stack([np.ones(len(x)),np.clip((x-l)/(h-l),0,1)]))
                        bounds.append((edges[l+2],edges[h+2]))
            Z=np.stack(Z)
            for omit in range(-1,19):
                a=num.sum(1);b=den.sum(1)
                if omit>=0:
                    a=np.array([nested[lab,q,omit] for q in edges[2:-1]])
                    b=b-den[:,omit]
                y=100*a/b
                pred=Z@np.linalg.pinv(Z)@y
                loss=((pred-y)**2).mean(1)
                k=np.argmin(loss)
                held=np.nan if omit<0 else np.mean(((100*num[:,omit]-den[:,omit]*pred[k])/(b/18))**2)
                curves.append(dict(contrast=lab,form=typ,excluded=omit,start=bounds[k][0],stop=bounds[k][1],rmse=np.sqrt(loss[k]),held_loss=held,**{'kb'+str(b):p for b,p in zip(edges[2:-1],pred[k])}))
    save(curves,'shape')
if __name__=='__main__':main()
