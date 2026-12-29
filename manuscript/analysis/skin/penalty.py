from pathlib import Path
import sys
home=Path(__file__).resolve().parent
sys.path.insert(0,str(home.parent/'fidelity'))
from attribution import *
dest=home/'results'
def group_test(x,n):
    idx=list(combinations(range(len(x)),n))
    z=np.full((len(idx),len(x)),-1/(len(x)-n))
    z[np.arange(len(idx))[:,None],np.array(idx)]=1/n
    return z@x
def main(v):
    rows=[];obs=[];views=[]; summary=[]
    for alpha in [0.1,1,10,100,1000,10000]:
      subset='fixed'
      conditions=times if subset in ('raw','ranks','young','fixed','adjusted') else ['m24']
      allperm=[]
      if subset=='fixed':
          q=pd.read_csv(data/'sites_grid.tsv.gz',sep='\t').dropna()
          q=q[q.pos%150<149].copy()
          q['pos0']=q.pos//150*150
          group=q.groupby(['row','pos0'])
          keep=group.mean()
          keep['n']=group.size()
          frozen=v[['row','pos0']].join(keep,on=['row','pos0'])
      for stage in conditions:
        cols=[stage+'_'+i for i in ['C1','C2','P1','P2']]
        u=v.copy()
        for col,old in zip(cols,E):u[old]=v[col]
        u['m24n']=v[stage+'n']
        if subset=='fixed':
            for col,old in zip(cols,E):u[old]=frozen[col]
            u['m24n']=frozen.n
        t=make(u,2 if subset=='two' else 1,subset)
        pred=prepare(a0).loc[t.row].reset_index(drop=True)
        for k in ['rankScore','wt']:t[k]=t[k].fillna(t[k].median())
        base=['tail_inputY','m24n']
        sequence=['gc','ncg','rankScore','soloW','w','isolated','wt']
        h=['tail_H3K9me2Y','tail_H3K27me3Y','D30_H2AZC','Y1_H3K4me1C','Y1_H3K27acC']
        for target,cols in [(base,mapping+['tail_MML_bases']+timing),(sequence,seq),(h,contexts+active)]:
            for k in cols:
                t['win_'+k]=pred[k].fillna(pred[k].median())
                target.append('win_'+k)
        predictors=base+sequence+h
        flanks=pd.read_csv(data/'sequence_rings.tsv.gz',sep='\t')
        extra=['inputY_near','inputY_far','inputY_outer','inputO_near','inputO_local','inputO_ring','inputO_far','inputO_outer','Input_Y_0','Input_Y_5000','Input_Y_50000','Input_O_0','Input_O_5000','Input_O_50000']
        for k in flanks:t[k]=flanks.loc[t.row,k].values
        for k in extra:t[k]=pred[k].fillna(pred[k].median())
        sequence+=list(flanks)
        if subset=='young':
            h=[k for k in h if 'K9Y' in k or 'K27Y' in k or 'tail_' in k]
            extra=[k for k in extra if k.startswith('inputY')]
        if subset=='adjusted':
            # Condition on pooled, label-blind level separately within each collection.
            for keys in [E,B]:
                mu=t[keys].mean(1)
                ix=np.minimum(49,(mu*50).astype(int))
                t[keys]=t[keys]-t[keys].groupby(ix).transform('mean')
        predictors=base+sequence+h+extra
        feats=['tail']+B+E
        z,w,ch=parts(t,feats+predictors)
        w0=w/w.sum()
        scores={}
        if stage==times[0]:cache={}
        for level in (1,3):
            p=z[level]
            y=p[:,0:1]
            def fit(add):
                indices=[predictors.index(s)+len(feats) for s in base+extra+add]
                return weighted(p[:,indices],y,w,ch,alpha=alpha)[:,0]
            if level not in cache:cache[level]=fit(sequence),fit(h)
            fs,fh=cache[level]
            pred=fh-fs
            rms=np.sqrt(w0@pred**2)
            ax=pred/rms
            scores[level]=((w0*ax)@p[:,1:len(feats)])*100
            views.append([alpha,stage,level,rms,1-w0@(y[:,0]-fs)**2/(w0@y[:,0]**2),1-w0@(y[:,0]-fh)**2/(w0@y[:,0]**2)])
        x=np.column_stack([scores[1],scores[3],scores[3]-scores[1]])
        for key,sel,n in [('whole',slice(0,7),3),(stage,slice(7,11),2)]:
            if key=='whole' and stage!='m24':continue
            val=x[sel]
            null=group_test(val,n)
            if key!='whole':allperm.append(null)
            for i,arr in enumerate(val):obs.append([alpha,key,(B+[stage+'_'+k for k in ('C1','C2','P1','P2')])[sel][i],int(i<n),*arr])
            for j,label in enumerate(['near','broad','interaction']):
                est=null[0,j]
                rows.append([alpha,key,t.row.nunique(),len(t),label,est,len(null),np.mean(abs(null[:,j])>=abs(est)-1e-10)])
      if len(allperm)>1:
        null=np.array(allperm)
        perm=np.array(list(product(range(6),repeat=6)))
        pooled=null[np.arange(6),perm].mean(1)
        for j,label in enumerate(['near','broad','interaction']):
            est=pooled[0,j]
            rows.append([alpha,'six',0,0,label,est,len(pooled),np.mean(abs(pooled[:,j])>=abs(est)-1e-10)])
        omit=(null[:,0].sum(0)-null[:,0])/5
        for tm,arr in zip(conditions,omit):summary.append([alpha,tm,*arr])
    for key,ls,fields in [('penalty_test',rows,'lambda stage windows tiles outcome estimate allocations p'),('penalty_profiles',obs,'lambda stage sample first near broad interaction'),('penalty_omit',summary,'lambda omitted near broad interaction'),('penalty_fit',views,'lambda stage level rms R2seq R2hist')]:
        f=pd.DataFrame(ls,columns=fields.split());f.to_csv(dest/(key+'.tsv'),sep='\t',index=False,float_format='%.11g')
        if key=='penalty_test':print(f[f.outcome=='interaction'].round(6).to_string(index=False),flush=True)
if __name__=='__main__':main(pd.read_csv(data/'tiles_processed.tsv.gz',sep='\t'))
