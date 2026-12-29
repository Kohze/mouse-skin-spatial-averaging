from split import *
def weighted(X,Y,w,ch,alpha=10):
    # All columns are deviations from a mean within each chromosome.
    result=np.zeros_like(Y)
    for c in np.unique(ch):
        test=ch==c
        tr=~test
        x1,x2=X[tr],X[test]
        norm=np.sqrt((w[tr]@(x1*x1))/w[tr].sum())
        norm[norm<1e-8]=1
        x1=x1/norm
        x2=x2/norm
        tx=x1.T*w[tr]
        beta=np.linalg.solve(tx@x1+alpha*np.eye(X.shape[1]),tx@Y[tr])
        result[test]=x2@beta
    return result
def attribution(v):
    rows=[];sens=[]
    for subset in ['raw','clean','remote','two','ranks']:
        t=make(v,2 if subset=='two' else 1,subset)
        pred=prepare(a0).loc[t.row].reset_index(drop=True)
        for k in ['rankScore','wt','early','entropy']:t[k]=t[k].fillna(t[k].median())
        base=['tail_inputY','m24n']
        sequence=['gc','ncg','rankScore','soloW','w','isolated','wt']
        h=['tail_H3K9me2Y','tail_H3K27me3Y','D30_H2AZC','Y1_H3K4me1C','Y1_H3K27acC']
        change=['tail_H3K9me2change','tail_H3K27me3change','D6_H2AZchange','D30_H2AZchange','Y1_H3K4me1change','Y1_H3K27acchange']
        sets={'base':base,'seq':sequence,'hist':h,'change':change}
        for key,vars0 in [('base',mapping+['tail_MML_bases']),('seq',seq),('hist',contexts+active),('timing',timing),('change',agechange)]:
            for k in vars0:
                t['win_'+k]=pred[k].fillna(pred[k].median())
                sets.setdefault(key,[]).append('win_'+k)
        predictors=sum(sets.values(),[])
        assert len(set(predictors))==len(predictors)
        z,w,ch=parts(t,other+predictors)
        boot=indexboot(ch)
        for level,p in zip(levels[:4],z[:4]):
            Y=p[:,:3]
            ixz={'base':['base'],'sequence':['base','seq'],'histone':['base','hist'],'both':['base','seq','hist'],'timing':['base','timing'],'timing_sequence':['base','timing','seq'],'timing_histone':['base','timing','hist'],'full':['base','seq','hist','timing'],'full_change':['base','seq','hist','timing','change']}
            errors={'raw':Y}
            for model,pieces in ixz.items():
                indices=[predictors.index(k)+3 for g in pieces for k in sets[g]]
                X=p[:,indices]
                errors[model]=Y-weighted(X,Y,w,ch)
            for i,j in [(0,1),(0,2),(1,2)]:
                def pool(v):return np.bincount(ch,weights=w*v)
                U={m:pool(e[:,i]*e[:,j]) for m,e in errors.items()}
                for m,r in U.items():
                    xx=pool(Y[:,i]**2).sum()
                    yy=pool(Y[:,j]**2).sum()
                    cov=U['raw'].sum()
                    ex=pool(errors[m][:,i]**2).sum()
                    ey=pool(errors[m][:,j]**2).sum()
                    rows.append([subset,level,other[i],other[j],m,t.row.nunique(),1-ex/xx,1-ey/yy,1-r.sum()/cov,r.sum()/np.sqrt(ex*ey),r.sum()/w.sum()])
                for kind,m1,m2 in [('seq','base','sequence'),('hist','base','histone'),('hist_after_seq','sequence','both'),('seq_after_hist','histone','both'),('hist_after_timing_seq','timing_sequence','full'),('seq_after_timing_hist','timing_histone','full'),('changes','full','full_change')]:
                    reduction=U[m1]-U[m2]
                    qu=boot@reduction/(boot@U['raw'])
                    sens.append([subset,level,other[i],other[j],kind,reduction.sum()/U['raw'].sum(),*np.quantile(qu,[.025,.975]),(reduction>0).sum()])
    write(pd.DataFrame(rows,columns=['subset','level','a','b','model','windows','r2a','r2b','removed','resid_r','cov']),'attribution')
    z=pd.DataFrame(sens,columns=['subset','level','a','b','increment','removed','L','U','chrpos'])
    write(z,'attribution_gains')
    print(z.query('subset=="raw" and a=="tail" and b=="imq"').pivot(index='increment',columns='level',values='removed').round(3).to_string())
if __name__=='__main__':attribution(pd.read_csv(data/'tiles_processed.tsv.gz',sep='\t'))
