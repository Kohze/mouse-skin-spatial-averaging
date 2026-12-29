"""Chromosome bootstrap with each prediction model refitted on resampled training chromosomes."""
from separation import *
import time
def bootfit(G,n,cols,N,key):
    # For every distinct test chromosome, withhold ALL its copies. Bootstrap
    # multiplicities reweight training and evaluation. Shared across outcomes.
    out=np.zeros((len(boot),3,3))
    select=np.r_[0:3,cols]
    H=G[:,select][:,:,select]
    mul=boot.astype(float)
    sums=(mul@H.reshape(19,-1)).reshape(len(boot),len(select),len(select))
    nall=mul@n
    for c in range(19):
        keep=np.where(mul[:,c]>0)[0]
        if n[c]==0:continue
        for start in range(0,len(keep),128):
            ids=keep[start:start+128]
            copies=mul[ids,c,None,None]
            train=sums[ids]-copies*H[c]
            count=nall[ids]-copies[:,0,0]*n[c]
            valid=np.maximum(0,np.diagonal(train[:,3:,3:],axis1=1,axis2=2))/count[:,None]
            norm=np.where(valid<1e-16,1,np.sqrt(valid))
            x=train[:,3:,3:]/norm[:,:,None]/norm[:,None,:]+np.eye(len(cols))*10*nall[ids,None,None]/N
            y=train[:,3:,:3]/norm[:,:,None]
            coef=np.linalg.solve(x,y)/norm[:,:,None]
            f=np.concatenate([np.broadcast_to(np.eye(3),(len(ids),3,3)),-coef],axis=1)
            out[ids]=copies*f.transpose(0,2,1)@H[c]@f+out[ids]
    return out
def main():
    start=time.monotonic()
    t=m.make(pd.read_csv(old/'data/tiles_processed.tsv.gz',sep='\t'))
    A,x,ch,(base,seq,hist),names=panel(t)
    estimates=pd.read_csv(out/'separation_estimates.tsv',sep='\t')
    items=[];by={}
    for lo,width in [(100,1),(3200,1),(3200,2000)]:
        i,j=indices(x,ch,lo,2*lo)
        G,n=grams(smooth(A,x,ch,width),ch,i,j)
        raw=np.einsum('bc,cij->bij',boot,G[:,:3,:3])
        mats=[bootfit(G,n,c,len(A),str(lo)) for c in (np.r_[base,seq],np.r_[base,hist],np.r_[base,seq,hist])]
        es,eh,ef=mats
        print(lo,width,round(time.monotonic()-start,1),flush=True)
        for u,v,lab in pairs:
            exact=estimates[(estimates['mode']=='primary')&(estimates.contrast==lab)&(estimates.lo==lo)&(estimates.width==width)].iloc[0]
            ratio=raw[:,u,v]
            assert min(ratio)>0
            gain1=(es[:,u,v]-ef[:,u,v]);gain2=(eh[:,u,v]-ef[:,u,v])
            for endpoint,values in [('margin',100*(gain1-gain2)/ratio),('hist',100*gain1/ratio),('seq',100*gain2/ratio),('hist_abs',1e4*gain1/(boot@n)),('seq_abs',1e4*gain2/(boot@n)),('margin_abs',1e4*(gain1-gain2)/(boot@n))]:
                by[lo,width,lab,endpoint]=np.r_[exact[endpoint],values]
                items.append([lab,endpoint,lo,width,'point',exact[endpoint],*np.quantile(values,[.025,.5,.975])])
                if lo==3200:
                    prev=(100,1) if width==1 else (3200,1)
                    d=by[lo,width,lab,endpoint]-by[*prev,lab,endpoint]
                    items.append([lab,endpoint,lo,width,'distance' if width==1 else 'averaging',d[0],*np.quantile(d[1:],[.025,.5,.975])])
    res=pd.DataFrame(items,columns='contrast endpoint lo width comparison estimate L median U'.split())
    save(res,'refits')
    print(res.query("contrast=='tail_exposure' and endpoint=='margin'").round(3).to_string(index=False),flush=True)
if __name__=='__main__':main()
