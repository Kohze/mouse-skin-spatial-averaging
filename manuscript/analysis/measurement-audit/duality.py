"""Rotate held-out residuals into sum and difference axes in original pp units."""
from pathlib import Path
import sys
D=Path(__file__).parent.resolve()
sys.path.insert(0,str(D.parent/'skin'))
import scoring as c,separation as s
import numpy as np,pandas as pd
def main():
 rows=[]
 for panel,stage,(A,x,ch,(base,seq,hist),names) in c.grids():
    for lo,width in [(100,1),(3200,1),(3200,2000)]:
        i,j=s.indices(x,ch,lo,2*lo)
        sm=s.smooth(A,x,ch,width)
        G,n=s.grams(sm,ch,i,j)
        eb,es,eh=[s.fit(G,n,cols,10,len(A)) for cols in (base,np.r_[base,seq],np.r_[base,hist])]
        for test,delta in [('hist_seq',es-eh),('hist_controls',eb-eh),('seq_controls',eb-es)]:
            p=delta[:,0,0];q=delta[:,2,2];cov=delta[:,0,2]
            terms={'age':p,'exposure':q,'cov':cov,'mean':(p+q)/2,'sum_half':(p+q+2*cov)/4,'difference_half':(p+q-2*cov)/4}
            assert np.allclose(terms['sum_half']-terms['difference_half'],cov)
            row=dict(panel=panel,stage=stage,lo=lo,width=width,pairs=len(i),test=test)
            for k,v in terms.items():
                row[k]=10000*v.sum()/n.sum()
                row[k+'_lo'],row[k+'_hi']=np.quantile(10000*(s.boot@v)/(s.boot@n),[.025,.975])
            # Each scale uses the RMS of observed pair differences at this width and stays fixed.
            ra,re=np.sqrt(G.sum(0).diagonal()[[0,2]]/n.sum())
            for sign,key in [(1,'scaled_sum'),(-1,'scaled_difference')]:
                v=(p/ra**2+q/re**2+sign*2*cov/(ra*re))/4
                row[key]=v.sum()/n.sum()
                row[key+'_lo'],row[key+'_hi']=np.quantile((s.boot@v)/(s.boot@n),[.025,.975])
            # Check all scores also by direct evaluation of out-of-chromosome predictions.
            rows.append(row)
        if width==2000:
            preds=[]
            for cols in [np.r_[base,seq],np.r_[base,hist]]:
                e=c.predict(G,n,sm,cols,ch)
                d=e[i]-e[j]
                preds.append(np.array([np.square(d.mean(1)).mean(),np.square((d[:,0]-d[:,1])/2).mean()]))
            np.testing.assert_allclose(preds[0]-preds[1],[rows[-3]['sum_half'],rows[-3]['difference_half']],atol=1e-8)
 t=pd.DataFrame(rows)
 t.to_csv(D/'axes.tsv',sep='\t',index=False,float_format='%.11g')
 print(t.query("test=='hist_seq' and (width==2000 or stage=='m24')")[['panel','stage','lo','width','cov','age','exposure','mean','sum_half','difference_half']].round(3).to_string(index=False))
if __name__=='__main__':main()
