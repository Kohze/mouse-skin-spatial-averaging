"""Post hoc held-out single-outcome checks of the mouse covariance result."""
import scoring as c
import separation as s
import pandas as pd
import numpy as np

def main():
    rows=[]
    archive=pd.read_csv('results/separation_estimates.tsv',sep='\t')
    for panel,stage,(A,x,ch,(base,seq,hist),names) in c.grids():
        for lo,width in [(100,1),(3200,1),(3200,2000)]:
            i,j=s.indices(x,ch,lo,2*lo)
            G,n=s.grams(s.smooth(A,x,ch,width),ch,i,j)
            eb,es,eh,ef=[s.fit(G,n,cols,10,len(A)) for cols in (base,np.r_[base,seq],np.r_[base,hist],np.r_[base,seq,hist])]
            for u,field in [(0,'first_R2diff_pp'),(2,'second_R2diff_pp')]:
                den=G[:,u,u]
                num=es[:,u,u]-eh[:,u,u]
                delta=100*num.sum()/den.sum()
                if panel=='main' and stage=='m24':
                    v=archive.query("mode=='primary' and contrast=='tail_exposure' and lo==@lo and width==@width")
                    np.testing.assert_allclose(delta,v[field].item(),atol=1e-6)
                draws=100*(s.boot@num)/(s.boot@den)
                low,high=np.quantile(draws,[.025,.975])
                rows.append(dict(panel=panel,stage=stage,lo_kb=lo,width_kb=width,pairs=len(i),outcome=names[u],
                    seq_over_controls_pp=100*(eb[:,u,u]-es[:,u,u]).sum()/den.sum(),
                    hist_over_controls_pp=100*(eb[:,u,u]-eh[:,u,u]).sum()/den.sum(),
                    seq_gain_pp=100*(eh[:,u,u]-ef[:,u,u]).sum()/den.sum(),
                    hist_gain_pp=100*(es[:,u,u]-ef[:,u,u]).sum()/den.sum(),
                    hist_minus_seq_pp=delta,lower=low,upper=high))
    t=pd.DataFrame(rows)
    t.to_csv('Outcome-checks.tsv',sep='\t',index=False,float_format='%.10g')
    print(t.query("panel=='main' and stage=='m24'").round(2).to_string(index=False))
    print(t.query("width_kb==2000").groupby(['panel','outcome']).hist_minus_seq_pp.agg(['min','max']))
if __name__=='__main__':main()
