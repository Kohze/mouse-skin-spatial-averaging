"""Build the manuscript with XeLaTeX."""
from pathlib import Path
import csv,os,sys,subprocess,re
root=Path(__file__).parent.resolve()
os.chdir(root)
titles={'Mouse': 'Spatial averaging in mouse skin'}
def esc(s):return re.sub(r'([&%$_#])',r'\\\1',s)
def build(base):
    title,keywords,body=Path(base+'.source').read_text('utf-8-sig').strip().split('\n',2)
    refs={r['key']:r for r in csv.DictReader(open(base+'-bibliography.tsv',encoding='utf-8-sig'),delimiter='\t')}
    order=[]
    def cite(m):
        nums=[]
        for k in m[1].split():
            if k not in order:order.append(k)
            id0=order.index(k)+1
            nums.append(r'\hyperlink{ref-'+str(id0)+'}{'+str(id0)+'}')
        return r'\textsuperscript{'+','.join(nums)+'}'
    body=re.sub(r'\[@([^\]]+)\]',cite,body)
    def figure(m):
        id0,caption=m[1],m[2]
        width='.92' if id0=='M7' else ''
        return r'\begin{figure}[!htbp]'+'\n\\centering\n'+r'\includegraphics[width='+width+r'\linewidth]{figures/'+id0+r'.pdf}'+'\n'+r'\caption[]{'+caption+r'}\label{fig:'+id0+r'}'+'\n\\end{figure}'
    body=re.sub(r'^!(\w+) (.+)$',figure,body,flags=re.M)
    body=re.sub(r'^### (.+)$',r'\\minorhead{\1}',body,flags=re.M)
    body=re.sub(r'^## (.+)$',r'\\subhead{\1}',body,flags=re.M)
    body=re.sub(r'^# (.+)$',r'\\tophead{\1}',body,flags=re.M)
    abstract,body=body.strip().split('\n\n',1)
    typ='Research article'
    display=title
    for start in ['predict methylation differences']:
        display=display.replace(' '+start,r'\\'+start)
    assert display.replace(r'\\',' ')==title
    doc=r'''\input{manuscript.tex}
\newcommand{\runningtitle}{'''+titles[base]+r'''}
\newcommand{\papertype}{'''+typ+r'''}
\newcommand{\papertitle}{'''+display+r'''}
\hypersetup{pdftitle={'''+title+r'''},pdfauthor={Robin Gounder and Samuel Schmidt},pdfkeywords={'''+keywords+r'''}}
\begin{document}
\frontmatter
\begin{paperabstract}
'''+abstract+r'''\par
\end{paperabstract}
\paperkeywords{'''+keywords+r'''}

'''+body
    doc+=r'''
\FloatBarrier
\tophead{References}
\begingroup\small
\setlength{\parskip}{1pt plus .3pt}\linespread{0.965}\selectfont
'''
    refsout=[]
    for i,k in enumerate(order,1):
        r=refs[k]
        au=r['author'].rstrip('.')
        ti=r['title'].strip().rstrip('.')
        jour=r['journal'] if r['journal'] else 'bioRxiv preprint'
        txt=esc(au+'. '+ti+(' ' if ti.endswith('?') else '. '))+r'\textit{'+esc(jour)+'}'
        if r['volume']:txt+=' '+r'\textbf{'+esc(r['volume'])+'}'
        if r['page']:txt+=', '+esc(r['page']).replace('-','--')
        txt+=' ('+r['year']+'). '+r'\href{https://doi.org/'+r['doi']+r'}{\nolinkurl{'+r['doi']+'}}.'
        doc+=r'\noindent\hangindent=2.2em\hangafter=1\hypertarget{ref-'+str(i)+'}{}'+str(i)+r'.\enspace '+txt+r'\par'+'\n'
        refsout.append([i,k,r['doi'],r['title']])
    doc+=r'\endgroup'+'\n'+r'\end{document}'+'\n'
    Path(base+'.tex').write_text(doc,encoding='utf8')
    with open(base+'-references.tsv','w',encoding='utf8',newline='') as f:
        csv.writer(f,delimiter='\t').writerows([['number','key','doi','title']]+refsout)
    for i in range(2):
        p=subprocess.run(['xelatex','-no-shell-escape','-interaction=nonstopmode','-halt-on-error',base+'.tex'],stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
        if p.returncode:
            print(p.stdout.decode(errors='replace')[-950:]);raise RuntimeError(base)
    print(base,len(order),[x[:120] for x in Path(base+'.log').read_text(errors='replace').splitlines() if x.startswith(('Overfull','Missing character','LaTeX Warning','Output written','Package hyperref Warning'))][:18],flush=True)
if __name__=='__main__':
    build('Mouse')
