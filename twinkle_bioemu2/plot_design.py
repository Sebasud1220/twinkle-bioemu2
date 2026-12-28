"""Figure 1. Input sequence map and intended compositions. No simulated observations."""
from pathlib import Path
import json
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from build import ROOT, CORE, EXT, CODES, construct

# Fallback inks for a white page. Set palette.json to the repository's exact mark colors.
palette={
'WT':'#354963','DeltaCTT':'#AD4552','DeltaTail':'#147C77','DeltaCap':'#73549D','PPGG':'#C57621',
'DeltaPP':'#9D536F','DeltaZBD':'#2877A3','DeltaPrimase':'#5C7640','K623A':'#756359',
'none':'#E2E6EB','ATP':'#4875AC','GTP':'#137F74','UTP':'#CE7638','CTP':'#925688',
'dATP':'#4875AC','dGTP':'#137F74','dTTP':'#B5932E','dCTP':'#925688'}
if (ROOT/'palette.json').exists():
    palette.update(json.loads((ROOT/'palette.json').read_text()))
def style():
    mpl.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','Liberation Sans','DejaVu Sans'],
        'font.size':7.4,'figure.facecolor':'white','axes.facecolor':'white','text.color':'black',
        'axes.labelcolor':'black','xtick.color':'black','ytick.color':'black','axes.linewidth':0.65,
        'axes.spines.top':False,'axes.spines.right':False,'svg.fonttype':'none','pdf.fonttype':42,
        'svg.hashsalt':'twinkle-bioemu2','lines.linewidth':1.05,'axes.grid':False})
names={'DeltaCTT':'ΔCTT','DeltaTail':'Δtail','DeltaCap':'Δcap','DeltaPrimase':'ΔPrimase*',
       'DeltaZBD':'ΔZBD','DeltaPP':'ΔPP','Double':'Double','Triple':'Triple'}
def export(fig,name):
    out=ROOT/'figures'
    out.mkdir(exist_ok=True)
    for ext in ('svg','pdf','png'):
        fig.savefig(out/(name+'.'+ext),dpi=600,facecolor='white')
def draw():
    style()
    fig=plt.figure(figsize=(7.15,5.2))
    ax=fig.add_axes([0,0,1,1])
    ax.set(xlim=(0,715),ylim=(520,0))
    ax.axis('off')
    def txt(x,y,t,size=7.4,bold=False,ha='left',**kw):
        ax.text(x,y,t,fontsize=size,fontweight='bold' if bold else 'normal',ha=ha,va='center',**kw)
    def rect(x,y,w,h,c,**kw):
        ax.add_patch(Rectangle((x,y),w,h,facecolor=c,edgecolor='none',**kw))
    def line(x1,x2,y,c='#A3AAB1',lw=.55,ls='-'):
        ax.plot([x1,x2],[y,y],color=c,lw=lw,ls=ls,zorder=0.5,solid_capstyle='butt')
    def head(x,y,letter,label):
        txt(x,y,letter,11,True)
        txt(x+21,y,label,9,True)
    head(15,19,'A','Human Twinkle constructs')
    head(359,19,'B','Sequence at the cap and tail junction')
    x0=95
    fx=lambda i:x0+(i-32)/653*201
    bx=lambda i:366+(i-617)*17.9
    for lo,hi,name in [(617,622,'Upstream'),(623,632,'Cap'),(633,635,'Tail')]:
        mid=(bx(lo)+bx(hi))/2
        txt(mid,42,name,7.4,True,'center')
        line(bx(lo)-7,bx(hi)+7,51,'black',.65)
    for i in [617,621,623,626,628,631,633,635]:
        txt(bx(i),62,str(i),6.2,False,'center')
    for i in [32,171,376,623,684]:
        txt(fx(i),49,str(i),6.6,False,'center')
        ax.plot([fx(i)]*2,[56,62],color='black',lw=.5)
    line(fx(32),fx(685),59,'black')
    txt(330,58,'aa',7,True,'center')
    wt=dict(zip(construct('WT')[1],construct('WT')[0]))
    for k,n in enumerate(CORE+EXT):
        y=82+19*k+(14 if k>=9 else 0)
        if k==9:
            line(15,699,y-17,'#B9C1C8',.6)
        s,m,_=construct(n)
        d={i:r for i,r in zip(m,s) if i is not None}
        col=palette.get(n,'#79899C')
        txt(15,y,names.get(n,n),7.3,n=='WT')
        txt(330,y,str(len(s)),7.2,False,'center')
        line(fx(32),fx(685),y,'#B3BBC4',.85,':')
        start=None
        for i in range(32,686):
            if i in d and start is None: start=i
            if i not in d and start is not None:
                rect(fx(start),y-4.1,fx(i)-fx(start),8.2,col)
                start=None
        for i in range(617,636):
            aa=d.get(i,'–')
            changed=(aa!='–' and aa!=wt[i])
            bg='#FFD796' if changed else ('#F0F1F3' if aa=='–' else
                    '#DBEFEB' if 623<=i<=632 else '#F6EAD7' if i>=633 else '#F5F7FA')
            rect(bx(i)-8.55,y-8.4,17.1,16.8,bg)
            txt(bx(i),y,aa,7.05,changed,'center')
    txt(15,346,'* ΔPrimase contains an extra N-terminal M and C-terminal LEHHHHHH. Bars span native positions only.',7.1)
    txt(15,361,'The last four rows are additional modeled variants. Orange cells mark substitutions. Dashes mark deletions.',7.1)
    head(15,389,'C','Planned inputs per construct')
    for i,nt in enumerate(CODES):
        x=133+i*65.8
        txt(x,413,'No NTP' if nt=='none' else nt,7.4,True,'center')
        for j,y in enumerate((434,454)):
            rect(x-30,y-8.5,60,17,palette[nt],alpha=.22 if i else .65)
            txt(x,y,'200',7.25,False,'center')
    txt(15,434,'No DNA',7.4)
    txt(15,454,'Fork DNA',7.4)
    txt(15,482,'Each cell gives the target number of model samples. The first 20 count toward 200 if quality checks pass.',7.2)
    txt(15,498,'The fork contains a 20-bp duplex, a 30-nt 5′ poly(dT) arm and a 40-nt 3′ arm. No results are shown.',7.2)
    export(fig,'Twinkle_design')
    plt.close(fig)
if __name__=='__main__': draw()
