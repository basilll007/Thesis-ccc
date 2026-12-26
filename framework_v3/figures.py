"""Vector publication figures and 600 dpi LZW TIFFs from the saved analyses."""
from pathlib import Path
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import PercentFormatter
import numpy as np
import pandas as pd
from PIL import Image
import io

root=Path(__file__).resolve().parent
figs=root.parent/'figs'
figs.mkdir(exist_ok=True)
teal='#00756F'; rust='#AE4616'; navy='#142F44'; blue='#356599'; gray='#586D7D'; light='#D4DFE4'
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'axes.labelsize':8,
    'pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'none','axes.titlesize':9,
    'axes.titleweight':'bold','axes.titlecolor':navy,'text.color':navy,'xtick.color':navy,
    'ytick.color':navy,'axes.labelcolor':navy,'xtick.labelsize':7.3,'ytick.labelsize':7.3,
    'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,
    'axes.edgecolor':'#B4C3CB','axes.linewidth':.6,'xtick.major.size':2,'ytick.major.size':0,
    'legend.frameon':False,'legend.fontsize':7.5,'axes.axisbelow':True})
def save(fig,name):
    fig.canvas.draw()
    for ext,dpi in [('pdf',600),('svg',600),('png',320)]:
        fig.savefig(figs/(name+'.'+ext),dpi=dpi,facecolor='white')
    buf=io.BytesIO()
    fig.savefig(buf,format='png',dpi=600,facecolor='white')
    Image.open(buf).convert('RGB').save(figs/(name+'.tif'),dpi=(600,600),compression='tiff_lzw')
    plt.close(fig)

def legend(fig,y,labels,colors,markers):
    fig.legend([Line2D([],[],marker=m,color=c,markerfacecolor=c,lw=0,ms=5) for c,m in zip(colors,markers)],
               labels,loc='center',bbox_to_anchor=(.53,y),ncol=len(labels),handletextpad=.12,columnspacing=1.8)

axis='CAF_CXCL12_mac_C1Q'
data=pd.read_csv(root/'fresh/benchmark.csv')
b=data[(data.axis==axis)&(data.test=='combined')]
obs=pd.read_csv(root/'results/tumours.csv',dtype={'group':str})
def title(ax,label,s):
    ax.set_title(label+'   '+s,loc='left',pad=8)
def link(ax,y,aa,bb):
    ax.hlines(y,aa,bb,lw=1,color='#ABBCC5')
    ax.scatter(aa,y,c=gray,s=16,marker='s',zorder=4,edgecolors='white',linewidths=.4)
    ax.scatter(bb,y,c=teal,s=19,marker='o',zorder=5,edgecolors='white',linewidths=.4)

def power():
    fig,axs=plt.subplots(1,3,figsize=(7.15,3.03))
    fig.subplots_adjust(left=.09,right=.977,top=.82,bottom=.28,wspace=.32)
    specs=[('A','Ligand only','ligand'),('B','Shared receptor RNA','observed_gate'),('C','Split receptor RNA','split_gate')]
    for j,(lab,header,prefix) in enumerate(specs):
        ax=axs[j]
        sub=b[b.signal & b.scenario.str.startswith(prefix+'_')].sort_values('scenario')
        for key,col,m,style in [('reference',gray,'s','--'),('v3',teal,'o','-')]:
            x=[.1,.25,.5]
            ax.plot(x,100*sub[key],style,marker=m,color=col,lw=1.3,ms=4.6,markeredgecolor='white',markeredgewidth=.45)
        ax.set_ylim(-3,104)
        ax.set_xlim(.06,.54)
        ax.set_xticks([.10,.25,.50],['0.10','0.25','0.50'])
        ax.set_yticks([0,25,50,75,100])
        ax.axhline(80,color=light,ls=':',lw=1)
        ax.grid(axis='y',color='#E0E8EB',lw=.65)
        if j==0: ax.set_ylabel('Sensitivity (%)')
        else: ax.tick_params(labelleft=False)
        title(ax,lab,header)
    fig.text(.53,.136,'Planted response per SD of exposure (noise SD)',ha='center')
    legend(fig,.052,['Reference · tumour sign test','v3 · shrinkage and scaled sign flips'],[gray,teal],['s','o'])
    save(fig,'CCC_v3_Fig1_sensitivity')

def specificity():
    fig,(ax,bx)=plt.subplots(1,2,figsize=(7.15,5.35))
    fig.subplots_adjust(left=.285,right=.978,top=.90,bottom=.14,wspace=.18)
    names={'noise':'Noise only','count':'Sender count','mass':'Weighted count','depth':'Receiver depth',
           'regional':'Regional variation','fine':'Local variation','gradient':'Smooth gradient',
           'rival':'Other sender types','alternative':'Alternative sender gene','own_ligand':'Receiver ligand',
           'spill':'Spillover proxy','single_marker':'Single marker','nonlinear_mix':'Spillover × density',
           'outer':'Distant ligand','offset_ring':'Shifted distal range','distal_curve':'Nonlinear distal dose',
           'receptor':'Observed receptor','hidden_receptor':'Hidden receptor','count_by_R':'Count × receptor',
           'spill_by_R':'Spillover × receptor','distal_by_R':'Distal dose × receptor',
           'ligand_0.10':'Ligand only, 0.10 SD','ligand_0.25':'Ligand only, 0.25 SD','ligand_0.50':'Ligand only, 0.50 SD'}
    for j,(a,endpoint) in enumerate([(ax,'ligand'),(bx,'interaction')]):
        dat=b[(b.endpoint==endpoint)&~b.signal].set_index('scenario')
        a.set_xlim(-.12,7.45)
        a.set_ylim(-.65,len(names)-.4)
        a.set_xticks([0,1,2,3,4,5,6,7])
        a.grid(axis='x',color='#E1E9EC',lw=.6)
        a.axvline(5,color=rust,ls='--',lw=.85)
        a.set_yticks(np.arange(len(names))[::-1],list(names.values()))
        if j: a.tick_params(labelleft=False)
        title(a,'AB'[j],['Ligand association','Receptor interaction'][j])
        for i,k in enumerate(names):
            y=len(names)-1-i
            if i%2==0: a.axhspan(y-.49,y+.49,color='#F4F7F8',zorder=-2)
            if k in dat.index:
                row=dat.loc[k]
                link(a,y,row.reference*100,row.v3*100)
            else: a.text(3.5,y,'—',ha='center',va='center',color=gray)
        a.set_xlabel('False positives (%)')
    legend(fig,.034,['Reference','v3'],[gray,teal],['s','o'])
    save(fig,'CCC_v3_Fig2_false_positives')

def tissue():
    fig,axs=plt.subplots(1,3,figsize=(7.15,3.85))
    fig.subplots_adjust(left=.081,right=.976,top=.80,bottom=.205,wspace=.46)
    labels=['CAF to macrophage','T cell to macrophage','CAF to T cell']
    pathways=['CXCL12 / CXCR4    ·    C1Q','IFNG / IFNGR1+2  ·  CXCL9/10','CXCL12 / CXCR4    ·    Cytotoxicity']
    for i,name in enumerate([axis,'T_IFNG_mac_IFN','CAF_CXCL12_T_cytotoxic']):
        a=axs[i]
        d=obs[obs.axis==name]
        gs=sorted(d.group.unique())
        y=np.arange(len(gs))[::-1]
        title(a,'ABC'[i],labels[i])
        a.text(.0,1.18,pathways[i],transform=a.transAxes,color=gray,fontsize=7)
        a.set_ylim(-.65,len(gs)-.35)
        a.set_yticks(y,gs)
        a.axvline(0,color=navy,ls=':',lw=.8)
        a.set_xlim(-.214,.214)
        a.set_xticks([-.18,0,.18],['−0.18','0','0.18'])
        a.grid(axis='y',color='#E3EBEF',lw=.6)
        for key,col,dy,marker in [('EB',blue,.125,'s'),('EB_interaction',rust,-.125,'o')]:
            q=d[d.method==key].set_index('group').loc[gs]
            a.scatter(q.score,y+dy,s=18,facecolors=[col if ok else 'white' for ok in q.coverage],
                      edgecolors=col,linewidth=.9,marker=marker,zorder=5)
        a.text(.5,-.158,f'{len(gs)} tumours',transform=a.transAxes,ha='center',color=gray,fontsize=7)
    axs[0].set_ylabel('Tumour ID')
    legend(fig,.065,['Ligand score','Receptor interaction score'],[blue,rust],['s','o'])
    fig.text(.53,.013,'Open markers indicate limited probe coverage.',ha='center',fontsize=7,color=gray)
    save(fig,'CCC_v3_Fig3_tumours')

def differences():
    fig,(ax,bx)=plt.subplots(1,2,figsize=(7.15,3.66))
    fig.subplots_adjust(left=.247,right=.97,top=.84,bottom=.218,wspace=.2)
    for panel,(a,e,scen) in enumerate([(ax,'ligand','ligand_0.25'),(bx,'interaction','split_gate_0.25')]):
        title(a,'AB'[panel],['Ligand only','Split receptor RNA'][panel])
        a.set_xlim(-15,7)
        a.set_xticks([-15,-10,-5,0,5])
        a.set_ylim(-1.65,8.35)
        a.axvline(0,color=navy,lw=.8,ls='--')
        a.grid(axis='x',lw=.5,color='#DFE8EC')
        a.set_yticks([7,6,5,4,2,1,0,-1],['Model only','Test only','Both changes','Same scaled test','Model only','Test only','Both changes','Same scaled test'])
        if panel: a.tick_params(labelleft=False)
        for idx,axisid in enumerate([axis,'T_IFNG_mac_IFN']):
            a.text(-14.8,7.68-5*idx,['CAF to macrophage','T cell to macrophage'][idx],fontsize=7.2,weight='bold')
            for j,test in enumerate(['sign','test_only','combined','scaled']):
                row=data[(data.axis==axisid)&(data.test==test)&(data.endpoint==e)&(data.scenario==scen)].iloc[0]
                y=7-j-idx*5
                a.hlines(y,100*row.lo,100*row.hi,color=navy,lw=1.25)
                a.scatter(100*row.change,y,s=21,color=teal if j==2 else navy,zorder=3)
    fig.text(.60,.065,'Sensitivity change (percentage points, 95% split bootstrap interval)',ha='center',fontsize=8)
    save(fig,'CCC_v3_Fig4_ablation')

if __name__=='__main__':
    power()
    specificity()
    tissue()
    differences()
