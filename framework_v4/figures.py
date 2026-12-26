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
raw=pd.read_csv(root/'precision/benchmark.csv')
tissue=pd.read_csv(root/'precision/tumours.csv',dtype={'group':str})
b=raw[(raw.test=='historical') & (raw.axis==axis)]
teal='#007268'
gold='#B05311'
def title(ax,tag,label):
    ax.set_title(tag+'   '+label,loc='left',pad=9)
def subset(key):
    return b[b.reference==key].set_index('scenario')
def curves():
    fig,axs=plt.subplots(1,3,figsize=(7.15,3.14))
    fig.subplots_adjust(left=.085,right=.974,top=.84,bottom=.32,wspace=.33)
    for i,(head,kind) in enumerate([('Ligand only','ligand'),('Shared receptor','observed_gate'),('Split receptor','split_gate')]):
        ax=axs[i]
        keys=[kind+'_'+str(k) for k in ['0.10','0.25','0.50']]
        e=subset('v2' if i==0 else 'raw_R').loc[keys]
        f=subset('v3' if i==0 else 'v3_R').loc[keys]
        for q,c,style,m in [(e.base,gray,'--','s'),(f.base,gold,':','^'),(f.v4,teal,'-','o')]:
            ax.plot([.1,.25,.5],100*q,ls=style,color=c,marker=m,markersize=4.5,markeredgecolor='white',markeredgewidth=.4,lw=1.35)
        title(ax,'ABC'[i],head)
        ax.set_xticks([.1,.25,.50],['0.10','0.25','0.50'])
        ax.set_ylim(-3,104);ax.set_xlim(.055,.545)
        ax.set_yticks([0,25,50,75,100])
        if i==0:ax.set_ylabel('Sensitivity (%)')
        else:ax.tick_params(labelleft=False)
        ax.grid(axis='y',color=light,lw=.5)
    fig.text(.52,.185,'Planted effect per SD of driver (noise SD)',ha='center')
    legend(fig,.098,['v2 (A) or raw interaction (B, C)','v3','v4.2'],[gray,gold,teal],['s','^','o'])
    fig.text(.52,.015,'CAF to macrophage   /   CXCL12 and CXCR4   /   13 tumours   /   5,000 paired trials per point',ha='center',fontsize=7,color=gray)
    save(fig,'CCC_v4_Fig1_sensitivity')

def errors():
    names={'noise':'Noise only','count':'Sender count','mass':'Weighted count','depth':'Receiver depth',
       'regional':'Regional variation','fine':'Local variation','gradient':'Smooth gradient',
       'rival':'Other sender types','alternative':'Alternative sender gene','own_ligand':'Receiver ligand',
       'spill':'Spillover proxy','single_marker':'Single marker','nonlinear_mix':'Spillover × density',
       'outer':'Distant ligand','offset_ring':'Shifted distal range','distal_curve':'Nonlinear distal dose',
       'receptor':'Observed receptor','hidden_receptor':'Hidden receptor','count_by_R':'Count × receptor',
       'spill_by_R':'Spillover × receptor','distal_by_R':'Distal dose × receptor','depth_by_R':'Depth × receptor',
       'depth_by_L':'Depth × ligand','ligand_0.10':'Ligand only, 0.10 SD','ligand_0.25':'Ligand only, 0.25 SD','ligand_0.50':'Ligand only, 0.50 SD'}
    fig,axs=plt.subplots(1,2,figsize=(7.15,6.72))
    fig.subplots_adjust(left=.27,right=.978,top=.93,bottom=.125,wspace=.19)
    for i,(ax,keys) in enumerate(zip(axs,[('v2','v3'),('raw_R','v3_R')])):
        a,f=map(subset,keys)
        lim=max(6,np.ceil(100*max(a.loc[~a.signal,'base'].max(),f.loc[~f.signal,['v4','base']].max().max())+.25))
        ax.set_xlim(-.1,lim)
        ax.set_ylim(-.6,len(names)-.4)
        ax.grid(axis='x',color=light,lw=.45)
        ax.axvline(5,ls='--',lw=.8,color='#993047')
        ax.set_yticks(np.arange(len(names))[::-1],list(names.values()))
        if i:ax.tick_params(labelleft=False)
        title(ax,'AB'[i],['Ligand association','Receptor interaction'][i])
        for j,k in enumerate(names):
            y=len(names)-1-j
            if j%2==0:ax.axhspan(y-.49,y+.49,color='#F4F7F8',zorder=-2)
            if k not in f.index or f.loc[k,'signal']:
                ax.text(lim/2,y,'—',ha='center',va='center',color=gray)
                continue
            vals=100*np.array([a.loc[k,'base'],f.loc[k,'base'],f.loc[k,'v4']])
            for c,dy,m,v in zip([gray,gold,teal],[.21,0,-.21],['s','^','o'],vals):
                ax.scatter(v,y+dy,color=c,s=12,marker=m,edgecolors='white',lw=.35,zorder=3)
        ax.set_xlabel('False positives (%)')
    legend(fig,.035,['v2 (A) or raw interaction (B)','v3','v4.2'],[gray,gold,teal],['s','^','o'])
    save(fig,'CCC_v4_Fig2_specificity')

def real():
    fig,axs=plt.subplots(1,3,figsize=(7.15,4.05))
    fig.subplots_adjust(left=.085,right=.973,top=.79,bottom=.237,wspace=.42)
    for i,code in enumerate([axis,'T_IFNG_mac_IFN','CAF_CXCL12_T_cytotoxic']):
        ax=axs[i]
        q=tissue[(tissue.axis==code)&tissue.method.isin(['v4','v4_R'])]
        g=sorted(q.group.unique())
        y=np.arange(len(g))[::-1]
        title(ax,'ABC'[i],['CAF to macrophage','T cell to macrophage','CAF to T cell'][i])
        ax.text(0,1.18,['CXCL12 / CXCR4   ·   C1Q','IFNG / IFNGR1+2   ·   CXCL9/10','CXCL12 / CXCR4   ·   Cytotoxicity'][i],transform=ax.transAxes,color=gray,fontsize=7)
        ax.set_yticks(y,g)
        ax.axvline(0,ls=':',lw=.8,color=gray)
        ax.grid(axis='y',lw=.5,color='#DFE7EA')
        maxval=max(.05,np.ceil(21*q.score.abs().max())*.05)
        ax.set_xlim(-maxval*1.13,maxval*1.13)
        ax.set_xticks([-maxval,0,maxval])
        ax.set_ylim(-.65,len(g)-.35)
        for name,m,col,dy in [('v4','s',blue,.115),('v4_R','o',rust,-.115)]:
            p=q[q.method==name].set_index('group').loc[g]
            ax.scatter(p.score,y+dy,edgecolors=col,s=16,facecolors=[col if v else 'white' for v in p.coverage],marker=m,lw=.9,zorder=4)
        ax.set_xlabel(f'Score ({len(g)} tumours)')
    axs[0].set_ylabel('Tumour ID')
    legend(fig,.078,['Ligand association','Receptor interaction'],[blue,rust],['s','o'])
    fig.text(.53,.018,'Open markers indicate limited probe coverage. Horizontal scales vary by panel.',ha='center',fontsize=7,color=gray)
    save(fig,'CCC_v4_Fig3_observed')
def contrasts():
    fig,axs=plt.subplots(2,2,figsize=(7.15,4.8),sharex=True)
    fig.subplots_adjust(left=.245,right=.965,top=.90,bottom=.15,hspace=.5,wspace=.15)
    tables=[pd.read_csv(root/f/'summary.csv') for f in ['results','revision']]
    for i,code in enumerate([axis,'T_IFNG_mac_IFN']):
        for j,endpoint in enumerate(['ligand','interaction']):
            ax=axs[i,j]
            title(ax,'ABCD'[i*2+j],['CAF ligand','CAF × receptor','T-cell ligand','T-cell × receptor'][i*2+j])
            ax.axvline(0,ls='--',lw=.8,color=gray)
            ax.grid(axis='x',color=light,lw=.55)
            ax.set_yticks([5,4,3,1,0,-1],['v4 vs reference','v4 vs v3','v4 vs independent','v4.1 vs reference','v4.1 vs v3','v4.1 vs independent'])
            if j: ax.tick_params(labelleft=False)
            ax.set_ylim(-1.6,5.65)
            for k,tab in enumerate(tables):
                compare=tab[(tab.axis==code)&(tab.endpoint==endpoint)&(tab.test=='historical')]
                refs=['v2','v3','independent'] if j==0 else ['raw_R','v3_R','independent_R']
                for h,row in enumerate(compare.set_index('reference').loc[refs].itertuples()):
                    col=[gray,teal][k]
                    y=5-h-k*4
                    ax.hlines(y,100*row.lo,100*row.hi,color=col,lw=1.2)
                    ax.scatter(row.delta*100,y,marker=['s','o'][k],s=18,c=col,zorder=4)
            ax.margins(x=.09)
    fig.text(.605,.058,'Change in sensitivity (percentage points, 95% split bootstrap interval)',ha='center')
    save(fig,'CCC_v4_Fig4_comparisons')
def weighting():
    table=pd.read_csv(root/'precision/benchmark.csv')
    table=table[(table.test=='precision_ablation') & (table.axis==axis)]
    fig,axs=plt.subplots(1,2,figsize=(7.15,3.90))
    fig.subplots_adjust(left=.21,right=.968,top=.845,bottom=.215,wspace=.91)
    axs[0].set_yticks([10,9,8,6,5,4,2,1,0],
                       ['Ligand, 0.10','Ligand, 0.25','Ligand, 0.50','Shared R, 0.10','Shared R, 0.25','Shared R, 0.50',
                        'Split R, 0.10','Split R, 0.25','Split R, 0.50'])
    for j,ax in enumerate(axs):
        title(ax,'AB'[j],['Sensitivity','False positives'][j])
        ax.axvline(0,ls='--',color=navy,lw=.8)
        ax.grid(axis='x',color=light,lw=.6)
        if j==0:
            dat=table[table.signal].sort_values('scenario')
            y=[10,9,8,6,5,4,2,1,0]
        else:
            dat=table[~table.signal].sort_values('delta',ascending=False).groupby('endpoint').head(4).sort_values(['endpoint','delta'],ascending=[False,False])
            y=[9,8,7,6,3,2,1,0]
            labels={'own_ligand':'Receiver ligand','distal_curve':'Distal curve','depth_by_R':'Depth × R','hidden_receptor':'Hidden R','fine':'Local variation','distal_by_R':'Distal dose × R','outer':'Distant ligand'}
            ax.set_yticks(y,[labels.get(n,n) for n in dat.scenario])
            ax.text(-.02,.932,'Ligand',transform=ax.transAxes,weight='bold',fontsize=7)
            ax.text(-.02,.415,'Interaction',transform=ax.transAxes,weight='bold',fontsize=7)
        for p,row in zip(y,dat.itertuples()):
            ax.hlines(p,row.lo*100,row.hi*100,lw=1.1,color=navy)
            ax.scatter(row.delta*100,p,c=teal if row.endpoint=='ligand' else rust,s=20,zorder=3)
        ax.set_ylim(-.8,10.85)
        ax.margins(x=.1)
    fig.text(.57,.104,'Weighted minus unweighted (percentage points, 95% split bootstrap interval)',ha='center',fontsize=7.6)
    fig.text(.57,.034,'Panel B ranks the four largest increases per endpoint. R denotes receptor RNA.',ha='center',fontsize=7,color=gray)
    save(fig,'CCC_v4_Fig5_weighting')


def paired():
    tab=pd.read_csv(root/'precision/summary.csv')
    fig,axs=plt.subplots(1,2,figsize=(7.15,3.4))
    fig.subplots_adjust(left=.23,right=.968,top=.83,bottom=.245,wspace=.24)
    for j,e in enumerate(['ligand','interaction']):
        ax=axs[j]
        title(ax,'AB'[j],['Ligand association','Split receptor interaction'][j])
        sub=tab[(tab.axis==axis)&(tab.endpoint==e)]
        for h,(key,ref) in enumerate([('historical','v2' if j==0 else 'raw_R'),('scaled','v2' if j==0 else 'raw_R'),('historical','v3' if j==0 else 'v3_R'),('precision_ablation','v4.1'),('historical','independent' if j==0 else 'independent_R')]):
            row=sub[(sub.test==key)&(sub.reference==ref)].iloc[0]
            ax.hlines(4-h,row.lo*100,row.hi*100,color=navy,lw=1.3)
            ax.scatter(100*row.delta,4-h,c=teal if j==0 else rust,s=22,zorder=4)
        ax.axvline(0,color=gray,ls='--',lw=.9)
        ax.grid(axis='x',color=light,lw=.55)
        ax.set_xlim(-6.5,6.5);ax.set_xticks([-6,-3,0,3,6])
        ax.set_yticks([4,3,2,1,0],['Original reference','Scaled reference','v3','v4.1','Independent prior'])
        if j:ax.tick_params(labelleft=False)
        ax.set_ylim(-.5,4.5)
    fig.text(.58,.117,'v4.2 sensitivity gain (percentage points, 95% split bootstrap interval)',ha='center')
    fig.text(.53,.035,'Reference = v2 in A and raw interaction in B. All contrasts use the same 0.25 SD simulations.',ha='center',fontsize=7,color=gray)
    save(fig,'CCC_v4_Fig6_paired')
if __name__=='__main__':
    curves()
    errors()
    real()
    contrasts()
    weighting()
    paired()
