"""Run after the primary and without_rings analyses, using matplotlib."""
from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter

root=Path(__file__).resolve().parent
def read(folder,file):
    frame=pd.read_csv(root/folder/(file+'.csv'))
    return frame[frame.axis=='CAF_CXCL12_mac_C1Q']
def rates(folder,method):
    data=read(folder,'calibration')
    return data[(data.test=='sign')&(data.method==method)].set_index('scenario').rate
before=rates('without_rings','local_adjusted')
full=rates('results','local_adjusted')
half=rates('results','local_half')
obs=read('results','tumours').query("setting=='primary'").sort_values('partial_r')
navy='#152F46'
teal='#00776F'
orange='#BB522A'
grey='#8293A3'
plt.rcParams.update({'font.size':10,'text.color':navy,'axes.labelcolor':navy,'xtick.color':navy,
 'ytick.color':navy,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,
 'axes.spines.bottom':False,'axes.titleweight':'bold','axes.titlecolor':navy,'axes.titlesize':12})
fig,(a,b,c)=plt.subplots(1,3,figsize=(14,5.9))
fig.subplots_adjust(left=.105,right=.975,bottom=.24,top=.73,wspace=.48)
fig.text(.035,.92,'How much of the local CXCL12 signal survives adjustment?',weight='bold',fontsize=19)
fig.text(.035,.854,'PDAC CosMx    /    CAF to macrophage    /    C1Q program    /    22,864 matched cells across 13 tumours',fontsize=12)
a.set_title('A    Distant-only simulations',loc='left',pad=20)
sc=['outer','offset_ring','distal_curve']
for j,(r,col,label) in enumerate([(before,grey,'Without rings'),(full,teal,'With rings')]):
    yy=np.arange(3)[::-1]+.15-.30*j
    x=r[sc].values
    a.barh(yy,x,height=.23,color=col,label=label)
    for p,q in zip(yy,x): a.text(q+.014,p,f'{q:.1%}',va='center',fontsize=9)
a.set_yticks([2,1,0],['40–80 µm','48–96 µm','Nonlinear\n40–80 µm'])
a.set_xlim(0,.77)
a.xaxis.set_major_formatter(PercentFormatter(1))
a.set_xlabel('False local calls')
a.legend(frameon=False,loc='lower center',ncol=2,bbox_to_anchor=(.45,-.36),fontsize=9)
b.set_title('B    Planted local response',loc='left',pad=20)
eff=[.05,.15,.25,.35,.5,.75,1.]
for r,pre,col,label in [(full,'ligand_',teal,'Full exposure'),(half,'other_half_',orange,'Opposite halves')]:
    b.plot(eff,[r[pre+str(e)] for e in eff],'-o',color=col,label=label,lw=2,ms=5)
b.axhline(.8,ls=':',color=grey)
b.set_ylim(0,1.05)
b.set_xticks([.05,.25,.5,.75,1.])
b.yaxis.set_major_formatter(PercentFormatter(1))
b.set_xlabel('Planted effect (SD per exposure SD)')
b.legend(frameon=False,loc='lower center',ncol=2,bbox_to_anchor=(.5,-.36),fontsize=9)
c.set_title('C    Observed tissue',loc='left',pad=20)
y=np.arange(len(obs))
c.axvline(0,color='#A9BBC9',ls='--')
c.hlines(y,obs.naive_r,obs.partial_r,color='#C2CBD0')
c.scatter(obs.naive_r,y,c=grey,s=23,label='Unadjusted')
c.scatter(obs.partial_r,y,c=teal,s=28,label='Adjusted')
c.set_yticks(y,obs.group)
c.set_xlabel('Correlation by tumour')
c.legend(frameon=False,loc='lower center',ncol=2,bbox_to_anchor=(.48,-.36),fontsize=9)
for ax in [a,b,c]:
    ax.tick_params(length=0,pad=6,labelsize=9)
    ax.set_axisbelow(True)
    ax.grid(axis='y' if ax==b else 'x',color='#E3EAF0',lw=.75)
fig.text(.035,.036,'A–B   1,000 simulated trials per setting, nominal two-sided tumour sign test.     C   Median adjusted r = 0.012. Holm-adjusted P = 0.801. Evidence remains inconclusive.',fontsize=10)
for ext in ['png','pdf']: fig.savefig(root/('CXCL12.'+ext),dpi=165)

