import sys
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np,pandas as pd
from matplotlib.ticker import PercentFormatter
root=Path(__file__).resolve().parents[1]
t=pd.read_csv(root/'results/ten.csv')
D='#152f46';T='#007c77';O='#b44918';s='#506577';blue='#24659b';pale='#f0f5f7'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'text.color':D,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.edgecolor':'#b2bfca','xtick.color':s,'ytick.color':D,'pdf.fonttype':42})
fig=plt.figure(figsize=(12.4,7.7))
def txt(x,y,label,size=10,col=D,weight='normal',align='left'):
 fig.text(x,y,label,ha=align,va='center',fontsize=size,color=col,weight=weight)
txt(.035,.947,'How many unobserved deaths could change the comparison?',18,D,'bold')
txt(.036,.895,'Five-year concordance  /  Ten TCGA comparisons whose nominal paired IPCW intervals excluded zero  /  Common event dates',10.3,s)
ax=fig.add_axes([.383,.277,.411,.499]);ax.set_ylim(-.59,9.59);ax.set_xlim(0,30)
ax.xaxis.set_major_formatter(PercentFormatter(100,0));ax.set_xticks(range(0,31,5))
ax.tick_params(axis='both',length=0,pad=6);ax.set_yticks([])
ax.grid(axis='x',lw=.6,color='#d6e1e7')
ax.axvline(10,color=s,ls='--',lw=1,alpha=.85)
def rowtxt(x,y,label,b=False,col=D,ha='left'):
 ax.text(x,y,label,ha=ha,va='center',fontsize=9.7,color=col,weight='bold' if b else 'normal',transform=ax.get_yaxis_transform(),clip_on=False)
for x,label in [(-.84,'Cancer'),(-.662,'IPCW leader  →  rival'),(-.16,'Early exits'),(1.07,'Loss'),(1.226,'Flip'),(1.38,'Reverse')]:
 rowtxt(x,10.05,label,True,s,'center' if x>=-.17 else 'left')
lookup={'add_RNA':('Combined','Clinical'),'add_stage_grade':('Clinical','Age + sex'),'clin_vs_RNA':('Clinical','RNA')}
styles=[('loss02','s',blue,-.12),('rev0','o',T,0),('rev02','D',O,.12)]
for y,r in zip(range(9,-1,-1),t.itertuples()):
 if y in (6,5,2):ax.axhline(y+.5,c='#b2bfca',lw=.7,xmin=0,xmax=1)
 names=lookup[r.pair]
 if r.IPCW<0:names=names[::-1]
 rowtxt(-.84,y,r.cohort.upper(),True)
 rowtxt(-.662,y,' → '.join(names));rowtxt(-.16,y,str(r.m),False,s,'center')
 points=[]
 for idx,(label,mark,col,off) in enumerate(styles):
  n=getattr(r,label);x=n*100/r.m
  points.append((x,y+off))
  rowtxt([1.07,1.226,1.38][idx],y,str(n),True,col,'center')
 ax.plot(*np.asarray(points).T,c='#a8bbc8',lw=1.4)
 for (x,yy),(label,mark,col,off) in zip(points,styles):
  ax.scatter(x,yy,s=45,c=col,marker=mark,edgecolor='white',lw=.57,zorder=4)
ax.set_xlabel('Minimum share of early exits',color=s,labelpad=6)
fig.legend(handles=[Line2D([],[],lw=0,marker=b,color=c,markersize=7,label=l) for (_,b,c,_),l in zip(styles,['Lead falls to 0.02 C or less','Rival wins by any amount','Rival wins by more than 0.02 C'])],loc='center',bbox_to_anchor=(.491,.848),frameon=False,ncol=3,columnspacing=2.5,fontsize=10.5)
fig.add_artist(Line2D([.036,.96],[.181,.181],color='#c4d2dc',lw=.85))
txt(.036,.141,'At most 10% of early exits have a hidden death by year 5',12,D,'bold')
for x,label,c in [(.036,'8/10 can lose the 0.02 lead',blue),(.351,'6/10 can reverse sign',T),(.635,'4/10 can reverse by more than 0.02',O)]:
 txt(x,.095,label,11,c,'bold')
txt(.036,.045,'Counts on the right are exact minima for these test sets. Scenarios need not coincide across thresholds. The 0.02 margin is illustrative.',9.3,s)
fig.savefig(sys.argv[1],dpi=200,facecolor='white')
