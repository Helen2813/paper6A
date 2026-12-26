from pathlib import Path
import numpy as np,pandas as pd
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
P=Path(__file__).resolve().parents[1]
src=P/'source'
data=P/'results'
fig=P/'figures'
S=pd.read_csv(src/'a82/results/all.csv')
x=pd.read_csv(data/'Rotterdam_IPCW95_posthoc.csv')
x=x.sort_values(by=['day','contrast'],key=lambda v:v if v.name=='day' else v.map({'P-D':0,'R-D':1,'R-P':2})).reset_index(drop=True)
rows=[]
for clock in ('conservative','end'):
 for r in x.itertuples():
  y=S.query("cohort=='rotterdam' and day==@r.day and pair==@r.contrast and clock==@clock")
  assert len(y)==6 and min(y.IPCW)>0
  z={'day':r.day,'contrast':r.contrast,'clock':clock,'withdrawals':y.m.iloc[0]}
  for margin,s in [(0,'0'),(.01,'01'),(.02,'02')]:
   for task,mark in [('lose_lead','loss'),('reverse','rev')]:
    a=y[(y.task==task)&(y.margin==margin)]
    assert len(a)==1 and a.kind.iloc[0] in ('finite','impossible')
    assert np.isinf(a.K.iloc[0])==(a.kind.iloc[0]=='impossible')
    z[mark+'_'+s]=a.K.iloc[0];z[mark+'_src_row_'+s]=int(a.index[0])+2
    if task=='lose_lead':
     z['lead_gt_'+s]=int(np.isinf(a.K.iloc[0]))
   assert z['loss_'+s]<=z['rev_'+s]
  rows.append(z)
a=pd.DataFrame(rows)
a.to_csv(data/'Rotterdam_margins.csv',index=False,float_format='%.0f')
f=a[a.clock=='conservative']
names=['lead_gt_'+i for i in ['0','01','02']]
print(a.groupby('clock')[names].sum())
assert (f.lead_gt_0.values==(x.joint_lo>0)).all()
navy='#102D46';blue='#3A597E';teal='#00766B';orange='#AD451C';lgray='#EBF2F6';grid='#D3DEE4'
mpl.rcParams.update({'font.size':8.3,'font.family':'DejaVu Sans','text.color':navy,'xtick.color':blue,'ytick.color':navy,'axes.labelcolor':navy,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.spines.bottom':False,'xtick.major.size':0,'ytick.major.size':0,'pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'none','svg.hashsalt':'A87paper6'})
def save(f,n):
 f.savefig(fig/(n+'.pdf'),metadata={'CreationDate':None})
 f.savefig(fig/(n+'.png'),dpi=220)
 f.savefig(fig/(n+'.svg'),metadata={'Date':None})
 plt.close(f)
F,(a1,a2)=plt.subplots(1,2,figsize=(7.03,4.47),gridspec_kw={'width_ratios':[1.12,1]})
F.subplots_adjust(left=.168,right=.979,top=.83,bottom=.133,wspace=.14)
for k,ax in enumerate((a1,a2)):
 ax.set_ylim(-.55,11.55);ax.set_yticks([])
 ax.set_xlim(*[(-.25,.33),(-.07,.27)][k])
 ax.set_xticks([[-.2,-.1,0,.1,.2,.3],[-.05,0,.05,.1,.15,.2,.25]][k])
 ax.xaxis.set_major_formatter(FuncFormatter(lambda v,_:'0' if abs(v)<1e-8 else f'{v:.2f}'.replace('-','−')))
 for j in [0,2]:ax.axhspan(8.5-3*j,11.52-3*j,color=lgray,linewidth=0)
 for v in ax.get_xticks():ax.axvline(v,lw=0.54 if v else .92,color=grid if v else navy,ls='-' if v else (0,(2,2)),zorder=1)
 ax.set_title(['A   Completion bounds','B   Sampling uncertainty'][k],loc='left',fontweight='bold',fontsize=9.6,pad=29)
 ax.set_xlabel('Difference in concordance',labelpad=5)
def line(ax,l,h,y,col,ls='-',w=1.5,sz=3.9):
 ax.plot([l,h],[y,y],ls=ls,lw=w,c=col,marker='|',markersize=sz,mew=1.1,zorder=3)
for i,r in enumerate(x.itertuples()):
 y=11-i
 if i%3==1:a1.text(-.363,y-0.01,str(r.day//365)+' y',ha='left',va='center',fontweight='bold',transform=a1.get_yaxis_transform())
 a1.text(-.032,y,r.contrast.replace('-',' − '),ha='right',va='center',transform=a1.get_yaxis_transform())
 line(a1,r.sep_lo,r.sep_hi,y+.165,blue,(0,(3,1.6)),1.05)
 line(a1,r.joint_lo,r.joint_hi,y-.165,teal,w=1.95)
 line(a2,r.lower95,r.upper95,y,orange,w=1.37,sz=5)
 a2.scatter(r.ipcw,y,s=13,color=orange,zorder=5)
for x0,c,pattern,label in [(0,blue,(0,(3,1.6)),'Separate FAST'),(.58,teal,'-','Joint FAST')]:
 a1.plot([x0,x0+.09],[1.058]*2,transform=a1.transAxes,ls=pattern,color=c,lw=1.6,clip_on=False)
 a1.text(x0+.11,1.058,label,transform=a1.transAxes,ha='left',va='center',fontsize=7.7,color=c)
a2.text(0,1.058,'IPCW estimate and 95% paired bootstrap CI',transform=a2.transAxes,va='center',fontsize=7.75,color=orange)
save(F,'Rotterdam_A87_IPCW95')
F,ax=plt.subplots(figsize=(6.87,3.8));ax.axis('off');ax.set_xlim(0,1);ax.set_ylim(-1.8,13.8);F.subplots_adjust(left=.025,right=.975,bottom=.02,top=.96)
X=[.018,.176,.30,.445,.556,.676,.842,.946]
for start,end,title in [(0,.365,'Test comparison'),(.368,.745,'Strict lead for every calendar'),(.75,1,'Thresholds at 0')]:
 ax.add_patch(plt.Rectangle((start,12.48),end-start,1.16,color=navy,lw=0))
 ax.text((start+end)/2,13.05,title,ha='center',color='white',fontsize=8.6,weight='bold',va='center')
for j,v in enumerate(['Day','Pair','Exits','> 0','> 0.01','> 0.02','Loss','Flip']):
 ax.text(X[j],11.99,v,ha='center' if j else 'left',va='center',weight='bold')
for i,r in enumerate(f.itertuples()):
 y=11-i
 if i//3 in [0,2]:ax.axhspan(y-.5,y+.5,color=lgray,lw=0)
 for j,v in enumerate([r.day,r.contrast.replace('-',' − '),r.withdrawals,r.lead_gt_0,r.lead_gt_01,r.lead_gt_02,r.loss_0,r.rev_0]):
  st=str(v);col=navy;weight='normal'
  if 3<=j<=5:
   st='Yes' if v else 'No';col=teal if v else blue;weight='bold' if v else 'normal'
  if j>=6:st='∞' if np.isinf(v) else str(int(v))
  ax.text(X[j],y,st,ha='center' if j else 'left',va='center',color=col,weight=weight)
ax.axhline(-.5,lw=.8,c=navy);ax.text(.017,-1.12,'Certified comparisons',va='center',weight='bold')
for xj,u in zip(X[3:6],f[names].sum()):
 ax.text(xj,-1.12,f'{u}/12',ha='center',va='center',color=teal,weight='bold')
save(F,'Rotterdam_A87_margins')
