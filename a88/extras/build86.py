from pathlib import Path
import numpy as np,pandas as pd,matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from fractions import Fraction
P=Path(__file__).resolve().parents[1]
def read(key):return pd.read_csv(P/'rebuild/data'/f'{key}.csv')
ink='#142e46';teal='#00766e';red='#af4520';gray='#586c82';pale='#eef3f6'
mpl.rcParams.update({'font.size':8.5,'font.family':'DejaVu Sans','text.color':ink,'axes.labelcolor':ink,'xtick.color':ink,'ytick.color':ink,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.left':False,'axes.spines.right':False,'axes.edgecolor':gray,'axes.axisbelow':True,'xtick.major.size':2,'ytick.major.size':0})
def save(f,name):
 f.savefig(P/'figures'/f'{name}.pdf',metadata={'CreationDate':None});plt.close(f)
def grid(a):
 a.grid(axis='x',color='#dbe3ea',lw=.6)
def label(a,x,y,s,**kw):a.text(x,y,s,transform=a.transAxes,weight='bold',**kw)
def tab(key,heads,rows,align):
 with open(P/'tables'/f'{key}.tex','w') as o:
  print(r'\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}'+align+r'@{}}\toprule',file=o)
  for i,r in enumerate([heads]+rows):
   assert len(r)==len(align)
   print(' & '.join(map(str,r))+r' \\', file=o)
   if not i:print(r'\midrule',file=o)
  print(r'\bottomrule\end{tabular*}',file=o)
# Strictly after last contact on day 0. Horizon day 2.
def concord(s,t):
 v=[int(s[i]>s[j]) for i in range(3) for j in range(3) if t[i]<t[j] and t[i]<=2]
 return Fraction(sum(v),len(v))
pts=[(concord([2,1,3],[1,2,t]),concord([1,2,3],[1,2,t])) for t in [1,2,3]]
assert min(a-b for a,b in pts)==Fraction(1,3)
assert min(a for a,b in pts)-max(b for a,b in pts)==Fraction(-1,6)
f,(a,b)=plt.subplots(1,2,figsize=(7,2.7),gridspec_kw={'width_ratios':[1,1.12]})
f.subplots_adjust(left=.08,right=.965,bottom=.21,top=.79,wspace=.38)
label(a,-.14,1.21,'A   Shared event times')
label(b,-.13,1.21,'B   Difference in concordance')
a.fill_between([1/3,1],0,.5,color=pale)
a.plot([0,.63],[0,.63],ls='--',color=gray,lw=1)
a.text(.085,.25,'Equality',rotation=36,color=gray,fontsize=8)
for (u,v),s,off in zip(pts,['Day 1','Day 2','After day 2'],[(-29,6),(6,3),(1,18)]):
 a.scatter(float(u),float(v),s=30,color=teal,zorder=3)
 a.annotate(s,(float(u),float(v)),xytext=off,textcoords='offset points',fontsize=8)
a.scatter(1/3,.5,marker='x',color=red,s=40)
a.text(.30,.50,'Infeasible',color=red,va='center',ha='right')
a.set(xlim=(-.03,1.07),ylim=(-.06,.64),xlabel='Concordance of A',ylabel='Concordance of B',xticks=[0,1/3,.5,1],xticklabels=['0','1/3','1/2','1'],yticks=[0,.25,.5])
b.axvline(0,ls='--',color=gray,lw=1)
for y,u,v,s,l,r,c in [(1,-1/6,1,'Separate','−1/6','1',gray),(0,1/3,.5,'Joint','1/3','1/2',teal)]:
 b.plot([u,v],[y,y],color=c,lw=2.2,marker='|',ms=9,mew=1.5)
 b.text((u+v)/2,y+.17,s,ha='center',weight='bold',color=c)
 for x,t in [(u,l),(v,r)]:b.text(x,y-.28,t,ha='center')
b.set(yticks=[],ylim=(-.6,1.58),xlim=(-.26,1.08),xticks=[0,.25,.5,.75,1],xlabel='C(A) − C(B)')
save(f,'example')
t=read('totals');s=read('summary')
assert tuple(t[['rows','truth','joint','separate','cert_error']].sum())==(172800,158400,30811,13135,0)
f,aa=plt.subplots(1,2,figsize=(7,2.7),sharey=True)
f.subplots_adjust(left=.09,right=.98,bottom=.205,top=.76,wspace=.1)
for i,(a,p) in enumerate(zip(aa,[20,60])):
 label(a,0,1.20,'AB'[i]+f'   Masking parameter {p}%')
 a.grid(axis='y',lw=.6,color='#dbe3ea');a.set(ylim=(0,66),xticks=[1,2,3,5],xlabel='Horizon (years)')
 for c,k,m in [(teal,'joint','o'),(gray,'separate','s')]:
  r=s[s.p==p].groupby('q')[['truth',k]].sum()
  a.plot(r.index/365,r[k]/r.truth*100,marker=m,lw=1.6,ms=5,label=k.capitalize()+' FAST',color=c,ls='-' if k=='joint' else '--')
 a.spines['left'].set_visible(True)
aa[0].set_ylabel('Certified strict orders (%)')
aa[1].legend(frameon=False,loc='upper left')
save(f,'masking')
t=t.sort_values(['p','mechanism'])
tab('mask',['Design','$p$','Sep.','Joint','Gain'],[[r.mechanism.capitalize(),str(r.p)+r'\%',f'{r.separate:,}',f'{r.joint:,}',f'{r.additional:,}'] for r in t.itertuples()],'lrrrr')
r=read('pairs').query("clock=='same'").sort_values(['q','contrast'])
e=read('extra').query("clock=='same'")
assert len(r)==12 and e.fast_joint.sum()==9 and e.fast_sep.sum()==2 and (e.fast_joint*e.even_sharp_separate_cannot_sign).sum()==6
f,aa=plt.subplots(1,3,figsize=(7,3),sharey=True)
f.subplots_adjust(left=.095,right=.98,bottom=.23,top=.755,wspace=.12)
for i,(a,pair) in enumerate(zip(aa,['P-D','R-D','R-P'])):
 label(a,0,1.08,'ABC'[i]+'   '+pair.replace('-',' − '))
 a.axvline(0,color=ink,lw=.9,ls=':')
 for j,x in enumerate(r[r.contrast==pair].itertuples()):
  y=3-j
  if j%2==0:a.axhspan(y-.46,y+.46,color=pale,zorder=-1)
  for k,c,o in [('sep',gray,.11),('joint',teal,-.11)]:
   a.plot([getattr(x,k+'_lo'),getattr(x,k+'_hi')],[y+o]*2,color=c,marker='|',ms=5,lw=1.65,ls='--' if k=='sep' else '-')
  a.scatter(x.ipcw,y,s=19,c=red,marker='D',zorder=5)
 a.set(xlim=(-.235,.32),ylim=(-.52,3.52),xticks=[-.2,0,.2],yticks=[3,2,1,0],yticklabels=['1 y','2 y','3 y','5 y'])
aa[1].set_xlabel('Difference in concordance')
f.legend([Line2D([],[],color=gray,ls='--'),Line2D([],[],color=teal),Line2D([],[],color=red,marker='D',ls='')],['Separate FAST','Joint FAST','IPCW estimate'],frameon=False,ncol=3,loc='upper center')
save(f,'rotterdam')
km=read('km84').query("denominator=='left'")
tab('rot',['Year','Deaths','$m$','KM exp.','Sep.','Joint'],[[int(x.day/365),x.observed_deaths,x.censored,f'{x.expected_hidden:.2f}',int(e[e.q==x.day].fast_sep.sum()),int(e[e.q==x.day].fast_joint.sum())] for x in km.itertuples()],'lrrrrr')
h=read('by_day').query("clock=='conservative'")
assert tuple(h[['N','winners','both','tie','still_open']].sum())==(136,10,99,4,23)
tab('tcga',['Year','Valid','Sep.','Joint','Both','Tie','Open','IPCW eligible','Nominal','Same sign'],[[int(x.day/365),f'{x.N}/36',x.separate_wins,x.winners,x.both,x.tie,x.still_open,x.eligible_ipcw,x.nominal,f'{x.same}/{x.nominal}'] for x in h.itertuples()],'lrrrrrrrrr')
z=read('ten').merge(read('nominal').query('day==1825'),left_on=['cohort','pair'],right_on=['type','pair'],validate='one_to_one')
assert len(z)==10 and np.allclose(z.uno,z.IPCW) and (z.m==z.early).all()
z['pct']=100*z.rev0/z.m
assert np.isclose(z.pct.median(),(100*9/105+100*10/105)/2)
f,(a,b)=plt.subplots(1,2,figsize=(7,3.15),sharey=True)
f.subplots_adjust(left=.275,right=.955,bottom=.15,top=.85,wspace=.23)
label(a,0,1.08,'A   IPCW and nominal 95% interval')
label(b,0,1.08,'B   Strict reversal budget')
a.axvline(0,color=gray,ls='--',lw=1)
labs=[]
for j,x in enumerate(z.itertuples()):
 y=9-j
 if x.cohort in ['blca','lihc']:
  for ax in (a,b):ax.axhspan(y-.5,y+.5,color=pale,zorder=-2)
 a.plot([x.uno_l,x.uno_u],[y,y],lw=1.45,color=ink,marker='|',ms=5)
 a.scatter(x.uno,y,c=ink,s=20)
 b.plot([0,x.pct],[y,y],lw=1.4,color=teal)
 b.scatter(x.pct,y,color=teal,s=22)
 b.text(x.pct+.95,y,f'{x.rev0}/{x.m}',va='center',fontsize=8)
 labs.append(x.cohort.upper()+'    '+dict(add_RNA='J − C',add_stage_grade='C − D',clin_vs_RNA='C − G')[x.pair])
a.set(yticks=range(9,-1,-1),yticklabels=labs,ylim=(-.5,9.5),xlim=(-.29,.41),xticks=[-.2,0,.2,.4],xlabel='Difference in concordance')
b.set(xlim=(0,32),xticks=[0,5,10,15,20,25],xlabel='Eligible withdrawals (%)')
save(f,'threshold')
q=read('all').query('panel=="TCGA" and clock=="conservative" and task=="reverse" and margin==0')
out=[]
for r in h.itertuples():
 g=q[q.day==r.day];n=(g.kind=='finite').sum();im=(g.kind=='impossible').sum()
 assert n==r.both+r.still_open and im==r.winners and len(g)==r.N-r.tie
 out.append([int(r.day/365),f'{r.N}/36',r.separate_wins,r.winners,r.both,r.still_open,n,r.tie,r.eligible_ipcw,r.nominal,f'{r.same}/{r.nominal}'])
tab('tcga',['Year','Valid','Sep.','Joint','Both (first)','Open','Both (final)','Tie','Eligible','Nominal','Same'],out,'lrrrrrrrrrr')
tab('budget',['Margin','Loss','Reversal','Range of reversal'],[[f'{m:.2f}',f'{np.median(100*z[l]/z.m):.2f}\\%',f'{np.median(100*z[v]/z.m):.2f}\\%',f'{min(100*z[v]/z.m):.2f}--{max(100*z[v]/z.m):.2f}\\%'] for m,l,v in [(0,'loss0','rev0'),(.01,'loss01','rev01'),(.02,'loss02','rev02')]],'lrrr')
cmp=read('comparisons').query('clock=="conservative" and control==0').rename(columns={'type':'cohort'})
j=q.merge(cmp,on=['cohort','day','pair'],validate='one_to_one')
assert len(j)==len(q)==132 and (j.K==0).sum()==9
assert (j.kind.eq('finite')==j.cert.isin(['open','both'])).all()
win=np.where(j.IPCW>0,j.achieved_hi>0,j.achieved_lo<0)
assert win[j.kind.eq('finite')].all() and (j.witness_adverse[j.kind.eq('finite')]>0).all()
ties=cmp[cmp.cert=='tie']
assert len(ties)==4 and (ties.A70_lo==0).all() and (ties.A70_hi==0).all()
assert (z.rev0>0).all() and (z.loss0>0).all()
assert [int((10*z[k]<=z.m).sum()) for k in ['loss02','rev0','rev02']]==[8,6,4]
print('Verified 132 directional comparisons and 4 ties. Rebuilt 4 figures and 4 tables.')
