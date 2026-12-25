"""Recreate the report figure from aggregate tables only."""
from pathlib import Path
import numpy as np,pandas as pd,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import PercentFormatter
import sys
root=Path(__file__).resolve().parents[1]
blue='#105981';cyan='#047F76';ink='#14293D';slate='#627584';gray='#A4B2BE';rust='#B85128';pale='#EFF5F7'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'text.color':ink,'axes.labelcolor':ink,'xtick.color':slate,'ytick.color':ink,'axes.edgecolor':gray,'axes.spines.top':False,'axes.spines.left':False,'axes.spines.right':False,'pdf.fonttype':42})
fig=plt.figure(figsize=(13.1,8.6),facecolor='white')
def txt(x,y,s,z=10,c=ink,b=False,**kw):
 fig.text(x,y,s,fontsize=z,color=c,fontweight='bold' if b else 'normal',ha='left',va='center',**kw)
txt(.035,.949,'When can censoring change the ranking of survival models?',20,ink,True)
txt(.036,.904,'Fixed test patients  /  Integer days  /  Death on the last contact day allowed  /  Bounds describe possible event dates, not sampling variation.',10.4,slate)
fig.add_artist(Line2D([.036,.97],[.871,.871],color=gray,lw=.7))
txt(.036,.829,'A    Rotterdam  ·  723 held-out patients',13,ink,True)
txt(.036,.788,'Strict winner in 9 of 12 paired comparisons vs 2 of 12 using separate FAST bounds.',10)
dat=pd.read_csv(root/'a81/results/pairs.csv').merge(pd.read_csv(root/'a81/results/extra.csv'),on=['q','clock','contrast'])
dat=dat[dat.clock=='same'].sort_values('q',kind='stable')
ax=fig.add_axes([.154,.230,.342,.485])
ax.set_xlim(-.23,.33);ax.set_ylim(-.7,11.7)
ax.set_xticks(np.arange(-.2,.301,.1));ax.tick_params(axis='both',length=0,pad=6)
for y in [2.5,8.5]:ax.axhspan(y,y+3,color=pale,lw=0,zorder=-10)
ax.axvline(0,color=ink,lw=.9,ls='--',zorder=-1)
for y,row in zip(range(11,-1,-1),dat.itertuples()):
 b=row.fast_joint!=0
 ax.plot([row.sep_lo,row.sep_hi],[y+.13]*2,color=gray,lw=2.2,solid_capstyle='butt')
 ax.plot([row.joint_lo,row.joint_hi],[y-.13]*2,color=cyan if b else rust,lw=3,solid_capstyle='butt')
 ax.scatter(row.ipcw,y-.13,s=23,color=ink,edgecolor='white',lw=.6,zorder=4)
 ax.text(1.02,y,('Fixed' if b else 'Both signs')+(' *' if b and row.even_sharp_separate_cannot_sign else ''),va='center',fontsize=9.2,color=cyan if b else rust,transform=ax.get_yaxis_transform())
 if y%3==1:ax.text(-.33,y,str(row.q//365)+' yr',transform=ax.get_yaxis_transform(),va='center',fontweight='bold')
ax.set_yticks(range(11,-1,-1),[x.replace('-',' − ') for x in dat.contrast]);ax.set_xlabel('Difference in truncated C  (first model minus second)',labelpad=8)
ax.legend(handles=[Line2D([],[],lw=2.5,c=gray,label='Separate FAST'),Line2D([],[],lw=3,c=cyan,label='Joint, fixed'),Line2D([],[],lw=3,c=rust,label='Joint, both signs'),Line2D([],[],color=ink,marker='o',ls='',label='IPCW')],ncol=4,fontsize=9.3,loc='lower left',bbox_to_anchor=(-.36,1.025),frameon=False,handlelength=1.6,columnspacing=1.3)
txt(.036,.126,'*  Separate extrema cannot certify these six signs, even if computed exactly.',9.6,blue,True)
txt(.036,.089,'D    Age and menopausal status       P    D + tumour size, grade and nodes',9.4)
txt(.036,.059,'R    P + hormone receptors                 At 5 years R − P first reverses at 45 of 114.',9.4)
fig.add_artist(Line2D([.588,.588],[.06,.846],color='#D6DFE4',lw=1))
txt(.614,.829,'B    TCGA  ·  Artificial censoring',13,ink,True)
txt(.614,.790,'Share of known strict comparisons certified across four horizons.',9.4)
tab=pd.read_csv(root/'results/totals.csv')
ax=fig.add_axes([.752,.563,.187,.192])
for y,p in zip([1,0],[20,60]):
 g=tab[tab.p==p].sum(numeric_only=True);v=[g.separate/g.truth,g.joint/g.truth]
 ax.barh([y+.18,y-.18],v,.27,color=[gray,cyan])
 for yy,x in zip([y+.18,y-.18],v):ax.text(x+.007,yy,f'{100*x:.1f}%',va='center',fontsize=9.4)
ax.set_yticks([1,0],['20% opportunity','60% opportunity']);ax.set_xlim(0,.41);ax.set_xticks([0,.1,.2,.3,.4]);ax.xaxis.set_major_formatter(PercentFormatter(1,0));ax.tick_params(length=0,pad=5)
txt(.614,.503,'Each level includes 79,200 dependent comparisons. No sign errors',9.3,slate)
txt(.614,.476,'among certificates. The masking opportunity exceeds the actual rate.',9.3,slate)
txt(.614,.407,'C    TCGA–UCEC  ·  Three models at 2 years',12.6,ink,True)
txt(.614,.366,'The RNA model can beat each rival on a different calendar.',9.5)
u=pd.read_csv(root/'a80/results/ucec.csv').iloc[-1]
txt(.618,.305,'11 hidden events',9.6,slate,True)
txt(.769,.305,'RNA − clinical',9.4,slate,True);txt(.873,.305,'RNA − combined',9.4,slate,True)
for ix,(name,key) in enumerate([('Calendar 1','clin'),('Calendar 2','joint')]):
 y=.258-.045*ix
 txt(.618,y,name,10)
 for x,s in zip([.787,.903],['clin','joint']):
  v=u[key+'_path_RNA_minus_'+s];txt(x,y,f'{v:+.4f}',10.6,cyan if v>0 else rust,True)
txt(.614,.150,'No calendar with at most 11 hidden events allows',10.3,blue,True)
txt(.614,.119,'the RNA model to tie for first or win outright.',10.3,blue,True)
txt(.614,.065,'At 12 events one calendar gives both wins. This example was explored post hoc.',8.7,slate)
fig.savefig(sys.argv[1],dpi=200,facecolor='white')
