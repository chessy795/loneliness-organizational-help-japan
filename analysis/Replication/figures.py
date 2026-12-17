"""From the extracted root use python Replication/figures.py Results figures."""
from pathlib import Path as P
import sys
import matplotlib as mpl
mpl.use('Agg')
import pandas as pd,numpy as np,matplotlib.pyplot as plt
from matplotlib.lines import Line2D
r,d=map(P,sys.argv[1:]);d.mkdir(exist_ok=True,parents=True)
navy,teal,red,gray,rule='#172f44','#00645f','#993915','#52667a','#ccd7dd'
plt.rcParams.update({'font.family':'DejaVu Sans','text.color':navy,'axes.labelcolor':navy,'xtick.color':navy,'ytick.color':navy,'font.size':10.6,'pdf.fonttype':42,'ps.fonttype':42})
def save(n):
 for ext in ('png','pdf','eps'):fig.savefig(d/f'Figure_{n}.{ext}',dpi=500,facecolor='white')
 plt.close(fig)
J=pd.read_csv(r/'jp_results.csv')
X=J[(J.year>=2022)&(J.measure=='direct')].reset_index(drop=True)
fig,ax=plt.subplots(figsize=(7.45,3.75))
styles=[('no_need','Selected no need',teal,'o',0),('pct','All nonrecipients',gray,'s',-.20),('received','Recipients',navy,'D',.2),('other','Other nonrecipients',red,'^',0)]
for i,row in X.iterrows():
 ax.axhline(i,color=rule,linewidth=.65,zorder=-2)
 for k,label,c,marker,shift in styles:
  x=row[k];le=k=='no_need'
  ax.scatter([x],[i+shift],color=c,s=47,marker=marker,zorder=3)
  ax.text(x+(-.22 if le else .22),i+shift,f'{x:.1f}',va='center',ha='right' if le else 'left',color=c,weight='bold',bbox=dict(facecolor='white',edgecolor='none',pad=.25))
ax.set(yticks=range(4),yticklabels=X.year.astype(int),xticks=range(0,14,2),xlim=(0,13),ylim=(3.5,-.5),xlabel='Respondents who often or always felt lonely (%)')
ax.spines[:].set_visible(False);ax.tick_params(length=0,pad=6)
fig.legend(handles=[Line2D([0],[0],label=lab,marker=m,ls='none',markersize=6.5,color=c)for _,lab,c,m,_ in styles],loc='upper center',bbox_to_anchor=(.5,1.007),ncol=4,frameon=False,handletextpad=.4,columnspacing=1.1,handlelength=.7,fontsize=9.45)
fig.subplots_adjust(left=.083,right=.992,bottom=.18,top=.864)
save(1)
t=pd.read_csv(r/'tests.csv').set_index('sample');labs=[{'B':'BRFSS','H':'Pulse','N':'NHIS'}[x[0]]+' '+x[1:]for x in t.index]
fig,axs=plt.subplots(1,2,figsize=(7.65,5.22),sharey=True)
for a,k,h,col in zip(axs,['gap','alwaysAmongFrequent'],['a   Usually or always lonely','b   Always among this group'],[teal,red]):
 a.axhspan(4.5,13.5,color='#eff3f5')
 a.axvline(0,color=navy,lw=1)
 for i,x in enumerate(t.index):
  v=pd.read_csv(r/(x+'_extra.csv')).set_index('key').loc[k]
  assert -48<v.lo<v.hi<29
  a.plot([v.lo,v.hi],[i,i],lw=1.65,color=col)
  a.plot(v.value,i,marker='D' if x=='B2025'else 'o',ms=5,color=col)
  a.text(1.19,i,f'{v.value:+.1f}'.replace('-','−'),ha='right',va='center',transform=a.get_yaxis_transform(),color=col,fontsize=9.8)
 a.set(ylim=(13.65,-.65),xlim=(-48,29),yticks=range(len(labs)),yticklabels=labs,xticks=[-40,-20,0,20])
 a.set_title(h,color=col,fontsize=10.4,weight='bold',loc='left',pad=10)
 a.spines[:].set_visible(False);a.tick_params(length=0,pad=5,labelsize=10)
fig.subplots_adjust(left=.155,right=.93,bottom=.14,top=.90,wspace=.36)
fig.text(.54,.025,'Difference in percentage points, rare support minus no support',ha='center',fontsize=10)
save(2)
