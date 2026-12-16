"""Generate both vector figures from the archived outputs."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator
base=Path(__file__).parent
ink='#172F43'
teal='#006A65'
rust='#AE3E15'
plt.rcParams.update({'font.size':9,'axes.spines.right':False,'axes.spines.top':False,
 'axes.edgecolor':'#6d818d','axes.labelcolor':ink,'text.color':ink,
 'xtick.color':ink,'ytick.color':ink,'axes.titleweight':'bold','axes.titlelocation':'left',
 'pdf.fonttype':42,'axes.linewidth':.6,'axes.titlesize':9.2,'axes.titlepad':10})
def setup(ax):
    ax.set_axisbelow(True)
    ax.grid(axis='y',color='#d9e2e5',lw=.6)
def save(f,name):
    f.savefig(base/name,bbox_inches='tight',pad_inches=.05)
    plt.close(f)
r=pd.read_csv(base/'envelope_demo/sweep.csv')
fig,(a,b)=plt.subplots(1,2,figsize=(6.55,2.52))
fig.subplots_adjust(wspace=.39)
for ax in [a,b]:setup(ax)
p=np.linspace(0,3.8,500)
scale=np.sqrt(1/3+p)
t=2*scale*np.sinh(np.arcsinh(1/scale**3)/3)
g=.5*(p**2+6*p*t**2+t**4)+p+t**2-4*t
q=r.q1[0]
th=r.theta1[0]
res=g-th*p-g[0]
a.plot(p,res,c=ink,label='Site cost',lw=1.6)
a.plot(p,np.where(p<=q,0,res),c=rust,ls='--',label='Envelope',lw=1.7)
a.fill_between(p,0,res,where=p<q,color=teal,alpha=.16)
a.set(xlim=(0,2.45),ylim=(-.02,.36),xlabel=r'Squared mean $p$',ylabel='Cost above the supporting line')
a.set_xticks([0,.5,1,q,2,2.4],['0','0.5','1',r'$q$','2','2.4'])
a.scatter([q],[0],s=22,c=ink,zorder=4)
a.legend(loc='upper left',frameon=False,fontsize=8)
a.set_title('a   Loss from convexification')
cut=2.799410138255264
b.axvspan(0,cut,color=teal,alpha=.08)
b.plot(r.j1,r.p1,c=ink,lw=1.6)
b.axhline(q,ls='--',c=rust,lw=1.2)
b.axvline(cut,ls=':',c=ink,lw=1)
b.scatter([cut],[q],s=22,c=ink,zorder=4)
b.text(.53,3.31,'Strict gap',fontsize=8.5,color=teal)
b.text(3.12,3.31,'Exact',fontsize=8.5)
b.text(.34,q+.16,r'Contact $q_1$',fontsize=8,color=rust)
b.set(xlim=(.1,5),ylim=(-.12,4.2),xlabel=r'First diagonal coefficient $J_{11}$',ylabel=r'Relaxed square $\hat p_1$')
b.set_xticks([.1,1,2,cut,4,5],['0.1','1','2','2.799','4','5'])
b.set_title('b   Exactness on two sites')
save(fig,'Fig1.pdf')
fig,(a,b)=plt.subplots(1,2,figsize=(6.55,2.68),sharex=True)
fig.subplots_adjust(wspace=.39,bottom=.18)
for ax,dirname,title in [(a,'warm','a   Supplied start and target'),(b,'cold','b   Initialization and gap test')]:
    setup(ax)
    s=pd.read_csv(base/dirname/'timings.csv')
    mat=s.pivot(index=['n','group','k'],columns='method',values='ms')
    methods=['DCA','BDCA','AA1-DCA','PN','Full']
    for j,key in enumerate(methods):
        v=(mat[key]/mat.Block).to_numpy()
        y=len(methods)-1-j
        ax.scatter(v,y+.13*np.sin(1.7*np.arange(len(v))),s=4,linewidths=0,alpha=.32,color=teal)
        ax.plot([v.min(),v.max()],[y,y],color=teal,lw=.6)
        ax.scatter([np.median(v)],[y],c=ink,marker='D',s=17,zorder=5)
        ax.text(49,y,'%.2f'%np.median(v),ha='right',va='center',fontsize=8)
    ax.set_yticks(range(5),['Full','Paired','AA(1)','Boosted','DCA'])
    ax.tick_params(axis='y',length=0)
    ax.axvline(1,lw=.9,ls='--',c=rust)
    ax.set(xscale='log',xlim=(.85,52),ylim=(-.55,4.55),xlabel='Time relative to block Newton')
    ax.set_xticks([1,2,4,8,16],['1','2','4','8','16'])
    ax.minorticks_off()
    ax.set_title(title)
save(fig,'Fig2.pdf')
