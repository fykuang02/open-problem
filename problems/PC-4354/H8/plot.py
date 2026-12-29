"""Create the paper figure from derived tables. Requires Matplotlib."""
from pathlib import Path
import csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

root=Path(__file__).resolve().parent
def read(name):
    with (root/'results'/(name+'.csv')).open() as f:
        return list(csv.DictReader(f))


ink='#182e44'
soft='#4e6376'
teal='#007E7B'
blue='#4057A7'
red='#BA4C25'
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,
    'axes.spines.left':False,'axes.edgecolor':'#c6d2dd','axes.labelcolor':soft,
    'xtick.color':soft,'ytick.color':soft,'text.color':ink,'mathtext.fontset':'dejavusans',
    'xtick.major.size':3,'ytick.major.size':0,'axes.axisbelow':True})
fig,axes=plt.subplots(2,2,figsize=(12,7.9))
fig.subplots_adjust(left=.095,right=.963,bottom=.15,top=.799,hspace=.60,wspace=.29)
fig.text(.057,.943,'Spin and charge share a stripe pattern',fontsize=21,fontweight='bold')
fig.text(.057,.899,'Periodic Hubbard model     /     U = 8t     /     filling 7/8     /     finite variational states',fontsize=11,color=soft)
grid=read('grid')
sizes=[('tp0_L16_nngpeps',16,blue,'o'),('tp0_L32_nngpeps',32,teal,'s')]
for i,(name,L,c,m) in enumerate(sizes):
    rows=[r for r in grid if r['state']==name]
    for a,key,y in zip(axes[0],['charge','spin'],[0,L//2]):
        rr=[r for r in rows if int(r['j'])==y and int(r['i'])<=L//2]
        a.plot([int(r['i'])*2/L for r in rr],[float(r[key]) for r in rr],
               lw=1.7,ms=5,color=c,marker=m,mec='white',mew=.65,zorder=3-i)
    fig.add_artist(Line2D([.63+.169*i],[.944],marker=m,ms=7,color=c,
                          transform=fig.transFigure))
    fig.text(.644+.169*i,.938,[r'$16 \times 16$   $N_v = 4$',r'$32 \times 32$   $N_v = 3$'][i],color=c,fontsize=11)
for ax,title in zip(axes.ravel(),['a    Charge along (q, 0)','b    Spin along (q, π)',
    'c    Phase alignment on 32 × 32','d    Far d-wave pair correlations']):
    ax.set_title(title,loc='left',fontsize=13,color=ink,fontweight='bold',pad=13)
    ax.grid(axis='y',color='#DFE7EE',linewidth=.8)
for a,k,lim,tx in zip(axes[0],[.25,.875],[.96,22.4],['π/4','7π/8']):
    a.set_xlim(-.02,1.02)
    a.set_xticks([0,.25,.5,.75,1],['0','π/4','π/2','3π/4','π'])
    a.set_xlabel('Wave vector q')
    a.set_ylim(0,lim)
    a.axvline(k,color='#8d9dad',ls=':',zorder=0)
    a.text(k+.035 if k<.5 else k-.035,lim*.89,tx,ha='left' if k<.5 else 'right',fontsize=11,color=ink)
axes[0,0].set_ylabel('Charge structure factor')
axes[0,0].axhline(.29192,color=red,ls='--',lw=1.1)
axes[0,0].text(.985,.33,'(π, π)  ≈  0.292 at both sizes',ha='right',color=red)
axes[0,1].set_ylabel('Full spin structure factor')
a=axes[1,0]
mix=read('mix')
names=['tp0_L32_nngpeps','tp0_L32_nnfpeps','tp0_L32_bcs']
for i,name in enumerate(names):
    for axis,c,offset in [('x',teal,.17),('y','#A3B4C9',-.17)]:
        r=next(r for r in mix if r['state']==name and r['axis']==axis)
        val=float(r['align45'])*100
        a.barh(2-i+offset,val,height=.28,color=c)
        a.text(val+1.2,2-i+offset,'%.1f'%val,va='center',fontsize=9.5)
a.set_yticks([0,1,2],['BCS','NN-fPEPS','NN-GPEPS'])
a.set_xlim(0,114)
a.set_ylim(-.53,2.65)
a.set_xticks([0,25,50,75,100])
a.grid(False)
a.grid(axis='x',color='#DFE7EE')
a.set_xlabel('Snapshots with phase mismatch below 45° (%)')
a.legend(handles=[Line2D([],[],lw=6,color=c,label=l) for c,l in
    [(teal,'x modulation'),('#A3B4C9','rotated')]],fontsize=9,loc='upper right',
    ncol=2,frameon=False,bbox_to_anchor=(1.04,1.04),handlelength=1.2,columnspacing=1.2)
a=axes[1,1]
for i,(name,L,c,m) in enumerate(sizes):
    r=next(r for r in read('pairs') if r['state']==name)
    for j,key in enumerate(['along','across']):
        a.errorbar(j-.105+.21*i,1.e6*float(r[key]),yerr=1.e6*float(r[key+'_env']),
                   marker=m,color=c,capsize=5,elinewidth=1.7,ms=7)
a.set_ylabel(r'Connected pair mean  ($\times 10^{-6}$)')
a.set_xticks([0,1],['Along stripes','Across stripes'])
a.axhline(0,lw=.9,color='#91A3B7')
a.set_xlim(-.5,1.5)
a.set_xlabel('Directional sectors at long distances')
fig.text(.056,.059,'a, b and d use NN-GPEPS maps. Bars in d use mean marginal errors as covariance envelopes. Panel c uses 8,192 records per state.',color=soft,fontsize=9.2)
fig.text(.056,.031,'Data from Chen et al. and Chi et al.    /    H8 reanalysis of archived samples    /    No infinite-volume extrapolation',color=soft,fontsize=9.2)
fig.savefig(root/'stripes.png',dpi=144,facecolor='white')
