import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np,pandas as pd,sympy as S
import ast
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'figure.dpi':150})
# Running example: exact parameter events and root counts.
fig,ax=plt.subplots(1,2,figsize=(7.1,2.65),layout='constrained')
a=np.linspace(0,2,400);ax[0].plot(a,np.sqrt(a),label=r'$x_+$');ax[0].plot(a,-np.sqrt(a),label=r'$x_-$');ax[0].axhline(-1,ls=':',color='0.4',label='$y=0$');ax[0].scatter([0,1],[0,-1],color='black',s=18,zorder=4);ax[0].set(xlabel=r'$\lambda$',ylabel='$x$',xlim=(-.4,2.05),title='(a) Solutions and boundary');ax[0].legend(frameon=False,fontsize=8)
for i,(v,lab,style) in enumerate([([0,2,2],'Real','--'),([0,2,1],'Admissible','-')]):
 c=f'C{i}';ax[1].stairs(v,[-.4,0,1,2],label=lab,linestyle=style,color=c,baseline=None);ax[1].scatter([0,1],[[1,2],[1,1]][i],s=18,color=c,edgecolor='white',zorder=4)
for z in [0,1]:ax[1].axvline(z,color='.7',ls=':')
ax[1].set(xlabel=r'$\lambda$',ylabel='Distinct points',ylim=(-.15,2.35),yticks=[0,1,2],title='(b) Complete count atlas');ax[1].legend(frameon=False,fontsize=8);fig.savefig('toy_atlas.pdf');plt.close(fig)
# Coupled Duffing: interval counts and exact event counts (markers); input data from actual computation.
a=pd.read_csv('duffing_cells.csv');fig,axes=plt.subplots(1,2,figsize=(7.3,2.8),layout='constrained')
for ax,(tag,g) in zip(axes,a.groupby('case',sort=False)):
 e=g[g.kind=='event'];s=g[g.kind=='interval'];mid=[float(sum(S.sympify(v))/2) for v in e.parameter];span=max(mid)-min(mid);lims=[min(mid)-.1*span,max(mid)+.1*span];bounds=[lims[0]]+mid+[lims[1]]
 for i,(key,lab,ls) in enumerate([('real','Real','--'),('admissible','Admissible','-')]):
  ax.stairs(s[key].to_list(),bounds,color=f'C{i}',label=lab,linestyle=ls,baseline=None);ax.scatter(mid,e[key],s=13,color=f'C{i}',edgecolor='white',zorder=4)
 ax.set(xlabel=r'Static load $\lambda$',ylabel='Distinct points',title=r'$\kappa='+tag.split('_')[1]+'$',xlim=lims);ax.legend(frameon=False,fontsize=8)
fig.savefig('duffing_atlas.pdf');plt.close(fig)
# Archived V3 matched timing (classification and shared build included), clear distinction.
a=pd.read_csv('matched_medians.csv');fig,axes=plt.subplots(1,2,figsize=(7.2,2.8),layout='constrained');names=['R5','R6','P33'];x=np.arange(3)
for ax,key,title in zip(axes,['class_s','total_with_shared_s'],['(a) Classification','(b) Including shared construction']):
 for j,(method,label) in enumerate([('sample','Hermite sample'),('V1','Anchored'),('V2','Hermite seed'),('V3','Orientation')]):
  z=a[a['mode']==method].set_index('case')[key];ax.bar(x+(j-1.5)*.19,[z[n] for n in names],width=.18,label=label)
 ax.set_xticks(x,names);ax.set_yscale('log');ax.set_ylabel('Median time (s)');ax.set_title(title)
axes[0].legend(fontsize=7,frameon=False);fig.savefig('timing_v4.pdf');plt.close(fig)
# Conditioning and seed sensitivity from existing event audit.
a=pd.read_csv('conditioning_v2.csv');b=pd.read_csv('conditioning_V1_archived.csv');s=pd.read_csv('seed_sensitivity.csv');print(b.columns.to_list())
fig,axes=plt.subplots(1,2,figsize=(7.2,2.85),layout='constrained')
for n,g in a.groupby('degree'):axes[0].scatter(np.full(len(g),n)+np.linspace(-.1,.1,len(g)),g.log10_cond2_augmented,s=13,label=f'n={n}')
axes[0].set(xlabel='Termination degree',ylabel=r'$\log_{10}\kappa_2(DG)$',xticks=[5,6,7],title='(a) Augmented Jacobians')
mode=['quarter','mid','three_quarter','coarse_gap_mid'];v=s.groupby('mode').success.agg(['sum','count']);axes[1].bar(range(4),[v.loc[k,'sum'] for k in mode],width=.7);axes[1].set_xticks(range(4),['1/4','1/2','3/4','Coarse'],rotation=0);axes[1].set(ylim=(0,73),ylabel='Accepted certificates',title='(b) Seed perturbations');axes[1].axhline(68,color='.4',ls=':');
for i,k in enumerate(mode):axes[1].text(i,v.loc[k,'sum']+1,str(int(v.loc[k,'sum'])),ha='center',fontsize=8)
fig.savefig('robustness_v4.pdf');plt.close(fig)
