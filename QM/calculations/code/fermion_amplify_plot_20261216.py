"""Plot matched means and ordered full spectra for the eight-site experiment."""
import numpy as np
import matplotlib.pyplot as plt
from fermion_amplify_20261216 import out

data = np.genfromtxt(out/'amplify_scan_20261216.csv',delimiter=',',names=True,dtype=None,encoding='utf8')
fig,axes = plt.subplots(2,2,figsize=(11,7))
for g,color,name in [(0.,'#1264a3','g = 0'),(.96,'#ba4515','g = 0.96')]:
    sub = data[(data['g']==g)&(data['gamma']==1)&(data['dt']==.2)&(data['scale']==1)]
    for ax,bases in zip(axes[0],[['occupation'],['random1','random2','random3']]):
        a = sub[np.isin(sub['basis'],bases)]
        ns = np.unique(a['n'])
        rates = np.array([a['rate'][a['n']==n] for n in ns])
        assert rates.shape==(len(ns),8*len(bases))
        ax.semilogx(ns,rates.mean(1),'o-',color=color,ms=4,label=name)
        ax.fill_between(ns,rates.min(1),rates.max(1),color=color,alpha=.12)
    for ax,basis in zip(axes[1],['occupation','random1']):
        y = np.load(out/f'amplify_8_{g}_{basis}_20261216.npz')['rates']
        assert len(y)==4899
        ax.plot(np.arange(1,len(y)+1),y,color=color,lw=1.5)
        print(g,basis,'below -.04',sum(y<-.04),'positive sum',sum(y[y>0]))
for ax,title in zip(axes[0],['Occupation basis','Random bases (3 draws)']):
    ax.set_title(title,weight='bold')
    ax.axhline(1/70,color='black',linestyle=':',label='Amplification ceiling')
    ax.set_xlabel('Iterations N (log scale)')
    ax.set_ylabel('Mean running rate')
axes[0,0].legend(frameon=False,fontsize=9)
for ax,title in zip(axes[1],['Occupation basis','First random basis']):
    ax.set_title(title,weight='bold')
    ax.set_ylabel('Asymptotic exponent')
    ax.set_xlabel('Index in descending order')
    ax.set_yscale('symlog',linthresh=.02)
    ax.axhline(0,color='gray',lw=.8)
for ax in axes.flat:
    ax.grid(alpha=.18)
    ax.spines[['top','right']].set_visible(False)
fig.suptitle('Auxiliary tangent dynamics  |  8 sites, 4 fermions  •  γ = 1, Δt = 0.2',weight='bold',fontsize=15)
fig.text(.5,.015,'Top: range over 8 tangents per basis.    Bottom: all 4,899 rates, linear near zero and logarithmic in the tails.',ha='center')
fig.tight_layout(rect=(0,.045,1,.96))
with (out/'amplify_20261216.png').open('xb') as f:
    fig.savefig(f,format='png',dpi=150)
