"""Compare matched adaptive Petz runs, before vs after adding spectral pinching."""
import csv
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np

folder = Path(__file__).resolve().parents[1]/'results'
t = np.arange(1,31)*.2
fig, axes = plt.subplots(2,2,figsize=(11,7),sharex=True)
for projected, name in enumerate(('adaptive_20261214','postpetz_20261215')):
    with (folder/f'fermion_{name}.csv').open() as f:
        rows = [r for r in csv.DictReader(f) if r['frozen']=='False']
    for col, kind in enumerate(('pair','field')):
        for g, color in [('0.0','#0067a5'),('0.96','#c54c13')]:
            a = np.full((32,30),np.nan)
            for r in rows:
                if r['kind']==kind and r['g']==g:
                    a[int(r['sample']),int(float(r['step']))-1] = float(r['log_feedback'])
            assert np.isfinite(a).all()
            label = ('Integrable' if g=='0.0' else 'Nonintegrable') + (' + projection' if projected else ' • Petz only')
            for row, y in enumerate((a/t, np.diff(a,axis=1)/.2)):
                axes[row,col].plot(t[row:],np.median(y,axis=0),color=color,
                                   ls='--' if projected else '-',lw=2,label=label)
for ax in axes.flat:
    ax.axhline(0,color='#555555',lw=.8)
    ax.grid(alpha=.18)
    ax.spines[['top','right']].set_visible(False)
    ax.set_xlim(0,6.05)
    ax.set_xticks(range(7))
for ax,title in zip(axes[0],['Two-site reduced basis','State-dependent observable']):
    ax.set_title(title,weight='bold')
for ax in axes[1]:
    ax.set_xlabel('Time')
axes[0,0].set_ylabel('Running rate')
axes[1,0].set_ylabel('Single-step rate')
fig.suptitle('Adaptive Petz feedback  |  8 sites, 4 fermions',weight='bold',fontsize=15)
fig.legend(*axes[0,0].get_legend_handles_labels(),loc='upper center',
           bbox_to_anchor=(.5,.935),ncol=4,frameon=False,fontsize=9)
fig.text(.5,.02,'Medians of 32 matched samples. Running rates use each protocol’s initial readout. Single-step rates start at step 2.',ha='center',fontsize=10)
fig.tight_layout(rect=(0,.05,1,.88))
with (folder/'fermion_rates_20261215.png').open('xb') as f:
    fig.savefig(f,format='png',dpi=160)
