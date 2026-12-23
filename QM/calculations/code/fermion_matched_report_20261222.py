"""Paired log ratios between each core and the free chain at identical hopping."""
import numpy as np
from scipy.stats import spearmanr
import matplotlib.pyplot as plt
from fermion_sparse_staged_20261204 import OUT

def compare(m,stride):
    a = np.load(OUT/f'matched_20261222_m{m}.npz')
    models = a['models']
    curves = a['curves'][:,::stride]
    r = a['r']
    if m==5 and stride==1:
        # Independent single-particle Slater determinant checks at t=.24.
        assert np.allclose(curves[[0,24],12,16:].mean(axis=1),
                           [[4.589890979918,1.785075360426],[4.960828314485,2.578641068073]],
                           rtol=0,atol=1e-10)
        print('peak-time mean physical and configuration for A, occupation')
        for i in [0,1,24,29]:
            print(models[i],curves[i,12,:16].mean(axis=0),curves[i,12,16:].mean(axis=0))
    results = {}
    for (x,y),c,stat in zip(models,curves,r):
        if y==-1:
            baseline = c
            continue
        values = []
        for path in (c,baseline):
            physical,conf = path.T
            vals = [conf[:,12//stride]]
            for delta in (.5,1,2):
                change = physical-physical[:,:1]
                k = np.argmax(change>=delta,axis=1)
                i = np.arange(len(k))
                lo,hi = change[i,k-1],change[i,k]
                weight = (delta-lo)/np.where(k,hi-lo,1)
                vals.append(np.where(k,conf[i,k-1]+weight*(conf[i,k]-conf[i,k-1]),np.nan))
            values.append(np.array(vals))
        results[x,y] = np.log(values[0]/values[1]),stat
    return results

full = compare(5,1)
for test in (compare(5,2),compare(7,1)):
    print('max paired log discrepancy, changed eligibility')
    diff = np.array([full[k][0]-v[0] for k,v in test.items()])
    print(np.nanmax(abs(diff),axis=(0,2)),sum(np.sum(np.isnan(full[k][0])!=np.isnan(v[0])) for k,v in test.items()))

def pct(x):
    return 100*np.expm1(x)

fig,axes = plt.subplots(2,3,figsize=(11,6),layout='constrained')
for row,(name,group) in enumerate([('A eigenstates',slice(0,16)),('Occupation states',slice(16,None))]):
    print(name)
    vals = np.array([v[0][:,group] for v in full.values()])
    r = np.array([v[1] for v in full.values()])
    means = np.nanmean(vals,axis=2)
    print('minimum matches',np.isfinite(vals).sum(axis=2).min(axis=0))
    for j in range(1,4):
        fixed = vals[:,j,:]
        fixed = fixed[:,np.isfinite(fixed).all(axis=0)]
        if fixed.shape[1]:
            avg = fixed.mean(axis=1)
            print('common starts',fixed.shape[1], 'endpoint effects',pct(avg[[0,-1]]).round(2),
                  'rank correlation',round(float(spearmanr(r,avg).statistic),3))
    for k in [(0,0),(0,.96),(.96,0),(.96,.96)]:
        z = full[k][0][:,group]
        print(k,'r',round(full[k][1],3),'percent',pct(np.nanmean(z,axis=1)).round(2),
              'wins',(z>0).sum(axis=1),'eligible',np.isfinite(z).sum(axis=1))
    print('rank correlation', [round(float(spearmanr(r,y).statistic),3) for y in means.T])
    print('r and +1 effect')
    print(r.reshape(5,5).round(3),pct(means[:,2]).reshape(5,5).round(1))
    for col,ax in enumerate(axes[row]):
        data = pct(means[:,col+1]).reshape(5,5)
        limit = max(abs(data.min()),abs(data.max()))
        im = ax.imshow(data,cmap='RdBu_r',vmin=-limit,vmax=limit,origin='lower')
        ticks = ['0','.24','.48','.72','.96']
        ax.set_xticks(range(5),ticks)
        ax.set_yticks(range(5),ticks)
        if row==1:
            ax.set_xlabel("V′")
        if col==0:
            ax.set_ylabel(name+"   |   t′")
        if row==0:
            ax.set_title('Gain of '+['0.5','1','2'][col]+' effective sites')
        for (i,j),v in np.ndenumerate(data):
            ax.text(j,i,f'{v:+.1f}',ha='center',va='center',fontsize=8,color='white' if abs(v)>.57*limit else 'black')
fig.suptitle('Configuration participation vs hopping-matched free control (%)\nPaired geometric means, first crossings by time 2 • colors scaled per panel')
with (OUT/'matched_20261222.png').open('xb') as f:
    fig.savefig(f,dpi=160)
