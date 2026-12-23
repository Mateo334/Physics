"""Fixed occupation readout of two matched, initially invisible phase partners."""
from fermion_readout_fast_20261205 import np, RESULTS, setup, SEED, hamiltonian
import matplotlib.pyplot as plt
import argparse

psi = setup(70, 100, SEED)[0]
phase = np.random.default_rng(20261215).normal(size=psi.shape)
phi = psi*np.exp(-.01j*phase)
pair = np.vstack((psi, phi))
# Both trace distances carry the same .7 from the mixed-state preparation.
distance = np.sqrt(1-abs((psi.conj()*phi).sum(axis=1))**2)
assert min(distance) > .001
parser = argparse.ArgumentParser()
parser.add_argument('--dt', type=float, choices=(.002,.02,.2), default=.02)
dt = parser.parse_args().dt
t = np.arange(301)*dt
early = np.arange(51)*min(dt,.02)
stem = 'fermion_visibility_20261215'
if dt != .02:
    original = np.load(RESULTS/f'{stem}.npz')['visibility']
    stem += f'_dt{dt:g}'
gs = [0., .48, .96]
fig, axes = plt.subplots(2, 3, figsize=(12,6.6), sharey=True)
curves = []
for j, (g, color) in enumerate(zip(gs, ['#1065a0','#008369','#c44c12'])):
    h = hamiltonian(8,4,g).toarray()
    e, v = np.linalg.eigh(h)
    speed = np.linalg.norm(h-np.diag(h.diagonal()))
    if not j:
        base = speed
    ratio = speed/base
    dp = 2*((pair@h.T)*pair.conj()).imag
    slope = abs(dp[:100]-dp[100:]).sum(axis=1)/(2*distance)
    def evolve(times):
        coeff = pair@v
        out = []
        for time in times:
            p = abs((coeff*np.exp(-1j*time*e))@v.T)**2
            assert abs(p.sum(axis=1)-1).max() < 1e-10
            out.append(abs(p[:100]-p[100:]).sum(axis=1)/(2*distance))
        return np.array(out)
    y = evolve(t)
    assert y[0].max()<1e-10 and y.max()<=1+1e-10
    assert abs(evolve([1e-5])[0]/1e-5-slope).max()<1e-4
    if dt == .002:
        assert abs(y[::10]-original[j,:31]).max() < 1e-10
    elif dt == .2:
        assert abs(y[:31]-original[j,::10]).max() < 1e-10
    zoom = evolve(early)
    matched = evolve(early/ratio)
    curves.append(y)
    print(g, 'slope, SE, matched slope, matched mean at', early[10], 'means at', t[[10,25,50,300]],
          slope.mean(), slope.std(ddof=1)/10, slope.mean()/ratio, matched[10].mean(),
          y[[10,25,50,300]].mean(axis=1))
    for ax, x, data in [(axes[0,j],t,y[:,:3]), (axes[1,0],early,zoom),
                         (axes[1,1],t,y),(axes[1,2],early,matched)]:
        if ax is axes[0,j]:
            ax.plot(x,data,color=color,lw=1,alpha=.64)
            ax.plot(x,y.mean(axis=1),color='#202732',lw=1.8)
            ax.set_title(f'g = {g:g}   |   three pairs + mean',color=color,weight='bold')
        else:
            ax.plot(x,data.mean(axis=1),color=color,lw=2,label=f'g = {g:g}')
for ax,title in zip(axes[1],['Mean • early growth','Mean • full window','Mean • hopping scale matched']):
    ax.set_title(title,weight='bold')
axes[1,1].legend(loc='lower right',frameon=False)
for ax in axes.flat:
    ax.set_xlabel('Time' if ax is not axes[1,2] else 'Rescaled time')
    ax.set_ylim(0,.72)
    ax.set_xlim(left=0)
    ax.grid(alpha=.17)
    ax.spines[['top','right']].set_visible(False)
for ax in axes[:,0]:
    ax.set_ylabel('Normalized visibility')
fig.suptitle(f'Growth of distinguishability  |  fixed occupation measurement  |  Δt = {dt:g}',fontsize=15,weight='bold')
fig.text(.5,.015,'8 sites, 4 fermions    •    100 matched pairs per coupling    •    black lines: ensemble means',ha='center')
fig.tight_layout(rect=(0,.04,1,.97))
with (RESULTS/f'{stem}.png').open('xb') as f:
    fig.savefig(f,format='png',dpi=145)
with (RESULTS/f'{stem}.npz').open('xb') as f:
    np.savez(f,t=t,g=gs,visibility=curves)
