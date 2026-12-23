"""Single-tangent Benettin runs matched across g, in fixed detector coordinates."""
import csv
import numpy as np
from fermion_amplify_20261216 import out, seed, system, step, hamiltonian

d = 70
rng = np.random.default_rng(seed)
def gaussian(shape):
    return rng.normal(size=shape)+1j*rng.normal(size=shape)

def norm(x):
    return np.sqrt(np.sum(abs(x)**2,axis=(1,2)))

x0 = gaussian((8,d,d))
x0 += x0.conj().transpose(0,2,1)
x0 -= np.trace(x0,axis1=1,axis2=2)[:,None,None]*np.eye(d)/d
x0 /= norm(x0)[:,None,None]
psi0 = gaussian(d)
psi0 /= np.linalg.norm(psi0)

def run(g,basis,gamma,dt,scale,limit):
    u,v = system(8,g,dt/scale,basis)
    a,b = np.exp(gamma*dt/d),np.exp(-gamma*dt)
    psi,x = psi0.copy(),x0.copy()
    logs = np.zeros(len(x))
    weight = np.sum(abs(x.diagonal(axis1=1,axis2=2))**2,axis=1)
    if basis=='occupation':
        # Reflection-paired rows imply a nontrivial diagonal-null commutant.
        _,s,vh = np.linalg.svd(abs(v)**2)
        dark = (v@np.diag(vh[-1]))@v.conj().T
        assert np.linalg.norm(step(u,dark,a,b)-a*dark)<1e-10
        assert abs(np.trace(dark))<1e-10
        if gamma==1 and dt==.2:
            print(g,scale,'commuting nullity lower bound',sum(s<1e-10))
    for n in range(1,limit+1):
        psi = u@psi  # rho = .3 I/d + .7 |psi><psi|
        y = step(u,x,a,b)
        gain = norm(y)
        assert gain.min()>=b-1e-10 and gain.max()<=a+1e-10
        logs += np.log(gain)
        x = y/gain[:,None,None]
        if n in (1,2,5,10,20,30,50,100,200,500,1000,2000,5000):
            rates = logs/(n*dt)
            assert abs(np.linalg.norm(psi)-1)<1e-9
            assert np.max(abs(np.trace(x,axis1=1,axis2=2)))<1e-9
            assert norm(x-x.conj().transpose(0,2,1)).max()<1e-9
            if basis in ('identity','energy'):
                expected = gamma/d + np.log1p(weight*np.expm1(-2*n*dt*gamma*(1+1/d)))/(2*n*dt)
                assert max(abs(rates-expected))<1e-10
            if not gamma:
                assert max(abs(rates))<1e-10
            for i,rate in enumerate(rates):
                yield g,basis,gamma,dt,scale,n,n*dt,i,rate

def width(g):
    h = hamiltonian(8,4,g).toarray()
    return np.linalg.norm(h-np.eye(d)*h.trace()/d)

rows = []
for g in (0.,.96):
    for gamma,dt in [(0,.2),(.25,.2),(1,.2),(4,.2),(1,.05),(1,.8)]:
        rows.extend(run(g,'occupation',gamma,dt,1.,5000 if (gamma,dt)==(1,.2) else 1000))
    for basis in ('energy','random1','random2','random3'):
        rows.extend(run(g,basis,1,.2,1.,1000))
rows.extend(run(0.,'identity',1,.2,1.,1000))
rows.extend(run(.96,'occupation',1,.2,width(.96)/width(0.),1000))
with (out/'amplify_scan_20261216.csv').open('x',newline='') as f:
    w = csv.writer(f)
    w.writerow('g basis gamma dt scale n time sample rate'.split())
    w.writerows(rows)
for g,basis,gamma,dt,scale,n,t,i,r in rows:
    if i==0 and (n==1000 or n==5000):
        a = [z[-1] for z in rows if z[:6]==(g,basis,gamma,dt,scale,n)]
        print(g,basis,gamma,dt,scale,n,np.mean(a),np.std(a,ddof=1))
