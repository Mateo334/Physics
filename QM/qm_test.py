"""Optimize a fixed four-outcome qubit instrument using Monte Carlo histories.

Requirements: numpy, scipy, numba, matplotlib
Run: python optimize_obsen_mc.py

One instrument is optimized against the same collection of density matrices.
History K_{i1...in} = A_in ... A_i1 (no extra unitary between steps).
"""
import numpy as np
from scipy.optimize import differential_evolution
from scipy.special import rel_entr
from numba import njit
import matplotlib.pyplot as plt

I = np.eye(2, dtype=np.complex128)
X = np.array([[0, 1], [1, 0]], dtype=np.complex128)
Z = np.array([[1, 0], [0, -1]], dtype=np.complex128)
P = np.diag([1., 0.]).astype(np.complex128)
V1 = np.cos(np.pi/4)*I - 1j*np.sin(np.pi/4)*X
V2 = np.cos(np.pi/6)*I - 1j*np.sin(np.pi/6)*Z


def kraus(alpha, t, a):
    """beta=t*sqrt(1-2*alpha**2); all effects positive for 0<=t,a<=1."""
    beta = t*np.sqrt(1.-2.*alpha*alpha)
    D = P + a*(I-P)
    residual = (1.-2.*alpha*alpha)*I - beta*beta*(D@D)
    # Diagonal residual in this chosen basis; exact positive square root.
    A4 = np.diag(np.sqrt(np.maximum(np.diag(residual).real, 0.))).astype(complex)
    A = np.stack((alpha*V1, alpha*V2, beta*D, A4))
    return A, beta


def sample_states(count, seed=123):
    rng = np.random.default_rng(seed)
    B = rng.standard_normal((count, 2, 2)) + 1j*rng.standard_normal((count, 2, 2))
    rho = B @ B.conj().transpose(0, 2, 1)
    rho /= np.trace(rho, axis1=1, axis2=2)[:, None, None]
    return rho


def vn_entropy(rho):
    ev = np.linalg.eigvalsh(rho)
    ev = np.clip(ev, 1.e-300, 1.)
    return -np.sum(ev*np.log(ev), axis=-1)


def transfer_matrices(A):
    """Real Bloch representation x=(Tr rho,Tr rho X,Tr rho Y,Tr rho Z)."""
    Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
    basis = np.stack((I, X, Y, Z))
    T = np.empty((4,4,4), dtype=np.float64)
    for j in range(4):
        for nu in range(4):
            transformed = A[j] @ basis[nu] @ A[j].conj().T
            for mu in range(4):
                T[j,mu,nu] = np.trace(basis[mu] @ transformed).real/2.
    return T


def bloch(rho):
    Y = np.array([[0,-1j],[1j,0]], dtype=complex)
    return np.array([np.trace(B @ rho).real for B in (I,X,Y,Z)])


@njit
def mc_one_state(T, x_initial, n, trajectories, seed):
    """MC KL and standard error using only real 4-vectors."""
    np.random.seed(seed)
    total = 0.
    total_sq = 0.
    for sample in range(trajectories):
        x = x_initial.copy()
        y = np.array([1.,0.,0.,0.])
        log_ratio = 0.
        for step in range(n):
            p = np.empty(4)
            psum = 0.
            for j in range(4):
                v = 0.
                for k in range(4):
                    v += T[j,0,k]*x[k]
                p[j] = max(0., v)
                psum += p[j]
            u = np.random.random()*psum
            choice = 3
            cumul = 0.
            for j in range(4):
                cumul += p[j]
                if u < cumul:
                    choice = j
                    break
            xn = np.zeros(4)
            yn = np.zeros(4)
            for mu in range(4):
                for nu in range(4):
                    xn[mu] += T[choice,mu,nu]*x[nu]
                    yn[mu] += T[choice,mu,nu]*y[nu]
            r = max(xn[0], 1.e-300)
            s = max(yn[0], 1.e-300)
            log_ratio += np.log(r/s)
            x = xn/r
            y = yn/s
        total += log_ratio
        total_sq += log_ratio*log_ratio
    mean = total/trajectories
    variance = max(0., total_sq/trajectories-mean*mean)
    return mean, np.sqrt(variance/max(trajectories-1,1))


def estimate(A, states, n, trajectories, seed):
    sn = vn_entropy(states)
    T = transfer_matrices(A)
    gaps, errors = [], []
    for k, rho in enumerate(states):
        d, stderr = mc_one_state(T, bloch(rho), n, trajectories, seed+k*7919)
        gaps.append(np.log(2)-d-sn[k])
        errors.append(stderr)
    return np.asarray(gaps), np.asarray(errors)


def exact_entropy(A, rho, n):
    K = np.array([I])
    for _ in range(n):
        K = (A[:, None, :, :] @ K[None, :, :, :]).reshape(-1, 2, 2)
    pi = K.conj().transpose(0, 2, 1) @ K
    p = np.einsum('ij,nji->n',rho,pi).real
    q = np.trace(pi,axis1=1,axis2=2).real/2.
    return np.log(2)-np.sum(rel_entr(p,q))


def main():
    TRAIN_N = 300             # raise to 1000 once the first test works
    TRAIN_TRAJECTORIES = 400 # trajectories per state per parameter evaluation
    TRAIN_STATES = 6
    POPSIZE = 6
    MAXITER = 8             # raise to 20-50 for a more extensive search
    VALIDATE_N = (10, 100, 300, 1000)
    VALIDATE_TRAJECTORIES = 2500

    train = sample_states(TRAIN_STATES, seed=2026)
    test = sample_states(12, seed=2027)
    # For fair optimization, every candidate uses identical random-number seeds.
    # Differential evolution with stochastic objective can still overfit those seeds:
    # independently validate optimized parameters below.
    def objective(x):
        A, _ = kraus(*x)
        gaps, _ = estimate(A, train, TRAIN_N, TRAIN_TRAJECTORIES, seed=456)
        return float(np.mean(gaps))

    bounds = [(0.05, 0.65), (0.05, 0.98), (0.02, 0.98)]  # alpha, t, a
    print('Compiling Monte Carlo kernel and checking against exact enumeration...', flush=True)
    A0, _ = kraus(.35, .55/np.sqrt(1-2*.35**2), .3)
    rho0 = train[0]
    truth = exact_entropy(A0, rho0, 4)
    approximate, se = mc_one_state(transfer_matrices(A0), bloch(rho0), 4, 15000, 999)
    approx_entropy = np.log(2)-approximate
    print(f'n=4 exact={truth:.6f}; MC={approx_entropy:.6f} ± {1.96*se:.6f} (95% approx CI)', flush=True)
    print('Optimizing: candidate alpha, t, a (beta reconstructed from t)...', flush=True)
    result = differential_evolution(objective, bounds, seed=102, popsize=POPSIZE,
                                    maxiter=MAXITER, polish=False, disp=True)
    alpha, t, a = result.x
    A_best, beta = kraus(alpha, t, a)
    print('\n===== BEST FIXED POVM =====')
    print(f'alpha = {alpha:.8f}\nbeta  = {beta:.8f}\na     = {a:.8f}')
    print(f'train mean gap at n={TRAIN_N}: {result.fun:.8f}')
    print('completeness:', np.allclose(sum(aj.conj().T@aj for aj in A_best), I))
    print('\nIndependent test states (mean gap ± approximate 95% MC uncertainty):')
    xs, ys, errs = [], [], []
    for n in VALIDATE_N:
        gaps, ses = estimate(A_best, test, n, VALIDATE_TRAJECTORIES, seed=9001)
        mean_gap = gaps.mean()
        # uncertainty of MC average, conditional on the 12 fixed test states
        err = 1.96*np.sqrt(np.sum(ses**2))/len(test)
        xs.append(n); ys.append(mean_gap); errs.append(err)
        print(f'n={n:4d}: gap = {mean_gap:.7f} ± {err:.7f}; state range [{gaps.min():.5f}, {gaps.max():.5f}]', flush=True)
    plt.errorbar(xs, ys, yerr=errs, fmt='o-', capsize=3)
    plt.xscale('log'); plt.xlabel('History length n')
    plt.ylabel('Mean observational entropy − mean VN entropy')
    plt.title('Independent validation of optimized POVM')
    plt.grid(True); plt.tight_layout(); plt.show()

if __name__ == '__main__':
    main()
