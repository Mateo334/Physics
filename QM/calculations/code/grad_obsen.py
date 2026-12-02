
import numpy as np
from scipy.optimize import minimize

def maximize_obsen_rate(rho, H, m=4, restarts=10):
    d = rho.shape[0]
    drho = -1j * (H @ rho - rho @ H)

    def make_povm(x):
        A = x[:m*d*d].reshape(m, d, d) + 1j * x[m*d*d:].reshape(m, d, d)
        B = np.matmul(A.conj().transpose(0, 2, 1), A)
        M = B.sum(axis=0)

        eig, U = np.linalg.eigh(M)
        eig = np.maximum(eig, 1e-12)
        Minv = (U * eig**(-0.5)) @ U.conj().T

        return np.array([Minv @ b @ Minv for b in B])

    def objective(x):
        E = make_povm(x)
        p = np.real(np.einsum("ab,iba->i", rho, E))
        dp = np.real(np.einsum("ab,iba->i", drho, E))
        V = np.real(np.trace(E, axis1=1, axis2=2))

        p = np.maximum(p, 1e-15)
        V = np.maximum(V, 1e-15)
        return np.sum(dp * np.log(p / V))  # Negative rate

    rng = np.random.default_rng(42)
    best = None

    for _ in range(restarts):
        x0 = rng.normal(size=2*m*d*d)
        res = minimize(objective, x0, method="L-BFGS-B")

        if best is None or res.fun < best.fun:
            best = res

    return -best.fun, make_povm(best.x)

rho = np.array([[0.8, 0], [0, 0.2]], dtype=complex)
H = np.array([[0, 1], [1, 0]], dtype=complex)

rate, povm = maximize_obsen_rate(rho, H, m=4)

print("Maximum rate found:", rate)
print("POVM:", povm)