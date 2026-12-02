import numpy as np
import scipy as sc

alpha = 0.51360266
beta  = 0.61584087
a     = 0.57173415
I = np.identity(2)
Z = np.array([
    [1, 0],
    [0, -1]
])


P = np.array([
    [1, 0],
    [0, 0]
])
D = P + a*(I-P)

X = np.array([
    [0, 1],
    [1, 0]
])

theta = np.pi / 4
phi = np.pi / 6

V1 = np.cos(theta) * I - 1j * np.sin(theta) * X
V2 = np.cos(phi) * I - 1j * np.sin(phi) * Z
V = np.array([V1, V2])
A = np.array(alpha*V)
A3 = beta*D
A4 = sc.linalg.sqrtm((1-2*alpha**2)*I - beta**2*D@D)
A = np.array([alpha*V1, alpha*V2, A3, A4])

S = np.zeros((2, 2), dtype=complex)

for Aj in A:
    S += Aj.conj().T @ Aj

B = np.random.randn(2, 2) + 1j * np.random.randn(2, 2)

rho = B @ B.conj().T
rho = rho / np.trace(rho)

import matplotlib.pyplot as plt
from scipy.special import rel_entr

# Von Neumann entropy
eig = np.linalg.eigvalsh(rho)
S_vn = -np.sum(eig[eig > 0] * np.log(eig[eig > 0]))

# Observational entropy
N = 10
S_obs = []

K = np.array([I], dtype=complex)

for n in range(1, N + 1):
    K = np.array([a @ k for k in K for a in A])

    Pi = K.conj().transpose(0, 2, 1) @ K

    p = np.einsum('ij,nji->n', rho, Pi).real
    q = np.trace(Pi, axis1=1, axis2=2).real / 2

    S = np.log(2) - np.sum(rel_entr(p, q))
    S_obs.append(S)

    print(n, S)
print("VN entropy:", S_vn)
print("Final ObsEn:", S_obs[-1])
print("Difference:", S_obs[-1] - S_vn)
print("alpha, beta, a:", alpha, beta, a)
# Plot
plt.plot(range(1, N + 1), S_obs, 'o-', label='Observational entropy')
plt.axhline(S_vn, linestyle='--', label='Von Neumann entropy')
plt.axhline(np.log(2), linestyle=':', label='ln(2)')

plt.xlabel('Number of measurements n')
plt.ylabel('Entropy')
plt.legend()
plt.grid()
plt.show()