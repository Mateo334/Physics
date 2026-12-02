import numpy as np

d = 64
hbar = 2 * np.pi / d
K_values = [0.5, 1, 2, 4, 6, 8, 10, 12]
n_kicks = 20

x = 2 * np.pi * np.arange(d) / d
p = hbar * np.fft.fftfreq(d, d=1/d)

x0 = np.pi
sigma = np.sqrt(hbar / 2)
dx = (x - x0 + np.pi) % (2*np.pi) - np.pi

psi0 = np.exp(-dx**2 / (4*sigma**2)).astype(complex)
psi0 /= np.linalg.norm(psi0)

H0 = p**2 / 2
free_phase = np.exp(-1j * H0 / hbar)

def energy_uncertainty(psi):
    prob = np.abs(np.fft.fft(psi, norm="ortho"))**2
    mean = np.sum(prob * H0)
    mean2 = np.sum(prob * H0**2)
    return np.sqrt(max(0, mean2 - mean**2))

print(f"{'K':>6} {'Mean ΔH':>14} {'Mean ΔH/ℏ':>14}")

for K in K_values:
    psi = psi0.copy()
    uncertainties = []

    for _ in range(n_kicks):
        psi *= np.exp(-1j * K * np.cos(x) / hbar)
        uncertainties.append(energy_uncertainty(psi))
        psi = np.fft.ifft(
            free_phase * np.fft.fft(psi, norm="ortho"),
            norm="ortho"
        )

    mean_dH = np.mean(uncertainties)
    print(f"{K:6.1f} {mean_dH:14.6f} {mean_dH/hbar:14.6f}")

import matplotlib.pyplot as plt

K_values = np.linspace(0.5, 12, 100)
mean_uncertainties = []

for K in K_values:
    psi = psi0.copy()
    uncertainties = []

    for _ in range(n_kicks):
        psi *= np.exp(-1j * K * np.cos(x) / hbar)
        uncertainties.append(energy_uncertainty(psi))
        psi = np.fft.ifft(
            free_phase * np.fft.fft(psi, norm="ortho"),
            norm="ortho"
        )

    mean_uncertainties.append(np.mean(uncertainties) / hbar)

plt.figure(figsize=(8, 5))
plt.plot(K_values, mean_uncertainties)
plt.xlabel("Kicking strength K")
plt.ylabel(r"Mean $\Delta H_0 / \hbar_{\mathrm{eff}}$")
plt.title("Mean energy uncertainty vs K (d=64)")
plt.grid(alpha=0.3)
plt.tight_layout()
plt.show()