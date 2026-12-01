# Chaotic material flow from a stationary finite-dimensional quantum current

Updated 2026-11-26. Status: [Reviewed proof] for the finite-dimensional realization, normalization and revival obstruction; [Candidate proof] for the horseshoe argument using standard Melnikov, inclination and Smale–Birkhoff theorems. Algebra and theorem hypotheses were checked directly and independently audited. The full analytic splitting remainder is not reproduced. No numerical experiment, explicit smallness threshold or novelty claim.

## Scope

An autonomous closed **18-dimensional** kinetic system has a stationary density matrix whose standard probability current defines a smooth, nowhere-vanishing classical flow with a small-parameter horseshoe. There is no external drive, intermediate measurement, evolving Hilbert-space cutoff or coherent-state resetting.

The varied object is the **initial position of a current parcel**, not the initial quantum preparation. Consequently this is classical chaos extracted from exact quantum data, not positive physical initial-state quantum Lyapunov exponents. An exact revival below prevents identifying the hyperbolic parcel directions with locally resolving quantum preparation/readout tags. This advances the earlier three-mode integrable current saddle in the [programme ledger](../open-problems/quantum-lyapunov-programme.md); it does not evade that saddle's tag obstruction.

## 1. Fix the quantum system and flux before constructing trajectories

Use the torus (R/4πZ)³, normalized Haar measure dμ and units ħ=m=1. Plane waves have half-integer momenta. Restrict H=p²/2 to the span of the following **18 distinct** momenta (signs independent):

```latex
\begin{aligned}
\mathcal P={}&
 \{\pm e_x\pm e_y/2\}
 \cup\{\pm e_y\pm e_x/2\}\\
 &{}\cup\{\pm e_y\pm(e_x+e_z)/2\}\\
 &{}\cup\{\pm e_y\pm(e_x-e_z)/2\}
 \cup\{e_z,0\}.
\end{aligned}
```

This is an exactly invariant subspace of the kinetic Hamiltonian, not a truncated approximation to its evolution. Fix the compressed position POVM and the usual kinetic flux:

```latex
\begin{aligned}
\langle r|p\rangle&=e^{ip\cdot r},&
 E(r)&=|r\rangle\langle r|,\\
\int E(r)\,d\mu(r)&=I,&
 n(r)&=\operatorname{Tr}(\rho E(r)),\\
j_i(r)&=\tfrac12\operatorname{Tr}
       \bigl(\rho[p_iE(r)+E(r)p_i]\bigr),&
 v(r)&=j(r)/n(r).
\end{aligned}
```

The flux is a specified Hermitian observable density, not a positive current effect. Its smeared values and the position probabilities can be read out on separate copies. Since the Fourier subspace is invariant under p, this is exactly the usual free Schrödinger current of its wavefunctions. Merely solving the continuity equation would not fix a current: adding an arbitrary divergence-free field could manufacture chaos and is not allowed here.

## 2. Stationary interference blocks and positive mixture

For q≠0 integral, a half-integral and a·q=0, define

```latex
\begin{aligned}
\psi_c(r)&=\sqrt2\,e^{ia\cdot r}
                  \cos\bigl((q\cdot r+\phi)/2\bigr),\\
\psi_s(r)&=\sqrt2\,e^{-ia\cdot r}
                  \sin\bigl((q\cdot r+\phi)/2\bigr),\\
\rho_{q,a,\phi}
 &=\tfrac12\bigl(|\psi_c\rangle\langle\psi_c|
                 +|\psi_s\rangle\langle\psi_s|\bigr).
\end{aligned}
```

Both vectors have norm one. All four Fourier momenta have the common energy (|a|²+|q|²/4)/2, so the block is stationary. Direct differentiation gives

```latex
n_{q,a,\phi}=1,\qquad
j_{q,a,\phi}=a\cos(q\cdot r+\phi).
```

The real envelope derivative contributes no imaginary current; the two carrier currents are 2a cos² and −2a sin² before mixture weighting. Take the four blocks

| Block | q | a | φ | Weight |
|---|---|---|---|---|
| 1 | e_y | e_x | π/2 | c |
| 2 | e_x | e_y | −π/2 | c |
| 3 | e_x+e_z | e_y | −sgn(ε)π/2 | c abs(ε)/2 |
| 4 | e_x−e_z | e_y | −sgn(ε)π/2 | c abs(ε)/2 |

Add the plane-wave projector at e_z with weight c and at 0 with weight 1−c(3+|ε|). For 0<c≤1/(3+|ε|) the weights are nonnegative and sum to one. Each summand commutes with the same H. Thus the resulting density matrix is positive, normalized and exactly stationary, with

```latex
\begin{aligned}
n&=1,\qquad [H,\rho]=0,\\
v=j&=c\bigl(-\sin y,\,
        \sin x(1+\varepsilon\cos z),\,1\bigr).
\end{aligned}
```

In the rest of this note fix c=1/4 and |ε|<1. The Hilbert space, H, flux and c do not depend on ε; only the prepared stationary mixture changes. The field is smooth, divergence-free and has no zeros because its third component is c. Ordinary, rather than normalized, volume divides both density and current by the same volume and leaves v unchanged.

The energy values on the entire 18-dimensional space are 0, 1/2, 5/8 and 3/4. Hence, for **every** preparation in this space,

```latex
U(16\pi)=e^{-16\pi iH}=I.
```

## 3. A transverse horseshoe, not just a saddle

Since dot z=c, use the spatial coordinate z as a clock. This introduces no time-dependent quantum controller. On the 2π quotient of the transverse coordinates the equations are Hamiltonian:

```latex
\begin{aligned}
h(x,y,z)&=\cos x+\cos y
             +\varepsilon\cos x\cos z,\\
\frac{dx}{dz}&=\partial_y h=-\sin y,\\
\frac{dy}{dz}&=-\partial_x h
                  =(1+\varepsilon\cos z)\sin x.
\end{aligned}
```

Their transverse variation is precisely the Hamiltonian/Hessian golden braid, with fixed area form dx∧dy. At ε=0, A=(0,π) and B=(π,0) are hyperbolic equilibria. Two opposite separatrices are

```latex
\begin{aligned}
B\longrightarrow A:\quad
x_-(s)&=2\arctan e^{-s},&
y_-(s)&=\pi-x_-(s),\\
A\longrightarrow B:\quad
x_+(s)&=2\arctan e^{s},&
y_+(s)&=x_+(s)-\pi .
\end{aligned}
```

Endpoints are interpreted modulo 2π here. Write h=h₀+εh₁ and use {f,g}=f_x g_y−f_y g_x. The Melnikov calculation is

```latex
\begin{aligned}
\{h_0,h_1\}&=-\sin x\sin y\cos z,\\
M_-(z_0)&=-K\cos z_0,\qquad
M_+(z_0)=K\cos z_0,\\
K&=\int_{\mathbb R}\operatorname{sech}^2s
                      \cos s\,ds\\
 &=\frac{\pi}{\sinh(\pi/2)}>0 .
\end{aligned}
```

The sine integral vanishes by parity. The cosine transform follows, for example, by u=exp(2s) and the beta integral. Both splitting functions have simple zeros.

**Quantifiers and hypotheses.** The z-period map Pε on the 2π torus is smooth and area preserving. A and B persist exactly for ε≠0; their unperturbed monodromy multipliers are exp(±2π), so hyperbolicity persists for sufficiently small |ε|. The heteroclinics approach their endpoints exponentially and are regular energy levels away from them. Thus the standard splitting expansion εM+O(ε²), in C¹ on transverse sections, applies. Simple zeros yield a transverse cycle in both directions for **every 0<|ε|<ε₀** for some ε₀>0. The threshold is not computed; this is a small-parameter existence argument, also subject to |ε|<1 for the stated mixture.

The inclination lemma turns the two-direction transverse cycle into transverse homoclinic intersections. Smale–Birkhoff then gives a two-symbol horseshoe for an iterate Pε^m and h_top(Pε)≥log(2)/m>0. A single saddle, or a single one-way heteroclinic connection, would not suffice.

**Physical cover.** The quantum system lives on the 4π torus. Its return map after z advances 4π is a finite-cover lift of Pε², not Pε itself. The full preimage of a compact hyperbolic invariant set remains hyperbolic, and the finite extension preserves positive entropy; a horseshoe exists after an iterate. A particular lifted separatrix need not join the same chosen saddle copies in both directions. One must use the finite-cover argument, rather than silently identify those endpoints. Periodic quotient orbits close upstairs after finitely many repeats.

For c=1/4, the physical return time is T=4π/c=16π. On hyperbolic periodic orbits the autonomous parcel flow has one positive and one negative transverse Lyapunov exponent and a neutral flow exponent. The same sign structure holds at regular points for invariant probability measures supported on the suspended hyperbolic set; the transverse rates pair because the return map preserves area. Their numerical values are not determined here. This establishes neither chaos for typical uniform/Born-volume initial points nor an entropy identity for that measure; the horseshoe can have zero volume.

## 4. Controls and the physical-tag obstruction

- At ε=0 the transverse Hamiltonian is autonomous and integrable.
- Momentum dephasing removes the block coherences but preserves all momentum populations, energies and uniform position density. Its current is only c e_z; the parcel flow is then a rigid translation with zero exponents.
- The nontrivial flow therefore comes from stationary, energy-degenerate interference. The free Hamiltonian remains integrable, so this current criterion does **not** diagnose Hamiltonian chaos generally.

Let Φ_t be the material flow. Consider any proposed differentiable encoding by preparations σ_r and fixed readout f that satisfies

```latex
f(U_t\sigma_rU_t^\dagger)=g(\Phi_t r),
\qquad g(r)=f(\sigma_r).
```

Choose a hyperbolic periodic parcel orbit closing after mT, with T=16π. Since U(mT)=I, differentiating the proposed identity at its initial point gives

```latex
Dg_r\,D\Phi_{mT}(r)=Dg_r.
```

For each stable or unstable eigenvector w with multiplier μ≠1, this forces (μ−1)Dg_r w=0. Thus Dg annihilates **both hyperbolic transverse directions**. No such tag can locally resolve those directions to first order while reproducing the parcel motion. The neutral flow direction is not excluded by this argument. The obstruction concerns this exact preparation/readout transport identity, not every possible added hidden variable or measurement intervention.

The density and flux are standard quantum data. Their material paths are auxiliary classical trajectories; orthodox quantum mechanics does not automatically identify them as particle worldlines. A Bohmian or density-matrix guidance interpretation adds physical assumptions, and the current of a mixture is not generally each ensemble member's guidance field.

## 5. Sources, status and checkpoint

- Cesa–Martin–Struyve, *Chaotic Bohmian trajectories for stationary states*, J. Phys. A **49**, 395301 (2016), DOI [10.1088/1751-8113/49/39/395301](https://doi.org/10.1088/1751-8113/49/39/395301). [Primary text](https://arxiv.org/html/1603.01387v2), §§1 and 2.1, Eqs. (1)–(2), distinguishes guidance trajectories from quantum-state evolution; §2.3 discusses constants of motion; §4.1, Eqs. (30)–(32), treats stationary-state three-dimensional examples with numerical chaos evidence. Local PDF: `../../papers/cesa-martin-struyve-stationary-bohmian-chaos-2016.pdf`. This is precedent, not proof of the present mixed, uniform-density, 18-dimensional construction. Do not infer ergodicity from chaos.
- Battelli–Fečkan, *From transverse heteroclinic cycles to transverse homoclinic orbits*, Mathematica Slovaca **55** (2005), 295–305, printed p. 298 (PDF p. 5), immediately after Theorem 1, recalls the general transverse-cycle implication via the inclination lemma. [Source](https://dml.cz/handle/10338.dmlcz/133114); local PDF: `../../papers/battelli-feckan-heteroclinic-homoclinic-2005.pdf`. Their specialized Theorem 1 is not applied verbatim.
- The explicit Fourier mixture, cover, Melnikov formulas and recurrence obstruction were checked algebraically. The full stable-manifold splitting remainder and a quantitative ε₀ were not separately developed; retain [Candidate proof] for the full horseshoe result. No numerical results, minimal-dimension claim or literature novelty claim.

**Objective:** obtain genuine classical stretching and folding from an autonomous, exact, fixed finite-dimensional quantum source.

**Result:** an explicit stationary uniform-density current supports the analytical horseshoe construction above; the transverse Hamiltonian braid belongs to its material flow.

**Decisive evidence:** positive 18-mode mixture; specified kinetic flux; two simple-zero Melnikov functions; finite-cover check; exact revival at the physical section return time.

**Blocker:** parcel displacement is not a locally resolving physical preparation tangent. The revival gives a concrete obstruction, so adding chaos has not repaired the earlier saddle's interpretational gap.

**Next discriminating step:** a genuinely different candidate must specify an independently variable physical tag and test its transport against revival. Alternatively, completing the analytic splitting estimates strengthens this auxiliary classical result only; it does not solve the original quantum-exponent problem. Stop this construction here rather than relabel its material exponents as quantum preparation exponents.
