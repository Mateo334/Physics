# Classical chaos reconstructed from quantum velocities

Updated 2026-11-26. Status: [Candidate proof] for the driven horseshoe construction; [Reviewed proof] for the projection-strain identity and explicit spin algebra below. The latter were derived and checked directly, including an independent audit. No numerical experiment or novelty claim.

## Scope and what changes

The user asks for a classical-first construction of Lyapunov dynamics for a closed fixed finite-dimensional quantum system, and explicitly permits investigating classical objects gathered from quantum evolution. This note realizes **classical chaos in a reconstructed field**, not positive asymptotic exponents of the exact quantum state or its final-readout tangent. It advances the earlier integrable saddle to a transverse heteroclinic cycle and locates precisely where projection produces stretching.

Use one fixed spin j in {1,3/2,2,...}, dimension 2j+1, and units ħ=1. All readouts are final measurements on separate copies. The Hamiltonian is prescribed and time periodic: the spin evolves unitarily without a bath, but is **externally driven**, not an autonomous energetically isolated system. No claim is made that a finite quantum clock implements this drive indefinitely.

## 1. An exactly measurable field, not an exact reduced flow

Let |n⟩ denote spin-coherent preparations labelled by n on the unit sphere. At each n and forcing phase, the instantaneous exact mean-spin velocity defines F:

```latex
\begin{aligned}
H_j(t)
 &=\frac{\kappa(J_xJ_y+J_yJ_x)}{2j-1}
   +\varepsilon J_z\cos(\omega t),\\
h(t,n)&=\frac{\langle n|H_j(t)|n\rangle}{j},\\
F_a(t,n)&=\frac{i}{j}
 \langle n|[H_j(t),J_a]|n\rangle .
\end{aligned}
```

Here κ,ω>0 are fixed and ε is a small real amplitude. Brackets on classical coordinates mean {n_a,n_b}=ε_abc n_c and dot f={f,h}. Coherent-state rotation covariance gives F_a={n_a,h}. The symmetrized second moment verifies the normalization without a large-spin approximation:

```latex
\begin{aligned}
\frac12\langle J_aJ_b+J_bJ_a\rangle_n
 &=j^2n_an_b+\frac j2(\delta_{ab}-n_an_b),\\
h(t,n)&=\kappa n_xn_y
       +\varepsilon n_z\cos(\omega t).
\end{aligned}
```

Thus the reconstructed classical base and its derivative are

```latex
\begin{aligned}
\dot x&=\kappa xz-\varepsilon y\cos(\omega t),\\
\dot y&=-\kappa yz+\varepsilon x\cos(\omega t),\\
\dot z&=\kappa(y^2-x^2),\\
\dot\xi&=D_nF(t,n(t))\xi,\qquad n\cdot\xi=0 .
\end{aligned}
```

These preserve the sphere and its symplectic area. In a Darboux chart the equations have the requested Hamiltonian/Hessian golden-braid form. Operationally F is obtained from short-time velocity measurements on coherent inputs; integrating it evaluates the field on a fresh coherent input at every classical location. The state actually evolved for a long time need not be coherent. No resetting or measurements are inserted into the stipulated quantum unitary: they enter only the interpretation of the *reconstructed* classical law.

This is a concrete coherent-state variational construction, not a new general mechanism. The existing [geometric source note](../papers/quantum-geometric-mechanics-sources.md), Hackl et al. printed pp. 26–28 and 35–37, distinguishes projected Hamiltonian dynamics from exact Killing dynamics.

## 2. Stretching and folding: an analytical horseshoe

For ε=0 the north and south poles N,S are hyperbolic saddles. Two separatrices, verified by substitution, connect them in opposite directions:

```latex
\begin{aligned}
\gamma_x(t)&=(\operatorname{sech}(\kappa t),0,
                         -\tanh(\kappa t)),\\
\gamma_y(t)&=(0,\operatorname{sech}(\kappa t),
                          \tanh(\kappa t)).
\end{aligned}
```

Changing the sign of the nonzero transverse coordinate gives the other two branches. Write h=h₀+εh₁. The signed first-order energy splitting is determined by

```latex
\begin{aligned}
\{h_0,h_1\}
 &=\kappa(x^2-y^2)\cos(\omega t),\\
M_x(t_0)
 &=\kappa\int_{\mathbb R}
   \operatorname{sech}^2(\kappa t)
   \cos(\omega(t+t_0))\,dt,\\
M_y(t_0)&=-M_x(t_0),\\
M_x(t_0)&=A\cos(\omega t_0),\\
A&=\frac{\pi\omega}
          {\kappa\sinh(\pi\omega/(2\kappa))}>0 .
\end{aligned}
```

To check the integral, set u=exp(2κt), a=ω/(2κ). Its complex Fourier transform is (2/κ)B(1+ia,1−ia)=(πω/κ²)/sinh(πω/(2κ)). The sine integral vanishes by parity. Every zero of M_x and M_y is simple; reversing the sign convention for splitting reverses both formulas but not this conclusion.

**Theorem hypotheses and quantifiers.** For fixed κ,ω>0, let T=2π/ω and Pε be the time-T map at a fixed forcing phase. It is a smooth area-preserving diffeomorphism on the compact sphere. Both poles remain exact stationary solutions. At ε=0 their multipliers are exp(±κT), and continuity of monodromy matrices preserves hyperbolicity for sufficiently small |ε|. Do not infer Floquet stability from instantaneous eigenvalues. The separatrices approach their endpoints exponentially and are regular level curves away from the poles, so the Melnikov integral and its phase derivative converge absolutely.

The stable/unstable splitting on transverse sections has the usual C¹ expansion εM+O(ε²). Smooth dependence of the local stable/unstable manifolds and their exponentially convergent tails gives this expansion; simple zeros persist by the implicit-function theorem. Hence for some ε₀(κ,ω)>0, every 0<|ε|<ε₀ gives both

```latex
\begin{aligned}
W^u(N;P_\varepsilon)
 &\pitchfork W^s(S;P_\varepsilon)\ne\varnothing,\\
W^u(S;P_\varepsilon)
 &\pitchfork W^s(N;P_\varepsilon)\ne\varnothing .
\end{aligned}
```

The full cycle is important: a single heteroclinic connection is insufficient. The inclination lemma turns this transverse cycle into a transverse homoclinic intersection; the Smale–Birkhoff theorem gives a compact hyperbolic set Λ and an integer m≥1 for which Pε^m restricted to Λ is conjugate to the full two-sided shift on two symbols. Therefore h_top(Pε)≥log(2)/m>0. The existence argument supplies no numerical ε₀, no uniform high-frequency threshold, and no explicit m.

On the horseshoe, stable contraction and unstable expansion are uniform. At Oseledets-regular points the two exponents of the area-preserving map are paired and nonzero; such points have full measure for any specified invariant probability measure on that set. An invariant measure with positive metric entropy exists. Individual Lyapunov limits need not exist at every point. There is **no claim of positive exponents for typical spherical area**, nor a Pesin equality for that area measure. Entropy per physical time for the classical suspension is at least log(2)/(mT); the suspension has an additional neutral flow direction.

**Sources and overlap.** The transverse-cycle-to-homoclinic implication is explicitly recalled by Battelli–Fečkan, *From transverse heteroclinic cycles to transverse homoclinic orbits*, Mathematica Slovaca 55 (2005), printed p. 298 (PDF p. 5), immediately after Theorem 1; they identify the inclination/λ-lemma argument. Local PDF: `../../papers/battelli-feckan-heteroclinic-homoclinic-2005.pdf`; [source](https://dml.cz/handle/10338.dmlcz/133114). Their specific Theorem 1 concerns a different family; it is the recalled general diffeomorphism statement, not that theorem verbatim, which is used here. Standard Melnikov and Smale–Birkhoff theorems supply the other steps; the full analytic stable-manifold remainder proof is not reproduced.

Serpico et al., *Heteroclinic tangle phenomena in nanomagnets subject to time-harmonic excitations*, J. Appl. Phys. 117, 17B719 (2015), DOI 10.1063/1.4914530, is a close classical precedent: time-harmonic forcing of quadratic spin energy and Melnikov splitting. Search-indexed full-text excerpts identify Eqs. (10)–(16); the original PDF download was blocked (HTTP 403), so those equation renderings have not been independently checked and are not used as proof. Do not claim novelty for periodically driven classical-spin chaos.

## 3. Exactly where the reconstructed stretching comes from

Let M be a fixed coherent/variational submanifold of projective Hilbert space with its induced Fubini–Study metric g_M. Decompose the ambient quantum Killing field orthogonally as X_t=Y_t+R_t, where Y_t is tangent to M and R_t normal. For a Kähler coherent submanifold, Y_t is also the Hamiltonian field of the restricted energy with the induced symplectic form. Let II(u,v) be the normal component of the ambient covariant derivative of v along u.

The exact identity is

```latex
\begin{aligned}
(\mathcal L_{Y_t}g_M)(u,v)
 &=2g(R_t,\mathrm{II}(u,v)),\\
\frac{d}{dt}\log\|\xi_t\|_{g_M}
 &=\frac{g(R_t,\mathrm{II}(\xi_t,\xi_t))}
         {\|\xi_t\|_{g_M}^2}.
\end{aligned}
```

Proof: differentiating g(R,v)=0 gives g(∇_u R,v)=−g(R,II(u,v)). Substitute X=Y+R into the ambient Killing equation and use symmetry of II. For a variational tangent, ∇_t ξ=∇_ξ Y; differentiating its squared norm gives the second line. The metric and manifold must be fixed; time-dependent X_t is allowed. The identity itself only requires Riemannian geometry, not Kähler structure.

Thus classical projected stretching is exactly the contraction of **discarded normal quantum motion with curvature of the preparation manifold**. Its magnitude is bounded by ||R_t|| times the operator norm of II. Nonzero R does not guarantee stretching or chaos; this pairing can vanish or cancel over time. This is a precise relation, not an assertion that projection error alone measures quantum chaos.

## 4. Exact finite-dimensional tangent test

Set ε=0 and j=1. In the basis |+1⟩,|0⟩,|−1⟩, the north input evolves to cos(κt)|+1⟩+sin(κt)|−1⟩. A coherent input near north is |+1⟩+(x+iy)|0⟩/sqrt(2)+O(x²+y²). The |0⟩ component is unchanged. Consequently the exact mean-spin derivative with respect to initial x,y is

```latex
\begin{aligned}
B(t)&=
\begin{pmatrix}
\cos(\kappa t)+\sin(\kappa t)&0\\
0&\cos(\kappa t)-\sin(\kappa t)
\end{pmatrix},\\
\det B(t)&=\cos(2\kappa t),\\
\langle J_z\rangle_{N,t}&=\cos(2\kappa t),\\
D\phi_t(N)&=\operatorname{diag}
                    (e^{\kappa t},e^{-\kappa t}) .
\end{aligned}
```

B and the reconstructed derivative agree through first order, but their second derivatives at zero have opposite signs. At κt=π/4 a first-moment tangent direction is invisible and the base mean spin is zero; the actual quantum tangent has not disappeared. B is not the full projective tangent and need not preserve area. This unforced control already disproves identifying instantaneous field correspondence with exact finite-time tangent correspondence.

For general j and ε=0, the normal leakage at north is also explicit:

```latex
\begin{aligned}
H_j|j,j\rangle
 &=i\kappa\sqrt{\frac{j}{2j-1}}\,|j,j-2\rangle,\\
\|R(N)\|_{\rm FS}
 &=\kappa\sqrt{\frac{j}{2j-1}}
   \longrightarrow\frac{\kappa}{\sqrt2},\\
\frac{\langle J_z\rangle_{N,t}}{j}
 &=1-\frac{2\kappa^2t^2}{2j-1}+O_j(t^3).
\end{aligned}
```

Here the dimensionless Fubini–Study convention identifies horizontal-vector length with its Hilbert-space norm. The coherent complex tangent at north is spanned by |j,j−1⟩, so the displayed horizontal velocity is entirely normal. The shrinking mean-spin Taylor coefficient does not mean the discarded projective velocity is small. The remainder is for fixed j; no uniform-in-j, fixed-time convergence follows from this expansion.

## Checkpoint

- Objective: start from actual classical stretching/folding, retaining the exact closed finite-dimensional quantum system as the data source.
- Result: an explicit coherent-velocity field has a small-drive horseshoe by the analytical argument above. The golden braid and its positive/negative exponents belong to that reconstructed flow.
- Decisive checks: Melnikov splitting in both directions, exact finite-spin symbol normalization, projection-strain identity, and qutrit tangent mismatch. Independent audit agrees with the direct algebra; no computation substitutes for proof.
- Blocker: reconstruction is not a long-time exact quantum factor. Typical-area chaos, a quantitative smallness threshold, and a derivative-level quantum correspondence window have not been established here. Adding an ideal external drive also differs from an autonomous isolated finite system.
- Next discriminating step: any claimed quantum/classical connection must control the derivative error relative to both the expanding and contracting directions, or use an exact alternative transport object without silently resetting to the coherent manifold. The [programme ledger](../open-problems/quantum-lyapunov-programme.md) retains the fixed-system target.
