"""Checkpointed L=8 readout experiment using diagonal and five-effect factors."""
# Reading key: n = number of preparations (normally 100); d = sector dimension (70).
# m = number of detector outcomes (5 or 70). Shape (n,d) means one length-d row per state.
# Kets are stored as rows, not bras: psi @ U.T applies U to each ket without conjugating it.
# HS = Hilbert-Schmidt norm, sqrt(Tr(X†X)); np.linalg.norm on a single matrix gives this norm.
# Suggested order: dense_read -> run_diagonal's "if validate" loop -> optimized loops -> main.
import os  # Set numerical-library thread defaults before importing NumPy.
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")  # Avoid parallel overhead on small matrices unless overridden.
os.environ.setdefault("OMP_NUM_THREADS", "1")  # Same default for OpenMP-backed libraries.
import hashlib  # Fingerprint the exact source used by a run.
import json  # Serialize validation and summary records.
import platform  # Record the Python version.
import time  # Measure elapsed wall time.
import tempfile  # Allocate a fresh run directory without overwriting earlier results.
from pathlib import Path  # Locate the script and its output files.
import numpy as np  # Complex arrays, eigensolvers, contractions and random draws.
import scipy  # Record the SciPy version used with the sparse Hamiltonian builder.
from fermion_sparse_staged_20261204 import hamiltonian  # Open chain, fixed-N fermionic occupation basis.

RESULTS = Path(__file__).resolve().parents[1]/"results"  # Locate calculations/results from this file, not the editor's working directory.
SEED, BSEED, NS, ND, DT, STEPS = 20261205, 20261206, 100, 2, .2, 30  # Draw seed, bootstrap seed, n, draws, interval, intervals.
FAMILIES = ("projective", "coarse_projective", "wishart", "weak", "pinching")  # Four reconstructions and one dephasing map.
ALPHA, BETA = .3/70, .7  # Production rho weights; functions compute alpha locally for other d.
TOL = 1e-9  # Absolute threshold for completeness, positivity up to roundoff, and consistency checks.


def gaussian(rng, shape):  # Generate independent complex entries in any requested shape.
    return (rng.normal(size=shape)+1j*rng.normal(size=shape))/np.sqrt(2)  # Unit mean squared modulus.


def setup(d, ns, seed):  # Build matched initial states, tangent directions and detector draws.
    # Each row is one preparation: rho = .3 I/d + .7 |psi><psi|; z selects its perturbation direction.
    rng = np.random.default_rng(seed)  # One reproducible stream, shared across the following draws.
    psi = gaussian(rng, (ns, d))  # n random kets in the full particle-number sector.
    psi /= np.linalg.norm(psi, axis=1)[:, None]  # Divide each row by its own length: Haar unit kets.
    z = gaussian(rng, (ns, d))  # Independent trial ket for each tangent.
    z -= np.sum(psi.conj()*z, axis=1)[:, None]*psi  # Subtract |psi><psi|z> separately in each row.
    z /= np.linalg.norm(z, axis=1)[:, None]  # Unit z orthogonal to psi; together they specify X0 below.
    detectors = []  # Each entry will hold one basis and five Wishart effects.
    # Draw detectors once so every state, time step and Hamiltonian sees the same measurement.
    for _ in range(ND):  # Two independent detector draws, not a new detector at every time step.
        q, r = np.linalg.qr(gaussian(rng, (d, d)))  # d x d unitary basis Q and triangular factor R.
        q *= (np.diag(r)/np.abs(np.diag(r))).conj()  # Rephase each column; its rank-one projector is unchanged.
        raw = gaussian(rng, (5, d, d))  # Five independent d x d Gaussian matrices G_a.
        w = raw@raw.conj().transpose(0, 2, 1)  # W_a = G_a G_a†, shape (5,d,d); positive almost surely.
        ev, v = np.linalg.eigh(w.sum(axis=0))  # Eigenvalues (d,) and eigenvectors (d,d) of S = sum_a W_a.
        ir = (v/np.sqrt(ev))@v.conj().T  # S^(-1/2), obtained by scaling the eigenvector columns.
        detectors.append((q, ir@w@ir))  # E_a = S^(-1/2) W_a S^(-1/2); sum of these five effects is I.
    return psi, z, detectors  # Two (n,d) arrays and the fixed list of detectors.


def effects_for(family, q, wish):  # Return an (m,d,d) stack; in this function p denotes projectors, not probabilities.
    d = len(q)  # Number of rows of the square basis matrix.
    p = np.einsum("ia,ja->aij", q, q.conj())  # P_a[i,j] = Q[i,a] conj(Q[j,a]), one matrix per column.
    if family == "projective" or family == "pinching":  # Same detector, different maps on tangents.
        return p  # d projectors of rank one, shape (d,d,d).
    if family == "coarse_projective":  # Group consecutive columns of Q, not spatial sites.
        return p.reshape(5, d//5, d, d).sum(axis=1)  # Five rank-d/5 projectors; rank 14 in production.
    if family == "weak":  # Depolarized measurement with the same d outcomes.
        return .8*np.eye(d)[None]/d+.2*p  # E_a = 0.8 I/d + 0.2 P_a, shape (d,d,d).
    return wish  # Remaining configured family: precomputed noncommuting (5,d,d) effects.


def diagonal_b(family, x, p, d):  # x,p are detector-basis diagonals of X,rho (n,d). Return diag(B), B=sum_a (delta p_a/p_a) E_a.
    if family == "projective":  # Here each diagonal entry is already one outcome.
        return x/p  # (n,d) ratios; division is elementwise.
    if family == "coarse_projective":  # All basis vectors in one block receive the same weight.
        groups = d//5  # Number of fine outcomes in each of five blocks.
        return np.repeat(x.reshape(-1, 5, groups).sum(axis=2) /  # Numerators (n,5): sum tangent entries within blocks.
                         p.reshape(-1, 5, groups).sum(axis=2), groups, axis=1)  # Divide by block probabilities and expand to (n,d).
    if family == "weak":  # Both measuring and rebuilding B use the noisy effects.
        probs = .8/d+.2*p  # Weak outcome probabilities (n,d), using Tr(rho)=1.
        coeff = (.8*x.sum(axis=1)[:, None]/d+.2*x)/probs  # Tr(E_a X)/Tr(E_a rho), retaining the trace term.
        return .8*coeff.sum(axis=1)[:, None]/d+.2*coeff  # Diagonal of the weighted sum of weak effects, (n,d).
    raise ValueError(family)  # Pinching and Wishart use different algebra; do not silently treat either as diagonal reconstruction.


def diag_norm(b, s, alpha, beta):  # b=diag(B), s_i=|<i|psi>|², both (n,d); compute ||sqrt(rho) B sqrt(rho)||_HS.
    return np.sqrt(np.maximum(0, alpha**2*np.sum(b*b, axis=1)  # alpha² Tr(B²); clamp the final squared norm against roundoff.
        + 2*alpha*beta*np.sum(b*b*s, axis=1)  # Cross term 2 alpha beta <psi|B²|psi>.
        + beta**2*np.sum(b*s, axis=1)**2))  # beta² <psi|B|psi>²; result is n norms, not one norm of the batch.


def physical_dx(q, psi, z):  # Return the diagonal of the uninterrupted unitary-orbit tangent in basis Q.
    a = psi@q.conj()  # a[s,i]=<q_i|psi_s>, shape (n,d).
    b = z@q.conj()  # b[s,i]=<q_i|z_s>, shape (n,d).
    return np.sqrt(2)*np.imag(a.conj()*b)  # Real (n,d): <q_i|X_s|q_i> for the X0 convention in run_diagonal.


def dense_read(e, psi, x, family):  # Literal one-state reference: effects (m,d,d), ket (d,), tangent (d,d).
    # x is the tangent after unitary evolution; dx[a] is its change to outcome probability a.
    d = len(psi)  # Hilbert-space dimension, not number of outcomes.
    alpha = .3/d  # Smallest eigenvalue of the full-rank reference state.
    rho = alpha*np.eye(d)+.7*np.outer(psi, psi.conj())  # d x d density matrix at this time.
    root = np.sqrt(alpha)*np.eye(d)+(np.sqrt(alpha+.7)-np.sqrt(alpha))*np.outer(psi, psi.conj())  # Positive square root via rho's two eigenvalues.
    dx = np.einsum("aij,ji->a", e, x).real  # dx[a]=Tr(E_a X), real vector (m,); Hermiticity makes the imaginary part roundoff.
    if family == "pinching":  # Here E_a are rank-one projectors.
        # Rank-one pinching keeps the diagonal in the measurement basis, not the reconstructed tangent.
        return np.einsum("a,aij->ij", dx, e)  # Sum_a dx[a] P_a, a d x d tangent diagonal in Q.
    p = np.einsum("aij,ji->a", e, rho).real  # p[a]=Tr(E_a rho), real positive vector (m,).
    return root@np.einsum("a,aij->ij", dx/p, e)@root  # d x d reconstruction R_rho(X); no normalization yet.


def run_diagonal(family, q, u, psi0, z0, steps, validate=False, feedback_only=False):  # Q and U are d x d; detector effects share Q's basis.
    # One tangent per state: this measures directional finite-time growth, not a maximization over tangents.
    ns, d = psi0.shape  # One row per preparation, one column per occupation-basis ket.
    alpha, beta = .3/d, .7  # rho = alpha I + beta |psi><psi|.
    a, b = np.sqrt(alpha), np.sqrt(alpha+beta)-np.sqrt(alpha)  # sqrt(rho) = a I + b |psi><psi|.
    m = q.conj().T@u@q  # Here m is a matrix: the one-step unitary written in the detector basis (d,d).
    psi, z = psi0.copy(), z0.copy()  # Independent working copies so every model starts from identical kets.
    ap = psi@q.conj()  # Detector amplitudes <q_i|psi>, (n,d).
    s = np.abs(ap)**2  # Pure-component probabilities (n,d).
    p = alpha+beta*s  # Mixed-state fine probabilities diag(Q† rho Q), (n,d).
    dx0 = physical_dx(q, psi, z)  # Initial fine-outcome changes (n,d), before any feedback.
    # Use the visible size at t=0 as the reference for both scalar and feedback rates.
    if family == "pinching":  # Visible tangent is diagonal in Q.
        initial = np.linalg.norm(dx0, axis=1)  # Its HS norm equals the Euclidean norm of its diagonal, (n,).
    else:  # Reconstructed tangent generally is not diagonal even if its effects are.
        initial = diag_norm(diagonal_b(family, dx0, p, d), s, alpha, beta)  # n initial reconstructed HS norms.
    assert np.min(initial) > 1e-14  # A blind initial direction would make the chosen reference normalization undefined.
    logs = np.zeros(ns)  # Per-state sum of feedback log gains, initially log(1).
    coeff = None  # No reconstructed tangent until the first readout; then weights (n,d).
    extra = np.zeros(ns)  # Per-state coefficient for the pinching trace correction; zero in exact arithmetic.
    error, repair, trace = 0., 0., 0.  # Running worst dense discrepancy, relative trace correction and residual trace.
    if validate:  # In validation mode also propagate a literal d x d tangent for the first state.
        e = effects_for(family, q, None)  # Dense stack (m,d,d); Wishart effects not needed here.
        x0 = (-1j/np.sqrt(2))*(z0[0, :, None]*psi0[0, None, :].conj()  # First outer product |z><psi|, (d,d).
              -psi0[0, :, None]*z0[0, None, :].conj())  # Subtract its adjoint: with -i/sqrt(2), Hermitian, traceless and unit HS norm.
        if np.linalg.norm(np.diag(q.conj().T@x0@q).real-dx0[0]) > 1e-9:  # Compare dense and factored tangent sign conventions.
            x0 = -x0  # Flip the entire direction if needed; norms are unchanged.
        xf = x0/initial[0]  # First input has unit *readout* norm; its physical HS norm need not be one.
        dense_log = 0.  # Independent dense reference log sum.
    for k in range(steps):  # One Benettin update per time interval DT.
        old_ap = ap  # Retain previous detector amplitudes for the transition.
        psi = psi@u.T  # Advance the reference kets; feedback never changes rho.
        z = z@u.T  # Advance the untouched tangent partner for the scalar comparator.
        ap = psi@q.conj()  # Current detector amplitudes (n,d).
        s = np.abs(ap)**2  # Current pure probabilities (n,d).
        p = alpha+beta*s  # Current mixed probabilities (n,d).
        if k == 0:  # No feedback output exists yet: both protocols start along the same physical tangent.
            dx = physical_dx(q, psi, z)/initial[:, None]  # First evolved fine-outcome changes, relative to initial visibility.
        elif family == "pinching":  # Subsequent input is the previous normalized pinching output.
            # A diagonal tangent mixes under U with weights |<i|U|j>|^2 in the detector basis.
            dx = coeff@(np.abs(m)**2).T + extra[:, None]*p  # (n,d) new diagonals; extra*p is the implemented roundoff term.
        else:  # Previous input was a reconstructed tangent sqrt(rho_old) B_old sqrt(rho_old).
            transition = a*m[None]+b*ap[:, :, None]*old_ap[:, None, :].conj()  # Q† U sqrt(rho_old) Q for each state, (n,d,d).
            # Propagate the previous reconstructed tangent using its detector coefficients, not a dense matrix.
            dx = np.einsum("sij,sj->si", np.abs(transition)**2, coeff, optimize=True)  # diag(transition B_old transition†), (n,d).
        if family == "pinching":  # Turn the just-measured diagonal into the next feedback input.
            tr = dx.sum(axis=1)  # Trace per state (n,), theoretically zero.
            # Remove roundoff trace by subtracting tr*rho; coeff and extra store the result after normalization.
            newc = dx-alpha*tr[:, None]  # Subtract the identity part of tr*rho from the diagonal (n,d).
            newextra = -beta*tr  # Coefficient of the pure-projector correction in that decomposition (n,).
            gain = np.sqrt(np.maximum(0, np.sum(newc**2, axis=1)  # Squared size of the diagonal part.
                    +2*newextra*np.sum(newc*p, axis=1)  # Implemented cross term uses diag(rho), not diag(|psi><psi|).
                    +newextra**2*(alpha**2*d+2*alpha*beta+beta**2)))  # Uses Tr(rho²); both extra terms vanish for an exactly traceless input.
            repair = max(repair, float(np.max(np.abs(tr)*np.sqrt(alpha**2*d+2*alpha*beta+beta**2)/gain)))  # Largest relative size of tr*rho removed.
            coeff, extra = newc/gain[:, None], newextra/gain  # Keep normalized coefficients, rather than n dense matrices.
            trace = max(trace, float(np.max(np.abs(coeff.sum(axis=1)+extra))))  # Largest residual trace across states and steps.
        else:  # Projective, coarse or weak reconstruction.
            newc = diagonal_b(family, dx, p, d)  # diag(B_new) from the current outcome changes, (n,d).
            tr = np.sum(newc*p, axis=1)  # Tr(sqrt(rho) B_new sqrt(rho)) = Tr(B_new rho), (n,).
            newc -= tr[:, None]  # B_new -= tr*I implies reconstructed tangent -= tr*rho.
            gain = diag_norm(newc, s, alpha, beta)  # One HS stretch factor per state before renormalization.
            repair = max(repair, float(np.max(np.abs(tr)*np.sqrt(alpha**2*d+2*alpha*beta+beta**2)/gain)))  # Monitor relative size of trace repair.
            coeff = newc/gain[:, None]  # Rescale reconstructed tangents to unit HS size without materializing them.
            trace = max(trace, float(np.max(np.abs(np.sum(coeff*p, axis=1)))))  # Check normalized tangents remain traceless.
        assert np.isfinite(gain).all() and gain.min() > 1e-14  # Stop rather than log a zero, under-resolved or nonfinite stretch.
        # Benettin feedback: the next step starts at unit HS norm, so log(gain) records the stretch removed here.
        logs += np.log(gain)  # Each entry accumulates log of its own product of step gains.
        if validate:  # Check the factorized update against dense matrix arithmetic for state zero.
            # Read this block first: it repeats the optimized feedback step literally for one state.
            rho = alpha*np.eye(d)+beta*np.outer(psi[0], psi[0].conj())  # Current d x d reference state.
            y = dense_read(e, psi[0], u@xf@u.conj().T, family)  # Unitarily advance X, then read/reconstruct it using current rho.
            y = (y+y.conj().T)/2  # Keep the Hermitian part (roundoff cleanup).
            y -= np.trace(y).real*rho  # Subtract any residual trace times a trace-one state.
            gn = np.linalg.norm(y)  # HS norm of the d x d output: this step's gain.
            dense_log += np.log(gn)  # Save the removed gain before resetting the length.
            xf = y/gn  # This new direction, not just a scalar multiple of the old direction, is fed back.
            error = max(error, abs(dense_log-logs[0]))  # Worst absolute dense/optimized log difference so far.
    if feedback_only:  # Production Petz run: only return the accumulated feedback rate.
        return logs/(steps*DT), initial, dict(dense_log_error=error, repair=repair, trace=trace, min_gain=float(gain.min()))
    # Scalar-only rescaling never replaces the tangent: intermediate norm ratios cancel, leaving final/initial.
    dx = physical_dx(q, psi, z)  # Endpoint changes from evolved psi,z, ignoring feedback weights.
    final = np.linalg.norm(dx, axis=1) if family == "pinching" else diag_norm(diagonal_b(family, dx, p, d), s, alpha, beta)  # Visible endpoint sizes (n,).
    if validate:  # Independent endpoint check with a single total-time propagator.
        ut = np.linalg.matrix_power(u, steps)  # U^steps, shape (d,d).
        exact = np.linalg.norm(dense_read(e, psi[0], ut@x0@ut.conj().T, family))  # Dense endpoint HS norm for state zero.
        error = max(error, abs(np.log(exact/final[0])))  # Include endpoint log discrepancy in validation metric.
    return np.column_stack((np.log(final/initial), logs))/(steps*DT), initial, dict(dense_log_error=error, repair=repair, trace=trace, min_gain=float(gain.min()))  # (n,2): scalar then feedback per unit time; initial sizes and diagnostics (min_gain is last-step only).


def run_wish(e, u, psi0, z0, steps, validate=False):  # e=(5,d,d); use the five effect weights, not d diagonal coefficients.
    # Same two rates as above, but the five Wishart effects need not share a diagonal basis.
    ns, d = psi0.shape  # Batch size and particle-sector dimension.
    alpha, beta = .3/d, .7  # Mixed-state identity and pure-projector weights.
    a, b = np.sqrt(alpha), np.sqrt(alpha+beta)-np.sqrt(alpha)  # Corresponding square-root weights.
    f = u@e@u.conj().T  # F_b = U E_b U† (5,d,d): propagated old reconstruction factors, NOT a rotating detector.
    base = np.einsum("aij,bji->ab", e, f).real  # Fixed overlaps Tr(E_a F_b), (5,5).
    traces = np.trace(e, axis1=1, axis2=2).real  # Tr(E_a) for each of five effects; not assumed equal.
    def values(psi, z):  # Current kets (n,d) -> effect-action vectors, probabilities and physical tangent readouts.
        ep = np.einsum("aij,sj->sai", e, psi, optimize=True)  # E_a |psi_s>, shape (n,5,d).
        prob = alpha*traces+beta*np.einsum("si,sai->sa", psi.conj(), ep).real  # Tr(E_a rho_s), (n,5).
        dx = np.sqrt(2)*np.einsum("si,sai->sa", z.conj(), ep).imag  # sqrt(2) Im<z|E_a|psi>, (n,5); opposite sign to physical_dx, same norms.
        return ep, prob, dx  # No measurement update to the reference state.
    def norm(c, psi, ep):  # HS sizes of sqrt(rho) B sqrt(rho), with B=sum_a c_a E_a and c of shape (n,5).
        mat = np.einsum("sa,aij->sij", c, e, optimize=True)  # Form B for each state, (n,d,d).
        bpsi = np.einsum("sa,sai->si", c, ep, optimize=True)  # B|psi> for each state, (n,d).
        return np.sqrt(np.maximum(0, alpha**2*np.sum(np.abs(mat)**2, axis=(1, 2))  # Identity part alpha² ||B||_HS².
            +2*alpha*beta*np.sum(np.abs(bpsi)**2, axis=1)  # Cross term 2 alpha beta ||B|psi>||².
            +beta**2*np.sum(psi.conj()*bpsi, axis=1).real**2))  # Pure term beta² <psi|B|psi>²; return n square roots.
    psi, z = psi0.copy(), z0.copy()  # Preserve matched starting kets for the other models.
    ep, p, dx = values(psi, z)  # Initial effect actions (n,5,d) and signal arrays (n,5).
    initial = norm(dx/p, psi, ep)  # HS size of each initial reconstruction, (n,).
    assert initial.min() > 1e-14  # Reject invisible/under-resolved starting directions.
    logs = np.zeros(ns)  # One accumulated feedback log per state.
    err = repair = trace = 0.  # Max dense disagreement, relative trace repair, normalized residual trace.
    if validate:  # Prepare one explicit d x d reference tangent.
        x0 = (-1j/np.sqrt(2))*(z0[0, :, None]*psi0[0, None, :].conj()-psi0[0, :, None]*z0[0, None, :].conj())  # Unit HS tangent from |z><psi| minus its adjoint.
        if np.linalg.norm(np.einsum("aij,ji->a", e, x0).real-dx[0]) > 1e-9:  # Compare five dense traces against values()'s sign convention.
            x0 = -x0  # Match direction so both implementations propagate the same input.
        xf, dense_log = x0/initial[0], 0.  # Unit initial visibility and empty dense log sum.
    for k in range(steps):  # DT of evolution followed by one reconstruction and rescaling.
        psi = psi@u.T  # Advance each reference ket (n,d).
        z = z@u.T  # Advance each untouched physical tangent partner (n,d).
        ep, p, direct_dx = values(psi, z)  # Current effect actions, state probabilities and uninterrupted tangent signals.
        if k == 0:  # No previous reconstruction; read the normalized physical input.
            dx = direct_dx/initial[:, None]  # Five outcome changes per state, scaled by its own initial visibility.
        else:  # Subsequent signals come from propagating the previous feedback output.
            fp = np.einsum("bij,sj->sbi", f, psi, optimize=True)  # F_b |psi_current>, (n,5,d).
            # transition[a,b] converts the previous effect weights into the next outcome changes after U.
            overlap = np.einsum("sai,sbi->sab", ep.conj(), fp, optimize=True).real  # Re <psi|E_a F_b|psi>, (n,5,5).
            ff = np.einsum("si,sbi->sb", psi.conj(), fp).real  # <psi|F_b|psi>, (n,5).
            ee = (p-alpha*traces)/beta  # Recover <psi|E_a|psi> from the mixed-state probabilities, (n,5).
            transition = a*a*base[None]+2*a*b*overlap+b*b*ee[:, :, None]*ff[:, None, :]  # Tr(E_a sqrt(rho) F_b sqrt(rho)), (n,5,5).
            dx = np.einsum("sab,sb->sa", transition, coeff, optimize=True)  # Multiply by old weights over b to get current signals (n,5).
        coeff = dx/p  # New effect weights for B, (n,5).
        # These weights represent sqrt(rho) @ sum_a(coeff[a]*E[a]) @ sqrt(rho); norm() measures its HS size.
        tr = np.sum(coeff*p, axis=1)  # Tr(B rho), equal to reconstructed tangent trace, (n,).
        coeff -= tr[:, None]  # Because sum E_a=I, subtracting tr from each weight subtracts tr*rho from the output.
        gain = norm(coeff, psi, ep)  # HS gain before renormalization, (n,).
        assert np.isfinite(gain).all() and gain.min() > 1e-14  # Guard division and log against invalid or unresolved gains.
        repair = max(repair, float(np.max(np.abs(tr)*np.sqrt(alpha**2*d+2*alpha*beta+beta**2)/gain)))  # Largest relative HS correction.
        coeff /= gain[:, None]  # Represent the unit-HS feedback tangent by five normalized weights per state.
        # Feed the normalized reconstruction back; retain its removed scale in the accumulated logarithm.
        trace = max(trace, float(np.max(np.abs(np.sum(coeff*p, axis=1)))))  # Maximum absolute trace of normalized outputs.
        logs += np.log(gain)  # Add n individual log stretches, not their average.
        if validate:  # Independently reproduce state zero's feedback loop.
            rho = alpha*np.eye(d)+beta*np.outer(psi[0], psi[0].conj())  # Current reference state (d,d).
            y = dense_read(e, psi[0], u@xf@u.conj().T, "wishart")  # Full evolved and reconstructed tangent (d,d).
            y = (y+y.conj().T)/2  # Remove anti-Hermitian roundoff.
            y -= np.trace(y).real*rho  # Restore zero trace.
            gn = np.linalg.norm(y)  # Dense HS gain, scalar.
            dense_log += np.log(gn)  # Record dense cumulative log stretch.
            xf = y/gn  # The new normalized tangent to propagate next.
            err = max(err, abs(dense_log-logs[0]))  # Worst discrepancy with five-weight propagation.
    # For the scalar rate, read the uninterrupted physical tangent instead of the feedback coefficients.
    _, p, dx = values(psi, z)  # Endpoint probabilities and physical outcome changes, (n,5); ep already holds final effect actions.
    final = norm(dx/p, psi, ep)  # Endpoint HS readout sizes without intervention.
    if validate:  # Cross-check the scalar endpoint separately.
        ut = np.linalg.matrix_power(u, steps)  # Total-time unitary, (d,d).
        exact = np.linalg.norm(dense_read(e, psi[0], ut@x0@ut.conj().T, "wishart"))  # Dense readout of uninterrupted first tangent.
        err = max(err, abs(np.log(exact/final[0])))  # Include endpoint relative discrepancy on log scale.
    return np.column_stack((np.log(final/initial), logs))/(steps*DT), initial, dict(dense_log_error=err, repair=repair, trace=trace, min_gain=float(gain.min()))  # (n,2) scalar/feedback rates, initial sizes, diagnostics; min_gain refers to the last step.


def summary(a, indices):  # a=(draws,n) holds rates or paired differences; indices=(1000,n) resamples states.
    boot = np.array([a[:, i].mean() for i in indices])  # One pooled mean per bootstrap replicate, retaining both draws for each state.
    return dict(mean=float(a.mean()), median=float(np.median(a)),  # Pooled across all state/draw pairs.
                q05_q95=np.quantile(a, [.05, .95]).tolist(),  # Central 90% of sampled rates, not a confidence interval.
                conditional_state_bootstrap_95=np.quantile(boot, [.025, .975]).tolist(),  # Percentile interval for the mean conditional on fixed detectors.
                per_detector_mean=a.mean(axis=1).tolist(),  # Average over states separately for each detector.
                fraction_positive=float(np.mean(a>0)))  # Strict positivity count divided by number of entries; no numerical tolerance here.


def main():  # Select experiment size, run every matched model/readout combination and write summaries.
    import argparse  # Parse optional switches only when running the experiment.
    parser = argparse.ArgumentParser()  # No switches means the production ensemble.
    parser.add_argument("--validate", action="store_true")  # Small L=6 dense comparison.
    parser.add_argument("--validate-l8", action="store_true")  # Same short check in the production Hilbert space.
    parser.add_argument("--benchmark", action="store_true")  # Smaller state batch, no dense validation.
    parser.add_argument("--out", type=Path)  # Optional existing run folder for resuming compatible checkpoints.
    args = parser.parse_args()  # Read the actual command line.
    RESULTS.mkdir(parents=True, exist_ok=True)  # Create missing output parents on a fresh checkout.
    OUT = args.out.resolve() if args.out else Path(tempfile.mkdtemp(prefix=Path(__file__).stem+"_", dir=RESULTS))  # Default: do not touch archived checkpoints.
    OUT.mkdir(parents=True, exist_ok=True)  # An explicit --out may also name a new directory.
    print("Results:", OUT, flush=True)  # Show exactly where this invocation writes.
    validate = args.validate or args.validate_l8  # Enable dense reference arithmetic for either validation size.
    ns = 3 if validate else (10 if args.benchmark else NS)  # Batch size: 3 validation, 10 timing, 100 production.
    d, L, N = (20, 6, 3) if args.validate else (70, 8, 4)  # Dimension = binomial(L,N), sites L, fermions N.
    steps = 5 if validate else STEPS  # 5 short-test intervals or 30 production intervals.
    psi, z, detectors = setup(d, ns, SEED)  # Draw once, reuse across all three Hamiltonians.
    hs = [np.zeros((d,d)), hamiltonian(L, N, 0).toarray(), hamiltonian(L, N, .96).toarray()]  # Three d x d H: zero, NN only, NN+NNN. NN hopping/interaction=1; NNN=0 or .96.
    units = []  # Store one fixed propagator per Hamiltonian.
    for h in hs:  # Includes the control H=0 (U=I).
        ev, v = np.linalg.eigh(h)  # Real energies (d,) and orthonormal eigenvector columns (d,d).
        units.append((v*np.exp(-1j*ev*DT))@v.conj().T)  # U=V diag(exp(-i E DT)) V†, (d,d); hbar=1.
    code_hash = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()  # Exact source fingerprint; even comments change it.
    checks = {}  # Diagnostics for detector runs actually computed this invocation.
    start = time.perf_counter()  # Start timing after setup and diagonalization.
    protocols = ("pinching_scalar", "petz_scalar", "petz_feedback")  # All use the same fixed rank-one projectors.
    for family in protocols:  # Only the requested protocols are evaluated.
        for j, (q, wish) in enumerate(detectors[:1 if validate or args.benchmark else ND]):  # One draw for checks/timing; both for production.
            name = f"{family}_{j}"  # Unique key for this family and detector draw.
            path = OUT/(name+".npz")  # Binary checkpoint for the three Hamiltonians.
            if not validate and not args.benchmark and path.exists():  # Resume production only when a checkpoint is present.
                with np.load(path) as old:  # Inspect its recorded source hash.
                    if str(old["code_hash"]) != code_hash:  # Refuse to mix runs from different file revisions.
                        raise RuntimeError(f"checkpoint hash mismatch: {path}")  # Do not overwrite or silently reuse mismatched data.
                continue  # Matching checkpoint: proceed to the next detector.
            e = effects_for("projective", q, None)  # Same projector stack (d,d,d) for both protocols.
            assert np.linalg.norm(e.sum(axis=0)-np.eye(d)) < TOL  # Completeness: HS distance from sum E_a to I.
            assert np.linalg.eigvalsh(e).min() > -TOL  # Positivity of every effect up to tolerance.
            rates = np.empty((3, ns))  # One scalar per model and sampled tangent for this protocol.
            init = None  # Will hold initial readout sizes, independent of the Hamiltonian.
            cks = []  # One diagnostics dictionary per model.
            for mi, u in enumerate(units):  # Same initial states and detector, different d x d propagator.
                if family == "pinching_scalar":  # Intermediate scalar resets telescope; never feed a pinched tangent back.
                    init = np.linalg.norm(physical_dx(q, psi, z), axis=1)  # Initial diagonal HS norm, one per tangent.
                    assert init.min() > 1e-14  # A blind input has no visible-to-visible rate.
                    ut = np.linalg.matrix_power(u, steps)  # Total-time unitary, shape (d,d).
                    final = np.linalg.norm(physical_dx(q, psi@ut.T, z@ut.T), axis=1)  # Read only the final diagonal.
                    rates[mi] = np.log(final/init)/(steps*DT)  # Log visible gain per unit time.
                    ck = {}  # No reconstruction or trace repair in this protocol.
                elif family == "petz_scalar":  # Read the uninterrupted tangent; scalar resets telescope.
                    alpha, beta = .3/d, .7  # Reference-state weights in rho = alpha I + beta |psi><psi|.
                    ut = np.linalg.matrix_power(u, steps)  # Total-time propagator (d,d).
                    sizes = []  # Initial and final Petz reconstruction HS norms, each (n,).
                    for ps, zs in ((psi, z), (psi@ut.T, z@ut.T)):  # Same physical tangent, with no reconstruction fed back.
                        s = np.abs(ps@q.conj())**2  # Pure-state detector probabilities (n,d).
                        p = alpha+beta*s  # Mixed-state detector probabilities (n,d).
                        dx = physical_dx(q, ps, zs)  # Tangent outcome changes (n,d).
                        sizes.append(diag_norm(diagonal_b("projective", dx, p, d), s, alpha, beta))  # HS norm of Petz reconstruction.
                    init, final = sizes  # One initial and one endpoint visible size per tangent.
                    assert np.isfinite(init).all() and np.isfinite(final).all() and min(init.min(), final.min()) > 1e-14  # Reject blind or unresolved readouts.
                    rates[mi] = np.log(final/init)/(steps*DT)  # Scalar-only visible gain per unit time.
                    ck = {}  # No feedback or trace repair.
                    if validate:  # Independently construct both dense Petz readouts for the first state.
                        x0 = (-1j/np.sqrt(2))*(np.outer(z[0], psi[0].conj())-np.outer(psi[0], z[0].conj()))  # Hermitian initial tangent (d,d).
                        dense_initial = np.linalg.norm(dense_read(e, psi[0], x0, "projective"))  # Initial dense reconstruction size.
                        dense_final = np.linalg.norm(dense_read(e, (psi@ut.T)[0], ut@x0@ut.conj().T, "projective"))  # Endpoint dense reconstruction size.
                        ck["dense_log_error"] = float(max(abs(np.log(dense_initial/init[0])), abs(np.log(dense_final/final[0]))))  # Check both sizes, not just their ratio.
                        assert ck["dense_log_error"] < TOL  # Verify the optimized formula against dense matrix arithmetic.
                else:  # Projective Petz reconstruction is fed back after every step.
                    rates[mi], init, ck = run_diagonal("projective", q, u, psi, z, steps, validate, feedback_only=True)
                    assert ck["dense_log_error"] < TOL and ck["trace"] < TOL  # Dense check in validation mode, trace in all modes.
                cks.append(ck)  # Retain this model's numerical checks.
            checks[name] = cks  # Associate the three diagnostics with their detector.
            if not validate and not args.benchmark:  # Only full runs write reusable checkpoints.
                np.savez_compressed(path, rates=rates, initial=init, checks=json.dumps(cks), code_hash=code_hash)  # Save (3,n) rates and provenance.
    elapsed = time.perf_counter()-start  # Wall time for the detector/model loop.
    meta = dict(command="python calculations/code/fermion_readout_fast_20261205.py"+(" --validate-l8" if args.validate_l8 else " --validate" if args.validate else " --benchmark" if args.benchmark else ""),  # Record launch mode.
                code_sha256=code_hash, seed=SEED, bootstrap_seed=BSEED, states=ns, L=L, N=N,  # Source, random streams and sector.
                steps=steps, dt=DT, seconds=elapsed, checks=checks,  # Physical horizon is steps*dt, distinct from wall time.
                versions=dict(python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__),  # Numerical environment.
                blas_threads=os.environ.get("OPENBLAS_NUM_THREADS"), tolerance=TOL)  # Requested thread setting and absolute check threshold.
    if validate or args.benchmark:  # Short runs have no production ensemble to summarize.
        target = OUT/("validation_l8.json" if args.validate_l8 else "validation_v2.json" if args.validate else "benchmark_v2.json")  # Mode-specific report.
        if target.exists():  # Preserve earlier validation/timing evidence.
            raise FileExistsError(target)  # Fail explicitly instead of overwriting.
        target.write_text(json.dumps(meta, indent=2))  # Save configuration, checks and timing.
        print("Checks passed.")  # Detailed diagnostics stay in the report.
        return  # Do not attempt to load full production checkpoints.
    maxima = {}  # Each row contains the largest sampled rate for H=0, integrable, nonintegrable.
    means, mean_maxima = {}, {}  # Mean single-tangent estimate; mean of the two detector-specific sampled maxima.
    for family in protocols:  # Load newly computed or resumed checkpoints for both draws.
        draws = np.array([np.load(OUT/f"{family}_{j}.npz")["rates"] for j in range(ND)])  # (draw,model,state).
        maxima[family] = draws.max(axis=(0,2)).tolist()  # Maximize over sampled states and draws, not all directions.
        means[family] = draws.mean(axis=(0,2)).tolist()  # Arithmetic mean of all 200 individual estimates per model.
        mean_maxima[family] = draws.max(axis=2).mean(axis=0).tolist()  # Take the best of 100 sampled tangents for each detector, then average the two maxima.
    meta.update(maxima=maxima, mean_rates=means, mean_detector_sample_maxima=mean_maxima, models=["H=0","integrable","nonintegrable"], draws=ND)  # Include the control in the saved summaries.
    target = OUT/"summary.json"  # Final production report.
    if target.exists():  # Protect a previously completed report.
        raise FileExistsError(target)  # Never silently replace its provenance.
    target.write_text(json.dumps(meta, indent=2))  # Persist human-readable results.
    print(f"\nSampled rates per unit time (T={steps*DT:g}; {ns} states per detector, {ND} detectors)")  # Not an optimization over every tangent.
    print(f"{'Protocol':<17} {'Model':<15} {'Mean rate':>10} {'Mean of maxima':>16} {'Maximum':>10}")  # Protocol/model combinations.
    for family in protocols:  # All protocols use the same detector draws.
        for i, model in enumerate(("integrable","nonintegrable"),start=1):  # H=0 remains in summary.json.
            print(f"{family:<17} {model:<15} {means[family][i]:10.5f} {mean_maxima[family][i]:16.5f} {maxima[family][i]:10.5f}")  # Round only for display.


if __name__ == "__main__":  # Importing helpers from another script must not launch the ensemble.
    main()  # Run the selected experiment when invoked directly.
