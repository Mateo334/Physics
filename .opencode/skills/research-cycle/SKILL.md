---
name: research-cycle
description: Screen new quantum-research proposals, plan decisive tests, and resume or checkpoint substantial investigations without repeating rejected ideas.
---

# Evidence-first research cycle

Use only the relevant steps. This is not a mandatory report template or a reason
to reread unchanged notes. Simple questions and Git synchronization bypass it.
Quantum-chaos paths below are relative to `projects/chaos/`. For other projects,
use their own context and omit chaos-specific screening.

Ordinary brainstorming stays with the primary agent. Do not trigger an
investigation, delegation or checkpoint just because an idea was mentioned.

## 1. Recover the actual question

- Locate the relevant checkpoint via `notes/INDEX.md` or a known pointer.
  Search headings and aliases before reading. Reuse verified excerpts.
- Preserve the user's requested object and acceptance criterion. Distinguish a
  theorem, a candidate mechanism, a diagnostic, a numerical test and a literature lead.
- Before proposing directions, check the relevant decision ledger and
  `notes/matejs-notes-research-map.md` section. Use `research-recall` for
  missing prior decisions or original notebook comparisons.
- Separate "already in the notebook", "new combination here" and "literature novelty
  not checked". A new name is not a new mechanism. Reopen a failed approach only
  with a changed assumption, new evidence or a genuinely different argument.
- Ask one focused question only if a missing choice changes the scientific problem.
  Otherwise proceed with a stated, reversible assumption; do not ask the user to
  repeat choices already recorded.

## 2. Screen before investing

For the candidate under consideration, identify briefly:
- evolving object and base dynamics; perturbation and its consistent derivative;
- metric/readout, what stays fixed, and what is optimized;
- exact versus effective dynamics, finite versus asymptotic time, and the proposed claim;
- nearest known obstruction and the cheapest test that could reject the claim.

Only for Lyapunov questions, use
`notes/open-problems/quantum-lyapunov-programme.md` for authoritative scope.
In particular, do not substitute conditioned or mean-field dynamics for exact
closed-system dynamics, or a finite-time indicator for the requested construction.
Readout nonclosure alone is not a rejection if exact rho is retained underneath.
Visibility gain, singular normalization and coordinate/metric changes require
interpretation; test a regular control before interpreting growth as chaos.
Probability-value correspondence does not establish tangent correspondence.

Prefer one discriminating next step over a long list of possibilities, unless
the user requests a survey. State what either outcome would and would not settle.

Before expensive numerics, screen both directions where claimed: can regular
dynamics mimic the signal, or chaotic dynamics lack it? Check basis/apparatus
effects, spectral-only explanations and matched energy/interaction scales.
For substantial new claims, run independent skeptic and literature-investigator
checks in parallel when both matter. Give them the question, not a preferred
verdict. Reuse settled evidence. Resolve objections before scaling; if blocked,
retain the surviving narrower claim rather than silently changing the target.

## 3. Verify at the appropriate cost

- Reuse existing proofs, source annotations and scripts. Check cited hypotheses;
  retrieve primary equations when a conclusion depends on them.
- For experiments, read `calculations/README.md`; use a toy case/pilot before a
  sweep. Fix controls and criteria before interpreting results. Record commands,
  parameters, seeds, tolerances, code version/hash and actual artifact paths.
- Separate feasibility, convergence and optimality. Label repairs and provisional
  results; never promote an earlier failed or unconverged run to a final result.
- Delegate only an independent check or substantial bounded task; include the
  question, scope, evidence paths, allowed edits and required validation.
- Stop on a decisive obstruction or missing essential input. Record what would
  justify reopening; do not retry the same idea with renamed variables.

## 4. Leave a restart point, not another transcript

Only the primary agent updates canonical notes. At a substantial stopping point,
update the existing topic note, retaining evidence and correcting superseded claims.
Reuse its decision/next-step section; add a short checkpoint only if needed:

Keep searchable definitions and paper aliases in the relevant topic note,
including preparation, observable, source location and what was not tested.
For each hypothesis record status, decisive evidence, scope of any negative
result and what would justify reopening. Link rather than duplicating ledgers.
Record changed scope, result/status, evidence paths, rejected routes and reasons,
blocker and next decisive test as applicable. Never duplicate reports in indexes
or conversation memory. Update INDEX/CATALOG for new paths, RESEARCH_CONTEXT for
programme changes only. Save substantial findings before handoff or compaction.
Resume from the blocker, not the transcript.
