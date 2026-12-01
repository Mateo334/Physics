# Calculations: choose a topic first

**Cleanup 2026-11-25:** kicked-top- and SYK-named scripts and outputs were
removed at the user's request, except `code/kicked_top_instantaneous_povm_pga.py`,
which is also imported by rotor scripts. Mixed-model calculations were retained
because they contain other models too; some now lack deleted inputs. Older
references below and in research notes may point to removed files.

- `code/`: runnable scripts and shared helpers; existing imports and filenames are unchanged.
- `results/`: preserved data, figures, tables and logs. Read the associated note/JSON summary before opening arrays or full logs.
- [Command catalog](CATALOG.md): selected commands, dependencies, fixtures, parameters and overwrite warnings. Search for the model/task; do not load it routinely.
- [Calculation-note catalog](../notes/CATALOG.md#numerical-calculations): interpretation, convergence and numerical limitations.

## Common entry points
| Task | Read first |
| --- | --- |
| Classical Lyapunov / simple kicked top | [matched tests](../notes/calculations/kicked-top-simple-povms-lyapunov.md) |
| Closed-system tangent / isometry | [analytic and numerical controls](../notes/calculations/quantum-tangent-geometry.md) |
| Probability/relative-entropy derivatives | [Fréchet check](../notes/calculations/kicked-top-frechet.md) |
| Pure-state OE optimization | [current all-outcome proof](../notes/theorems/all-outcome-obsen-global-maximum.md) |
| Husimi phase-space plots | [static and animation notes](../notes/calculations/kicked-top-husimi-k3-k6.md) |
| Other top / rotor / SYK / coupled models | [full catalog](CATALOG.md) |

Run commands from the workspace root. Reuse existing scripts. Do not infer convergence from a saved plot or overwrite old results. The historical `kicked_top_simple.py` and `kicked_top_random_pvms.py` scripts are absent from this checkout (2026-11-25); see [recovery prerequisites](../notes/calculations/kicked-top-simple-povms-lyapunov.md#run-and-find-results).
