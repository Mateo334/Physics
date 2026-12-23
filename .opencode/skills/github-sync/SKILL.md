---
name: github-sync
description: Commit, push or pull the quantum-chaos research workspace on GitHub when requested.
---

# GitHub synchronization

Repository: https://github.com/Mateo334/Physics.git
Branch: main
Remote directory: QM/
The local `projects/chaos/` contents map directly to QM/: for example,
`projects/chaos/notes/` maps to `QM/notes/`. Do not push neuroscience.
In a direct checkout use QM/ in place. Never silently delete remote files.
For commits and pushes also sync these workspace paths to the same paths
at repository root: `AGENTS.md`, `opencode.json`, `.opencode/opencode.json`,
`.opencode/agents/*.md`, `.opencode/skills/*/SKILL.md` and `CONVERSATION_CONTEXT.md`.
Exclude neuroscience sections from the published context copy (never edit
the local original to filter it). Check shared files for secrets before staging.
Do not sync other local configuration, session databases or credentials.

## Bulk sync

- “Commit” alone authorizes a local commit, not a push. If the workspace is not
  a Git checkout, use a temporary clone with the mapping above; report its path
  and commit hash. Check `CONVERSATION_CONTEXT.md` for an existing unpushed
  commit before creating a competing clone or commit. Stop on ambiguous overwrites.
- “Push” authorizes staging and committing the chaos project and shared paths above, then
  pushing main. “Pull” authorizes fetching the corresponding research files
  from QM/ into the chaos project. Do not pull shared remote configuration into
  the project or touch neuroscience. No content review, scientific tests or
  file-by-file reports.
- Use Git directly when configured for this mapping; otherwise reuse a clean
  temporary clone or create one. Leave all unmapped content untouched.
- Transfer the chaos project in bulk. Exclude .git/, secrets (.env files,
  credentials/private keys), caches, temporary files and ignored build output.
  Do not force-add ignored files.
- Retain only mechanical safety checks: correct remote/branch/mapping, command
  exit codes, conflict detection and push/pull success. Use Git or an automated
  baseline comparison, not model inspection of individual files.
- Stop on conflicts or ambiguous overwrites; never force-push, reset, blindly
  mirror deletions or discard uncommitted work. If a copy-based pull has no valid
  baseline, ask before replacing differing local files.
- No research-note/checkpoint reading or bookkeeping commits on the normal path.
  Keep any needed sync baseline machine-readable outside the research notes.
- Reply with success and commit hash, or the blocking error; no inventory.
