---
name: github-sync
description: Push or pull the whole research workspace on GitHub when requested.
---

# GitHub synchronization

Repository: https://github.com/Mateo334/Physics.git
Branch: main
The Git repository root is the Physics directory, containing `QM/`,
`neuroscience/`, `math/` and the shared `.opencode/` directory. Run Git from
that root, even when invoked from within a project.

## Bulk sync

- “Push” makes local repository content authoritative on GitHub main, including
  deletions. “Pull” makes GitHub main authoritative locally, discarding differing
  tracked changes and removing eligible untracked workspace files absent remotely.
  These requests authorize replacement in the stated direction.
  No per-topic selection, content review, scientific tests or file-by-file reports.
- Use Git directly. Include tracked deletions as well as additions when staging
  authorized moves, so obsolete paths do not remain alongside the new paths.
  Never replace Git synchronization with a copy that leaves old paths behind.
- Transfer in bulk, including .opencode/. Exclude .git/, secrets (.env files,
  credentials/private keys), caches, temporary files and ignored build output.
  Do not force-add ignored files.
- Retain mechanical safety checks: correct remote/branch/mapping, command
  exit codes, conflict detection and push/pull success. Use Git or an automated
  baseline comparison, not model inspection of individual files.
- Fetch first. For push, commit local changes and use a normal push if possible;
  if histories diverged, use force-with-lease against the fetched remote main.
  Stop if the lease fails; do not overwrite newer unseen remote changes.
- For pull, reset tracked files to fetched origin/main and remove eligible
  untracked files absent there. Preserve ignored files, secrets, credentials,
  private keys and .git/; do not use a blanket clean that deletes them.
  Stop on an unclear remote/branch, inaccessible remote or excluded-file collision.
- No research-note/checkpoint reading or bookkeeping commits on the normal path.
  Keep any needed sync baseline machine-readable outside the research notes.
- Reply with success and commit hash, or the blocking error; no inventory.
