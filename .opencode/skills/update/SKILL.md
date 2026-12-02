---
name: update
description: Save concise conversation context in local Markdown notes when asked to update context, save progress, or remember this conversation. No Git commit, push or pull.
---

# Save local context

1. Identify the relevant project from the conversation and working directory: QM, math or neuroscience. Read its README.md and applicable AGENTS.md; locate its canonical notes through README/INDEX/CATALOG. For QM, also read notes/QUICK_CONTEXT.md. For shared workspace decisions, use the relevant shared documentation or agent instructions instead.
2. Update the existing canonical Markdown note for each affected topic. Create a note only when no suitable one exists. Do not create conversation transcripts, duplicate summaries or backup archives. Resolve paths from the target project, not automatically from the repository root.
3. Save only durable context needed to resume: objective and scope, user decisions and constraints, results with their actual evidence/status, important failed approaches, unresolved gaps or blockers, relevant artifact paths, and the next discriminating step. Keep it concise; omit conversational filler, secrets and unsupported claims. Preserve uncertainty and never upgrade a claim merely because it was discussed.
4. Merge with existing context, preserving still-valid information and explicitly correcting contradicted conclusions. Update navigation only if scope or paths changed. If nothing durable is new, make no changes and say so.
5. Read back the edited sections to check accuracy and consistency. Report the changed paths and a brief summary.

This is local Markdown persistence only. Do not stage, commit, push, pull, reset or clean Git files. Do not start new research or computations merely to save context. GitHub synchronization is a separate, explicit request handled by github-sync.
