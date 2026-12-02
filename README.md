
# Research projects

- [QM](QM/README.md): quantum mechanics and quantum chaos.
- [Neuroscience](neuroscience/README.md): neuroscience research and reading.
- [Math](math/README.md): mathematics, general relativity and numerical methods.

Open OpenCode from this repository or any project directory. The single primary
agent is `Wallace's worst nightmare`, defined in `.opencode/agents/Wallace's worst nightmare.md` and selected by
the root `opencode.json`. All three projects inherit it. Shared `programmer`,
`skeptic` and `writer` subagents live alongside it; there are no project-specific
primary agents. In an existing session, select `Wallace's worst nightmare` explicitly.

Each project's README is its entry point; project instructions and research notes
stay with that project. Keep one canonical note per result or paper, including
useful evidence and failed approaches. Git holds superseded versions, not backup
folders in the working tree.

Use the shared `update` skill to save concise conversation context in the relevant
local Markdown notes without committing or synchronizing with GitHub.

GitHub synchronization covers this entire repository, including all three
projects and shared configuration. Use the shared `github-sync` skill.
