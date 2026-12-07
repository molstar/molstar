# Lane MOCKS-KEYS: contexts and the Escape ladder

**Model**: fast. Shared rules: [README](README.md). Beside you: MOCKS-SHELL, MOCKS-DOCKING, MOCKS-SELECTION.

**Why**: gate 0b plays the keys draft before it is agreed.

**Read first**: [design/keys.md](../../../design/keys.md) (K1–K3); `packages/ui/src/commands/_spec/README.md` §6;
`packages/ui/src/shell/_spec/README.md` §4 (the dismissal rule). Use `CommandManager`, its keymap and `HelpView`; the
contexts and the ladder are the mock's (a wrapper resolving keys by the active contexts before the manager's).

**Items**, a commit at each (folder `mocks/keys/`):

1. **Contexts**: two contexts ("Recording", "Editing") the story turns on and off, sharing Space and the arrows with
   the global commands; a log line names the command each key ran; a context command that cannot run refuses (the
   key taken, a "blocked" line), one marked `yields` lets the global one run. Proof: story, twin (resolution order,
   yields, refusal).
2. **Help**: `HelpView` listing Space once with each context's command and the contexts' captions. Proof: story.
3. **Ladder**: three rungs (a draft, a tool, a selection) shown as a list; each Escape runs the first active rung and
   lights it; an open menu takes the Escape first (the dismissal rule); a field with text keeps its own. Proof: story,
   twin.

**Stop when**: as the README says.
