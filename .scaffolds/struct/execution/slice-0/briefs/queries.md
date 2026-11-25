# Lane QUERIES: Seq\*'s `queries` module into the shared principles package

**Model**: fast (a move with named outputs: one module, two manifests). **Base**: `struct-viewer` at the orchestrator's
head (`git reset --hard struct-viewer` first). Branch `struct/queries`. Beside you: wave 2 (CORE-POLICY, NAMES's round 2;
disjoint files).

**Why**: slice-0, stage 2 ([plan](../plan.md); [slicing.md](../../foundations/slicing.md), "slice-0": QUERIES). Struct\*
needs query rules (a target language, parse once, resolve per scope, errors as data;
[selection.md](../../../design/selection.md), Queries in the principles), and a module moves into the package when a
second scaffold needs it ([../../../../AGENTS.md](../../../../AGENTS.md), Rules). slice-1's SEL lane reads it.

**Read first**: [selection.md](../../../design/selection.md) (Queries in the principles; Consequences);
[../../../../AGENTS.md](../../../../AGENTS.md) (Rules: a module moves, rule ids per scaffold, re-sync never fork);
[../../../../_method/README.md](../../../../_method/README.md) (An instance and its package); the package's
[README](../../../../principles/README.md) and `_core/system.md` (modules, kinds, ids); the module
`.scaffolds/seq/principles/queries/` and Seq\*'s manifest `.scaffolds/seq/principles/README.md` (its Provenance and Modules);
Struct\*'s manifest [../../../principles/README.md](../../../principles/README.md) (The project's own); the plan's Gate 0
answer 6.

**Items**, a commit at each:

1. **The move**: `git mv .scaffolds/seq/principles/queries .scaffolds/principles/queries` (history kept); its README's
   relative links rewritten for the new place; its dependency on `agent-interface` made optional ("where a project adopts
   agent tools"), `agent-interface` staying in Seq\*'s instance; the link to `sketch-patterns/` checked (the folder is
   missing at the base: drop the link or say so). Proof: `links.ts` green; the module's ids unchanged.
2. **The package's catalogue**: the module's row in `.scaffolds/principles/README.md` (Modules), and the package's
   Provenance or the manifests' Provenance line naming the local addition (2026-11-25, from Seq\*'s instance; Gate 0, 6).
   Proof: the row and the line.
3. **Both manifests**: Seq\*'s Modules row moves from its own to "From the package"; Struct\*'s gains it under "From the
   package" with its "Read before" (the target language, selections, MolViewSpec selectors) and "The project's own" says
   none. Every `§<id>` of the module cited across `.scaffolds/` still resolves. Proof: both instances' id checks green.
4. **The upstream proposal**: a short text for the author to carry upstream (what moved, why, the optional dependency).
   Proof: the text in your report (you write no file for it).

**How**:
- **a move, no rule changes**: no rule's text changes but its links and the one dependency line.
- **a rewrite keeps its identifiers**: the `§<id>`s the module defines and every file citing them, listed at the base and
  at your head; each gone named with why (none expected).

**Where**: a worktree on `struct/queries`. Touches `.scaffolds/principles/queries/` (new), `.scaffolds/principles/README.md`,
`.scaffolds/seq/principles/` (the module removed, its manifest), `.scaffolds/struct/principles/README.md` (Modules and
Provenance only). Out of scope: any other rule, the designs, code. Scaffold files carry no header; never auto-format
them. Hot files never touched: the work folder, `.scaffolds/struct/_checks/*.json`. Write only in your worktree and your
own temporary space. Never touch the network.

**Checks** (stage first in your worktree: `git add .scaffolds`), each its own command, green only on exit 0:
`node .scaffolds/principles/_checks/principles-ids.ts --package .scaffolds/principles --instance .scaffolds/struct --allow '^(?!\.scaffolds/(principles|_method|struct)/)'`;
`node .scaffolds/principles/_checks/principles-ids.ts --package .scaffolds/principles --instance .scaffolds/seq --allow '^(?!\.scaffolds/)'`;
`node .scaffolds/principles/_checks/merge-gate.ts --package .scaffolds/principles --instance .scaffolds/struct`;
`node .scaffolds/_method/_checks/links.ts`; `node .scaffolds/_method/_checks/closed-work.ts --instance .scaffolds/seq`.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused (report the action
and why; don't work around it).

**Report** (under 400 words): commits; each item with its proof; each check with its exit code; the identifiers before
and after; the upstream proposal text; the paths you changed (the orchestrator commits by path).
