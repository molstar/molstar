# Lane NAMES: the names the code mocks invented, for the author; then applied

**Model**: strong (a review: the public API's names are frozen by the author's answer). **Base**: `struct-viewer` at the
orchestrator's head (`git reset --hard struct-viewer` first). Branch `struct/names`. Beside you: SPIKE and UI-NOW (round
1 reads only); round 2 starts after UI-NOW merges and the author answers.

**Why**: slice-0, stage 1 ([plan](../plan.md); [slicing.md](../../foundations/slicing.md), "slice-0": NAMES; Open for
the author, 4: the API frozen at slice-0's gate). The code mocks compiled every design's examples and had to invent
names no design gave (foundations' findings: "13 names no draft gave"; its record, Left open: `TargetInput`,
`CommandManagerRun`, `PlaceContext`, `SceneComponent`, `ManualClock`, …). After the gate a change to the public API is
a drift note and a re-plan line, so the names are asked once, now.

**Read first**: the code mocks, `packages/struct/storybook/src/_stories/design/code/api/` and `code/examples/`, and the
Design page `src/_stories/design/code.mdx`; the designs that own each area ([commands.md](../../../design/commands.md),
[selection.md](../../../design/selection.md), [scene-model.md](../../../design/scene-model.md),
[extensions.md](../../../design/extensions.md), [canvas.md](../../../design/canvas.md),
[composition.md](../../../design/composition.md), [plugin-context.md](../../../design/plugin-context.md),
[events.md](../../../design/events.md), [reporting.md](../../../design/reporting.md), and the rest by the names they
carry); [design/README.md](../../../design/README.md) (the names settled across the designs); `@molstar/ui`'s and
`@molstar/core`'s naming (`packages/ui/src/commands/types.ts`, `@molstar/core/reactive`), so a name follows the
libraries' conventions.

**Items**, a commit at each:

1. **The sheet** (round 1): every exported name in `code/api/` that no agreed design names (a type, an interface, a
   function, a command id, a config item), found by listing the exports and searching `design/*.md` for each; for each:
   where it is declared and used (files), what it is in one line, kept or renamed, a recommendation with why
   (consistency with the designs' and the libraries' names, what a host reads), and the names an earlier word of the
   author already settles marked so. Also every name UI-NOW lands in `@molstar/ui` that the code mocks carry (`RunOptions`,
   `CommandEffect`, …), so one answer covers both. Proof: the sheet in your report, a row per name, the count of exports
   checked and of names listed.
2. **Applied** (round 2, after the author's answer, a dated line of the plan): each rename in `code/api/`,
   `code/examples/`, `code.mdx`, every `design/*.md` that names it, and, for a name in `@molstar/ui` (merged by UI-NOW),
   its source, tests, stories and spec section. The drafts in `execution/foundations/` stay as they are (closed; plan,
   Gate 0, 2). Proof: `npx tsc -p packages/struct/storybook/tsconfig.json` exit 0; a grep of each old name finds nothing
   outside the closed work folders and records; the identifiers before and after listed.

**How**:
- **a review first**: round 1 changes no file; the sheet is the output, and the orchestrator asks it as one sheet.
- **a rewrite keeps its identifiers** (round 2): list the names, `EC-<n>` ids and spec sections the touched files cite at
  the base and at your head, and name each one gone with why; run the scaffold's id and link checks before and after.
- **designs and their pages together**: a design's rename and its page under `Struct*/Viewer/Design` in one commit.
- **minimal**: a rename only; no type's shape changes. A name whose shape you think is wrong is a drift note in the
  report, not an edit.

**Where**: a worktree on `struct/names`. Round 1 reads only. Round 2 touches `.scaffolds/struct/design/*.md`,
`packages/struct/storybook/src/_stories/design/code/**`, `design/code.mdx`, and the `@molstar/ui` files of a renamed
name UI-NOW landed. Out of scope: the closed `execution/foundations/` and `records/`; any shape change. Headers on code
files you change (the root `AGENTS.md` rule); scaffold files carry none. Hot files never touched: `package.json`s, the
lockfile, `.v6/changelogs/` (a renamed `@molstar/ui` name's changelog line: in your report), the work folder. Write only
in your worktree and your own temporary space. Never touch the network.

**Checks**, each its own command, green only on exit 0: `npx tsc -p packages/struct/storybook/tsconfig.json`;
`npx tsc -b` and `pnpm test:unit packages/ui` (round 2, if a `@molstar/ui` name changed); `pnpm lint`; and, after `git
add .scaffolds packages/struct` in your worktree, `node .scaffolds/principles/_checks/principles-ids.ts --package
.scaffolds/principles --instance .scaffolds/struct --allow '^(?!\.scaffolds/(principles|_method|struct)/)'`, `node
.scaffolds/_method/_checks/links.ts`, `node .scaffolds/_method/_checks/no-design-citations.ts --instance
.scaffolds/struct`.

**Stop when** round 1's sheet is reported (then wait for round 2's message), or round 2's checks are green, or the same
check failed twice after a fix, or a step is refused (report the action and why; don't work around it).

**Report** round 1 (the sheet; under 1,200 words): the rows; the counts; names you could not judge without a design
question (each as a drift note). Round 2 (under 400 words): commits; each rename applied with its files; the identifiers
before and after; each check with its exit code; changelog lines for renamed `@molstar/ui` names.
