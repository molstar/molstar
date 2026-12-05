# Lane UI-NOW: `@molstar/ui`'s rows marked now

**Model**: strong (a public API of `@molstar/ui` and the concurrency every command of the plugin runs under).
**Base**: `struct-viewer` at the orchestrator's head (`git reset --hard struct-viewer` first). Branch `struct/ui-now`.
Beside you: SPIKE and NAMES (disjoint files).

**Why**: slice-0, stage 1 ([plan](../plan.md); [slicing.md](../../foundations/slicing.md), "slice-0": UI-NOW).
slice-1's command runner and every host call bind `run`; the **now** rows are what the code mocks and the mocks already
assume. Each is generic (no structure in it) and a public API change with its own spec section and stories
([packages.md](../../../design/packages.md), What `@molstar/ui` gains; Consequences).

**Read first**: [packages.md](../../../design/packages.md) (What `@molstar/ui` gains: the rows marked **now**, and the
inline-HTML parser, moved forward to now by the slicing plan); [commands.md](../../../design/commands.md) (Effects;
Running from a host or a test; Consequences 1–2); [plugin-context.md](../../../design/plugin-context.md) (Commands and
undo: concurrency, every run takes a signal, a dry run); [interaction.md](../../../design/interaction.md) (Label lines:
the `html` format); [visual-language.md](../../../design/visual-language.md) (the field error); the code mocks'
`api/commands.ts` (`RunOptions`, `CommandEffect`, the names as they stand); `packages/ui/src/commands/_spec/README.md`,
`packages/ui/src/shell/_spec/README.md`; the mocks that use each row (`Mocks/Home`: the field error, `Mocks/Shell` and
`Mocks/StagePane`: Back, `Mocks/Snapshots` and `Selection`: the reactive title, `Mocks/Selection`, `Home`, `Settings`:
the footer's reason) in `packages/struct/storybook`. The plan's Gate 0 answers (its dated lines), above all question 4.

**Items**, a commit at each:

1. **`CommandManager.run(id, args, { signal, dryRun })`**: runs a command with given args without an invocation, with
   the checks the menu makes (`when`, the formats, `check`, params validated: an unknown key or a value out of range is
   `invalid` naming the allowed ones, EC-246), returning its outcome; `dryRun` on a command that offers it returns what
   would change and changes nothing; aborting the signal before the effect lands returns `aborted`. Proof:
   `packages/ui/src/commands/_test/run.test.ts`, tests named for each (EC-246 in a title).
2. **Concurrency by effect**: an `effect` on the definition (`commit`, `view`, `transient`, `read`, `output`, `history`;
   default as Gate 0, 4 answers); `view`, `transient` and `read` runs go beside a running commit; `commit` and `output`
   queue in order; a `history` run is refused while a commit is in flight (EC-130); the menu's `open` and `running` as
   Gate 0, 4 answers. Proof: tests in `run.test.ts` named "a view run beside a commit", "a commit queued behind a commit",
   "an output waits for the commit", "history refused while a commit runs (EC-130)", "abort of a queued commit".
3. **The params form's field error**: `aria-invalid` and a line under the field (visual-language B9). Proof: a test in
   `components/params/_test/`, a story under the UI group.
4. **Back in a card's title bar** (shell): a card opened from another shows Back, by click and by key, returning to the
   card it came from. Proof: a test in `shell/_test/` through the story's composition (browser event order), a story.
5. **A reactive view title** (shell): a view's title from a `ReadonlyState<string>` (a snapshot's name, a summary),
   updated in place. Proof: a test, a story.
6. **`ActionFooter`'s disabled reason**: a disabled action says why (a tooltip on hover and focus, its accessible
   description), and a footer with no apply action. Proof: a test in `components/action-footer/_test/`, a story.
7. **The safe inline-HTML parser**: an allowlist of inline tags (bold, italic, sub- and superscript, small, a line break)
   turned into DOM nodes, attributes dropped, any other tag shown as text, never `innerHTML`; beside `Markdown`. Proof:
   tests named for an allowlisted tag, a dropped attribute (`onclick`, `style`, `href`), a disallowed tag as text
   (`<script>`, `<img>`), nested markup, an unclosed tag, entities, bidi characters left as text; a story with the
   engine's label lines.
8. **Specs, stories, changelog**: each row's section in its `_spec` (`commands/_spec/README.md`, `shell/_spec/README.md`,
   a new section for the parser and the footer where their folder has no spec yet); stories under the UI group; the
   `.v6/changelogs/ui-struct-slice-0.md` text and, if a consumer's behavior changes (Gate 0, 4), the
   `breaking-v6-changes.md` lines, both in your report. Proof: the sections by name; the texts in the report.

**How**:
- **host neutral**: the manager runs commands; it never takes the host's keymap, chrome or undo stack.
- **two consumers**: `run` is tested with the menu's `open` path and a host's call live in one test (a menu run and a
  `run` call against the same queue).
- **every consumer checked**: grep the repository for `CommandManager`, `running` and `open(` users (Prism, the apps,
  the plugin UI, Seq\*'s viewer); each keeps its behavior or is listed in the report as changed.
- **minimal code**: reuse `@molstar/core` (`util/`, `reactive`) before new helpers; `manager.ts` is 490 lines: a run
  queue past what fits goes in its own module; past 800 lines is a question in the report (§module-size).
- **its performance representative**: `run.test.ts` stays under 2 s for `packages/ui/src/commands`; the package's
  gzipped growth within the plan's budget (≤ +4 kB), before and after, in the report.
- **lazy parts awaited**: a test over a lazy command source awaits it before the run it checks.
- **the names**: the code mocks' names as they stand (`RunOptions`, `CommandEffect`); a rename the author picks on
  NAMES's sheet is applied after your merge.

**Where**: a worktree on `struct/ui-now`. Touches `packages/ui/src/commands/`, `components/params/`,
`components/action-footer/`, `components/markdown/` (or a new `components/inline-html/`), `shell/`. Out of scope: every
`@molstar/ui` row not marked **now**, `params-form.tsx` beyond the field error (slice-2's FORMS owns it), the code mocks.
Headers: the root `AGENTS.md` rule (your `@author` after the existing ones, the year range to 2026). Hot files never
touched: `package.json`s (a new `_test/` folder's `"./<dir>/_test/*": null` entry: ask for it), the lockfile,
`.v6/changelogs/`, `breaking-v6-changes.md`, the work folder. A name or behavior past packages.md's rows stops the lane.
Write only in your worktree and your own temporary space. Never touch the network.

**Checks**, each its own command, green only on exit 0 with a non-zero test count: `pnpm test:unit packages/ui`;
`npx tsc -b`; `pnpm lint`; `pnpm format:check`; `pnpm check:workspace`; `npx tsc -p
packages/struct/storybook/tsconfig.json` (the code mocks still compile against the new types). Already red at the base:
name it, don't fix it.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused (report the action
and why; don't work around it).

**Report** (under 600 words): commits; each item with its proof; each check with its exit code and test count;
assertions deleted, skipped or weakened, and every changed expectation with why; every consumer whose behavior changed;
the size before and after; the changelog text and any breaking lines; the hot-file lines you need; what to look at (each
story, light and dark, the gestures); drift, gaps and followups.
