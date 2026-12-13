# Lane KEYS: contexts, the Escape ladder, the chord rules public

**Model**: strong. **Base**: `ui/scaffold` at the orchestrator's head (`git reset --hard ui/scaffold` first; `git log
--oneline -1` shows this brief's commit or later; stop otherwise). Branch `ui/keys`. Beside you: SELECTION
(`ui/selection`: a new `selection/` folder); you never edit its files. You own `packages/ui/src/commands/` (not
`components/command-menu/`). `commands/manager.ts` is at about 823 lines: contexts go in a module of their own, the
manager one delegation each.

**Why**: one key meant one thing everywhere, so apps wrote their own dispatchers; Escape's order was each app's; two
apps copied the chord rules (keys K1–K3).

**Read first**: `.scaffolds/ui/design/keys.md` (all); `packages/ui/src/commands/_spec/README.md` § 6 (6.1–6.6);
`packages/ui/src/shell/_spec/README.md` § 4 (the dismissal rule, the Escape ladder); the code: `commands/keymap.ts`
(`Keymap`, `KeyIndex`, `scopeOf`, `typesText`, `usesKeys`), `commands/keys.ts` (`chordId`, `chordFromEvent`),
`commands/manager.ts`, `commands/help-view.tsx`, `commands/keys-model.ts`, `shell/placements.ts` (`EscapeRung`,
`overRung`), `components/popover/dismiss.ts`. The mock, as a reference only (never import it): `packages/ui/src/
_stories/design/mocks/keys/` (`contexts-model.ts`, `ladder-model.ts`, `_test/keys.test.tsx`).

**Items**, a commit at each; each new test shown failing on its parent:

1. **Contexts** (K1): `manager.contexts` with `enter(id): () => void` and `active: ReadonlyState<readonly string[]>`
   (the last entered first; entered twice active once, leaving at its last undo); a command's `context?: string`; the
   resolution element scopes nearest first, then contexts last-entered first, then global; `yields: true` hands on to
   the next, else a `blocked` outcome (a chord taken, a plain key left). The per-key index keyed by context; a keydown
   reads the active contexts once. Proof: tests, the mock's twin cases ported.
2. **Conflicts, shadows and Help** (K1): two commands on one key in one context a conflict; a context's key a global
   one has a shadow; Help lists a key once with each context's command under it, `contextTitle(id)`; no context
   registered, no captions. Proof: tests (`keymap.test.ts`, `help-view.test.tsx`).
3. **The Escape ladder** (K2): `escapeLadder(root, rungs)` in `commands/escape.ts`, the shared `EscapeRung` type moved
   there (the shell's `overRung` imports it), after the dismissal rule and a field's own Escape
   (`data-msui-escape`); `say` names the rung run. And slice-2's carried item: **Escape removes a view over the content
   before anything in the shell has the focus** (the shell's own `over` rung heard at the document when the focus is
   on `body`). Proof: tests, that one failing on the parent.
4. **The chord rules public** (K3): `parseChord(id)` (the inverse of `chordId`, round-trip over every chord the
   keymap's tests use) and `fieldKeepsChord(event)` (undo, redo, select all, copy, cut, paste kept by a text field),
   exported from `commands/keys`; the keymap's private copy becomes that function. Proof: tests.
5. **Performance**: `commands/_test/contexts.quick.ts` on the shared harness: a keydown with two contexts active 0 B
   warm. Proof: `pnpm -C packages/ui test:perf` with its row; its baseline added with the reason.
6. **The keys mock deleted** after every twin case of `mocks/keys/_test/keys.test.tsx` has its built equivalent;
   a story under `commands/_stories/` playing two contexts sharing Space, a yielding command, Help's row and a ladder of
   three rungs, its controls through the real keymap. Proof: the twin list in your report; the story.
7. **The spec**: commands § 6.1, 6.2, 6.4, 6.5, 6.6; shell § 4 (the ladder after the dismissal rule). Proof: the diff.

**How**: no app word in `packages/ui`; labels through the existing label objects; headers on new and modified files
(year range 2026, `@author David Sehnal <david.sehnal@gmail.com>`). Struct\*'s copies are not moved here (STRUCT's
lane); its tests stay green.

**Where**: a worktree on `ui/keys` (`.claude/worktrees/ui-keys`). Touches `packages/ui/src/commands/`,
`shell/placements.ts` (the import), the shell's Escape for the carried item, the keys mock folder, the perf baseline.
Hot files never staged: `pnpm-lock.yaml`, every `package.json` (name export entries you need in the report),
`scripts/workspace/inventory.json`, `.v6/changelogs/`, `.scaffolds/ui/`. Write only in your worktree and your own
temporary space. Never touch the network. Never use `git stash`.

**Checks**, from the worktree's root, each its own command, green only on exit 0 with a non-zero test count; `npx tsc
-b --force` once at the start:

```sh
pnpm test:unit packages/ui packages/struct apps/struct-viewer packages/seq
pnpm test:medium
npx tsc -b
pnpm lint
pnpm format:check
node .scaffolds/_method/_checks/file-size.ts --instance .scaffolds/ui
node scripts/workspace/check.mjs
pnpm -C packages/ui test:perf
```

**Commit as you go**: each item committed before the next (`git commit -- <paths>`), messages `@molstar/ui commands:
…`, ending with `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it).

**Report** (under 400 words): commits; each item with its proof and how its test failed on the parent; the API added;
each check with its exit code and test count; every perf row past its baseline; export entries needed; the changelog
text.
