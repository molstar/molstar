# Lane FIXES-2-ESCAPE: Struct\*'s Escape takes the ladder's rule

**Model**: strong. **Base**: `ui/scaffold` at the orchestrator's head (`git reset --hard ui/scaffold` first; `git log
--oneline -1` shows this brief's commit or later; stop otherwise). Branch `ui/fixes-2-escape`. Alone.

**Why**: decided by the authors, 2026-12-06, "Just clear the text": an Escape in a search field with text clears the
text only; a second Escape (the field empty) reaches the viewer's order and ends the tool. `@molstar/ui`'s fields now
take their own Escape on the field (params § 2, the text input), so Struct\*'s branch that ran its rungs on a claimed
field's Escape (`viewer.tsx`, `unladdered`, the `claimed` case) no longer hears one.

**Read first**: Struct\*'s viewer spec (`packages/struct/viewer/_spec/README.md`, Escape's one order, the lines on "An
Escape the ladder leaves ... asked whether the ladder's rule is taken"); `packages/struct/viewer/src/viewer.tsx`
(~560–590); `packages/struct/viewer/src/_test/escape-order.test.tsx`; ui's `components/text-input/text-input.tsx` and
the params spec § 2.

**Items**, each with a test that fails on its parent:

1. **The claimed case goes**: `unladdered` keeps an IME-ending Escape's case (runs the rungs, as now) and drops the
   `data-msui-escape="own"` case. The spec's sentence says the ladder's rule is taken for a field's own Escape (decided
   by the authors), the "asked" wording removed.
2. **Tests on the real fields**: in `escape-order.test.tsx`, replace the raw `<input data-msui-escape="own">` case with
   Struct\*'s own search field (the scene view's or the state tree's, a `TextInput search`) and the params form's text
   field (a snapshot's Name): with text or a draft and a tool on, one Escape clears or reverts and the tool stays; a
   second ends the tool. An IME-ending Escape still ends the tool.

**As it behaves now** (B2): every other Escape in the viewer stays; a difference you find is asked through the report,
never changed.

**How**: headers on new and modified files (year range 2026, `@author David Sehnal <david.sehnal@gmail.com>`).

**Where**: a worktree on `ui/fixes-2-escape` (`.claude/worktrees/ui-fixes-2-escape`). Touches `packages/struct/viewer/`
only. Hot files never staged: `pnpm-lock.yaml`, every `package.json`, `scripts/workspace/inventory.json`,
`.v6/changelogs/`, `.scaffolds/ui/`. Your own temporary folder `scratchpad/fixes-2-escape-lane/`. Write only in your
worktree. Never touch the network. Never use `git stash`. Never merge another branch into yours.

**Checks**, from the worktree's root, each its own command, green only on exit 0 with a non-zero test count; `npx tsc
-b --force` once at the start:

```sh
pnpm test:unit packages/ui packages/struct apps/struct-viewer packages/seq
pnpm test:medium
npx tsc -b
pnpm lint
pnpm format:check
node scripts/workspace/check.mjs
```

**Commit as you go**: one commit an item, messages `Struct* viewer: …`, the trailer `Co-Authored-By: Claude Opus 5.5
<noreply@anthropic.com>` in its own paragraph at the end.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it).

**Report** (under 250 words): commits; each item with how its test failed on the parent; each check with its exit code
and test count; the changelog text.
