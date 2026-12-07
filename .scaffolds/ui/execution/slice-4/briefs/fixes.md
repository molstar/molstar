# Lane FIXES: GATE 1's and GATE 2's items

**Model**: strong. **Base**: `ui/scaffold` at the orchestrator's head (`git reset --hard ui/scaffold` first; `git log
--oneline -1` shows this brief's commit or later; stop otherwise). Branch `ui/fixes`. No lane beside you.

**Why**: slice-4's GATE 1 and GATE 2, agreed by the authors 2026-12-06 ("Yes, as recommended"); `fixes.md`'s Open list.

**Read first**: `.scaffolds/ui/execution/slice-4/fixes.md` (Open), `gate-1.md` and `gate-2.md`; the specs of each part
below (legend, list, segmented in the styles spec § 5, tree, toolbar in styles § 10); Struct\*'s viewer spec on its
hosts prompt and its state tree's failed-cell button.

**Items**, each with a test that fails on its parent where it is behaviour or look a test can read (a story's own fix
says how you checked it instead):

1. **A hidden legend entry** (GATE 1 question 3): its mark and label in the muted ink while its eye hides it.
2. **`GroupedList`'s chevron** turned while its row is open (`aria-expanded` true), as `Expandable`'s.
3. **The legend's story** installs the tooltip layer, so a cut entry shows whole on hover there.
4. **A narrow strip while its select loads** (GATE 2 question 6): the strip's line kept inside its box (clipped, as a
   cut strip) for the moment before the select arrives; never past its box.
5. **The cascading eye's story** shows every row (its box fits its tree, or scrolls).
6. **A tree's rows moved back out of a closing fold's clip** get the tree's refocus, as the move in does (`own`): a
   focused row keeps the focus (dom § 7), a test that simulates Chrome's blur and focusout on the move as TREE's did.
7. **`stage/_test/stage-slots.test.tsx`** reads the generated module's CSS instead of injecting a regex-stripped copy,
   so no "Could not parse CSS stylesheet" is printed in its run.
8. **A caption kept whole in a toolbar**: an item can say its caption is never cut (or wraps), every other caption cut at
   240 px as now; the toolbar spec says it. Generic: no app's prompt named in `packages/ui`.
9. **Struct\*'s hosts prompt** ("Allow once: …", GATE 1 question 5) passes item 8's option, so the hosts it lists are
   read whole on a touch screen too; a test on the real toolbar part.
10. **Struct\*'s failed-cell button** (GATE 1 question 4: kept red): a line in Struct\*'s viewer spec, where its state
    tree's button is described, that its `data-state-tree-failed` draws it in the danger ink.

**How**: no app word in `packages/ui` (no Struct\* or Seq\* concept, kind, default or word: the test of a name is a
third app with another domain); a look correction takes the narrowest token; every class defined (styles § 9); a part
that removes the focused element says where the focus goes and its test reads `document.activeElement` after a keyboard
press (dom § 7); a change to what an app draws lists every composition site (a search, in Struct\* and Seq\*) and what
changes there, the app's tests on the real part; a file grown past 800 lines is a question in the report; headers on
new and modified files (the Mol\* header, the year range ending 2026, `@author David Sehnal <david.sehnal@gmail.com>`
added after the existing authors).

**Where**: a worktree on `ui/fixes` (`.claude/worktrees/ui-fixes`). Touches `packages/ui/src/` (legend, list, segmented, tree, stage tests, toolbar, their stories and specs) and, for items 9–10 only, `packages/struct/viewer/` (its hosts prompt and its spec). Hot files never staged:
`pnpm-lock.yaml`, every `package.json` (name the export entries you need in the report), `scripts/workspace/inventory.json`,
`.v6/changelogs/`, `.scaffolds/ui/`. Your own temporary folder `scratchpad/fixes-lane/`, never another's. Write only in
your worktree. Never touch the network. Never start Storybook, a dev server or any server. Never use `git stash`. Never merge another branch into yours. Code, comments,
tests and specs never cite the scaffold (no `.scaffolds/` path, no design file or item names like "C2", no lane or
slice names).

**Checks**, from the worktree's root, each its own command, green only on exit 0 with a non-zero test count; `npx tsc
-b --force` once at the start; every perf or size row past its baseline named in the report:

```sh
pnpm test:unit packages/ui packages/struct apps/struct-viewer packages/seq
pnpm test:medium
npx tsc -b
pnpm lint
pnpm format:check
pnpm -C packages/ui styles:check
node .scaffolds/_method/_checks/file-size.ts --instance .scaffolds/ui
node scripts/workspace/check.mjs
pnpm -C packages/ui test:perf
pnpm -C packages/ui size
```

**Commit as you go**: one commit an item (`git commit -- <paths>`), messages `@molstar/ui: …`, the trailer
`Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>` in its own paragraph at the end.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it).

**Report** (under 450 words): commits; each item with its proof and how its test failed on the parent (or that
it pins what stands); each check with its exit code and test count; every size and perf row; every composition site of a
changed part and what changes there; export entries needed; the changelog text.
