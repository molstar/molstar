# Lane FOLDS: what a folded group draws, the header's order, Put back, badges, late views

**Model**: strong (a design's drawn core: four folds, the header, the rail). **Base**: `ui/scaffold` at the
orchestrator's head (`git reset --hard ui/scaffold` first; `git log --oneline -1` shows GATE 1's commit or later; stop
otherwise). Branch `ui/folds`. Beside you: DRAG (`ui/drag`), which owns the new dock modules and the drag's overlay and
adds one delegated pointer listener to the shell's view; you own the frame's header, the rail, folds and their
drawing. Never edit `dock-targets.ts`, `dock-drag.tsx` or the listener DRAG adds; DRAG never edits the header's
markup.

**Why**: slice-1, Stage 3. The layout holds the fold's `by` and the edge containers (LAYOUT); this lane draws what a
fold leaves on screen, as little as it can and never twice (the authors at gate 0b: "the "fold right" composes very
weirdly"; "basically i would like the "canvas" to be the "centerpiece" of the app"; "should the ... menu be to the left
and "collapse" is the "last" thing?").

**Read first**: `.scaffolds/ui/design/shell.md` D2 (all: two kinds of fold, operations, what a folded group draws, the
header's order, ✕ and fold with its **Provisional** line), D5 (badges, the bottom group), D7 (late views), Defaults
(Folds, Edge, Bottom group), Configuration (`bottomFold`); `.scaffolds/ui/design/docking.md` L1, L2 (the close rule);
`execution/slice-1/gate-1.md` (agreed); `packages/ui/src/shell/_spec/README.md` §2, §3.1–3.3, §6, §7. The mocks as the
behaviour to match, never imported: `packages/ui/src/_stories/design/mocks/shell/` (`folds.tsx`, `homes.tsx`,
`frame.tsx` and their twins in `_test/`).

**Items**, a commit at each; each new test shown failing on the parent:

1. **Operations** (D2): `fold(group)` (by the person, from open), `unfold(group, ref?)` (unfolding its column too),
   `rest(group)`, `wake(group)` (the part's own: a `part` fold unfolds at `wake`, a `person` fold does not),
   `reveal(ref)` (hidden or folded, it comes back and is active; a view in a window raises), `toggleFold(group)`;
   `collapse` kept as `fold`/`unfold` by the person (or replaced, its callers moved). Pure where they touch the value.
   Proof: `shell-model.test.ts` (each; `wake` after a person's fold leaves it folded; `reveal` through a folded column).
2. **The right column folds into the rail** (D2): folded, only the rail shows, its buttons the column's views; never a
   strip beside it. A lower group in the column folds to its 32 px header inside the column. Proof:
   `shell-view.test.tsx` (folded: no element beside the rail; a lower group's header only).
3. **The left column folds to its edge** (D2, Defaults Edge): a 28 px strip (`--msui-shell-edge`, add it to styles
   with its spec row), a vertical toolbar of its views' 24 px icon buttons (its lower groups' views too, a hairline
   between groups), each with its badge and its title as the tip; a press on a button unfolds on that view, on the
   strip's empty part unfolds. The stopgap `canFold` goes (gate 1, question 9): every group can fold. Proof: tests (the
   strip, a press, a group of one view at the left folds and comes back).
4. **The bottom group folds to one button** (D2, `ShellOptions.bottomFold: 'rail' | 'handle'`, default `rail`): the
   group's icon (`panel-bottom`, or its active view's) with the sum of its views' badges (a text badge counts 1) and
   their titles in its tip ("Notes · Output, 5"); `rail`: a button in the rail's foot section; `handle`: a small tab at
   the main area's bottom edge, 8 px in from the group's start, the toolbar line's raised pill in the stage's ink. A
   press unfolds on the view shown last; the main area at full height. Proof: tests (both places; the sum; the press).
5. **The header's order and its end** (D2): the title (or tabs), the view's own actions, ⋯ (the view's menu: Fold,
   then the layout rows LAYOUT gated, Remove from layout), then at the outer end the fold button and ✕. ✕ hides the
   open view in place (one close rule); the fold button folds the group. **Provisional** (gate 2): which is last and
   whether a group of one view shows both: give `ShellOptions.headerEnd?: 'close-last' | 'fold-last'` (default
   `fold-last`, the authors' ask) and a story showing both side by side for GATE 2; the option is removed or kept by
   the authors' answer there. Proof: tests (the order; ✕ hides; fold folds) and the story.
6. **Put back** (D2, docking L2): the rail's button menu and ⋯ list the hidden views of that place, each "Put back
   <title>", and `view.show` with the ref; a group whose views are all hidden draws nothing (as LAYOUT left it). Proof:
   tests (✕, then Put back from the rail's menu and from ⋯, back in place).
7. **Badges** (D5): `ShellViewDef.badge?: ReadonlyState<number | string | undefined>` on the tab, the rail button and
   the edge button (`--msui-shell-badge`, 14 px, the accent, at the button's top right); a number read with the title
   ("Issues, 3"). Proof: tests (the three places; the accessible name).
8. **Late views** (D7): `registerViews` after mount places each view at its home by `order`; the group's active view
   stays, a folded group stays folded (its edge or the rail gains the button), a missing home is made at its side
   (never the right by default); the late view is active only when its home is new. Proof: tests.
9. **The spec, the stories, Struct\***: the shell `_spec` (§2's operations, §3.1's header, §3.2's rail and its foot,
   §3.3's folds and the edge, §6 labels, §7 `bottomFold`, `headerEnd`); styles' spec for `--msui-shell-edge` and
   `--msui-shell-badge`; stories `Folds` (by hand, rest and wake, reveal), `BottomFold` (both places), `HeaderEnd`
   (both orders), `Badges`, `LateViews` under the shell's `_stories/`. Struct\*'s viewer and look tests green; a
   changed look reported with why. Proof: the sections' diff; the stories typecheck.
10. **The look**: the stories and the struct-viewer app (`pnpm dev:apps -- struct-viewer` in your worktree) at 1440 and
   800, light and dark, with a real pointer in the browser pane (your own tab): fold and unfold each place, ✕ and Put
   back, a badge. Screenshots under your scratch space; name what you saw in the report.

**How**:
- **host neutral, app neutral**: no app word in `packages/ui`; the bottom's icon `panel-bottom` from the package's
  icons (add it if missing, as the icon folder's rule says).
- **`shell-model.ts` is at ~796**: new operations in their own module (`folds.ts`), the model delegating.
- **reuse** the package's `Toolbar`, `IconButton`, `Tooltip` and the rail's existing button for the edge and the
  bottom's button; the badge one component used in the three places.
- **reduced motion**: a fold's slide, if any, a cut under reduced motion; the main area never resized mid-fold
  (shell D2: a test that its size is unchanged across a fold of a part beside it in `over`, when `over` lands in
  slice-2; here: its size changes once, at the write).
- **headers** on new and modified files (year range 2026, `@author David Sehnal <david.sehnal@gmail.com>`).

**Where**: a worktree on `ui/folds` (`.claude/worktrees/ui-folds`). Touches `packages/ui/src/shell/` (the frame, the
rail, the dock tree's drawing of folds, the model's fold operations), `packages/ui/src/styles/` (two tokens),
`packages/ui/src/components/icon/` (an icon if needed), their tests, stories, specs; Struct\*'s tests where they read
`collapse`. Out of scope: the drag (DRAG), Move to and the resets (MOVE-TO), the mocks, bands and `over` (slice-2).
Hot files never staged: `pnpm-lock.yaml`, every `package.json`, `scripts/workspace/inventory.json`,
`.v6/changelogs/`, `.scaffolds/ui/`. Write only in your worktree and your own temporary space. Never touch the network.

**Checks**, from the worktree's root, each its own command, green only on exit 0 with a non-zero test count:

```sh
pnpm test:unit packages/ui packages/struct apps/struct-viewer packages/seq
pnpm test:medium
npx tsc -b
pnpm lint
pnpm format:check
node .scaffolds/_method/_checks/file-size.ts --instance .scaffolds/ui
```

**Commit as you go**: each item committed before the next (`git commit -- <paths>`), messages `@molstar/ui shell: …`,
ending with `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it).

**Report** (under 600 words): commits; each item with its proof and how its test failed on the parent; each check with
its exit code and test count; changed expectations with why (Struct\*'s especially); the look (what you saw at each
width and theme); the API added; drift; the changelog text.
