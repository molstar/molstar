# Lane CLIPPING-3: one representations field, clipping's feature split, its design folded

**Model**: strong (a shared field every representation picker uses; a design reconciled). **Base**: `struct-viewer` at
the orchestrator's head (`git reset --hard struct-viewer` first, then `git log --oneline -1` shows `ff9a209d6` or later;
stop otherwise). Branch `struct/clipping-3`. HIST-LOG-2 runs beside you (History, the Log, the legends' words: not
Clipping or Selection's pickers).

**Why**: slice-4's plan, stage 3 (the fix slice, its queue frozen: the author, 2026-11-29, "Yes, as recommended"). The
author, 2026-11-27, with a screenshot of New cuts' Through chips ("cartoon", "ball-and-stick"): "this might not work
very well if there are many representations; and also missing select none/all options". `clipping/index.ts` is 806
lines. CLIPPING-2's section (`execution/slice-2/drafts/clipping.md`) has not been folded into the designs.

**Read first**: slice-2's `briefs/clipping-3.md` (the items as first written) and `findings.md`'s CLIPPING and
CLIPPING-2 rows; `execution/slice-2/drafts/clipping.md`; the viewer `_spec` › Selection, Clipping; the ui forms
`_spec`; the sequence band's chain picker (the pattern to reuse); `packages/ui`'s `ViewPart`, the shared dismissal
rule and disabled options (UI-FIX, merged).

**Items**, a commit at each:

1. **One representations field** (in `@molstar/ui` if generic, else the viewer): closed, a summary ("Cartoon, Ball &
   Stick", "All representations", "2 of 7"); open, a checklist with All and None first, the types by the registry's
   labels (never ids), a search past a few (the chain picker's pattern; reuse it), the shared dismissal rule. Used by New
   cuts' Through, a cut's Cuts through, and Selection's Representations (Color and the other look sections), wherever a
   list of representations is picked. Proof: jsdom tests (All, None, search, labels, the summary at 1, 2, many and all;
   red on the parent), the layout check on Selection with seven representations, LTR and RTL.
2. **`features/clipping/index.ts` split** under 800 lines along its seams (commands, placement, the kept-whole part),
   exports unchanged, no behaviour change. Proof: the clipping tests unchanged and green; exports listed before/after.
3. **CLIPPING-2's section folded into the designs**: what `drafts/clipping.md` decided and the code built goes into
   the design file that owns Selection › Clipping (find it in `.scaffolds/struct/design/`), as rules with their reasons;
   say in the report what you folded and what you left (with why). The draft stays where it is. Proof: the design's
   section; `node .scaffolds/_method/_checks/designs-in-specs.ts --instance .scaffolds/struct` and `links.ts` green.
4. **Specs**: ui's (the field) or the viewer's, the Clipping and Selection sections.

**How**: headless first; v5 fidelity (every v5 clipping option reachable); nothing new in the plugin's minimal spec;
the app's start has about 3 kB left under 4,910,000 B: measure, keep the field lazy where it can be.

**Where**: a worktree at `.claude/worktrees/clipping-3` (made and installed by the orchestrator). Touches the
Clipping section, Selection's look sections' representation pickers, ui's form parts for the field, the plugin's
clipping feature (the split), the design file for item 3 (the one `.scaffolds` write this lane makes). Headers per
`AGENTS.md` (`@author David Sehnal <david.sehnal@gmail.com>`, 2026). Hot files never staged: the lockfile, manifests,
configs, `.v6/`, `packages/struct/TODO.md`, the work folder. Never `git stash`. No network.

**Checks**, each its own command, green only on exit 0 with a non-zero count, every test run with
`--exclude '**/*particle*/**' --exclude '**/*particle*' --exclude 'packages/prism/**'`:
`pnpm test:unit packages/ui packages/struct packages/extensions apps/struct-viewer`; `npx tsc -b`;
`npx tsc -p packages/struct/storybook/tsconfig.json`; `pnpm lint`; `pnpm format:check`; `pnpm check:workspace`;
`node packages/ui/_measure/sizes.mjs`; `node packages/struct/_measure/sizes.mjs`; `pnpm -C apps/struct-viewer build`;
`pnpm check:layout --filter struct-viewer-viewer-selection` (never beside a test run);
`node .scaffolds/_method/_checks/file-size.ts --instance .scaffolds/struct`.

**Commit as you go**: each item committed before the next.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it).

**Report** (under 500 words): commits; each item with its proof and red run; checks with exit codes; sizes; what you
folded into the design; the changelog text; what to look at (Selection › Clipping › New cuts with seven
representations: All, None, a search; Color's Representations).
