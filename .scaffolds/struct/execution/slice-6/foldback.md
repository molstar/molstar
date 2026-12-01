# Fold-back: what slice-6 taught (draft, for the author)

Slice-6 ran stage 1 (TESTS, PATTERNS-2 + SCENE-FORMS, TESTS-2, SEQUENCE-2 + PLAYBACK), Gate 1 and its fix lane
(FIX-1), stage 2 (EXT-DATA, EXT-ANALYSIS, EXT-PAE: all 12 extensions), stage 3 (HOSTS, V5-GAPS), stage 4 (DOCS), each
merged with a fresh review and the orchestrator's look; and test follow-ups (the DOCS reset, the flakes). MEASURE is the
close's. Each proposed change is one item the author decides: "Proposed: … Why: … Where: …". Where to: **P**
principles, **D** a design, **S** a package `_spec`, **C** a check, **L** the next loop file (and `_method/`).

## A. What each gate, lane and use found, by kind

From `findings.md` and `review.md`.

| Gate, lane or use | Bug | Missing design | Look | Other |
|---|---|---|---|---|
| lane reviews (fresh: 13 lanes, 2 reviews for EXT-ANALYSIS) | ~20 (each lane 0–4; HOSTS 4, EXT-ANALYSIS 3 + 2) + ~45 latent | v5's properties nodes missing from Struct*'s load (no recorded decision) | — | the lanes' own claims that didn't hold: 3 (a diagnosis, a "red on parent", a "no engine change needed" that held) |
| the lanes' own looks | ~8 (ANVIL's lost edit, DNATCO's raw tags, the focus double emit, Light crop, …) | — | — | — |
| the orchestrator's looks and merges | 4 (a stale Seq* digest the scoped checks missed; the DOM leak across files; `hide-controls`' rail; my own TODO's format) | — | 1 (`hide-controls`) | 3 merge conflicts (budgets, the plugin spec) |
| the author at Gate 1 | 6 (the inspector cut short, the crop's logic, the copies' marks, the hover mark, …) | 1 (copies marked as one: hover and selection) | 4 (the second fold, the inset, the tracks' padding, the crop buttons' place) | — |
| the author's calls | — | 8 (Enter picks only; engine fix A; the budget 40 s; v5's properties nodes; red tone; docked pane; the shown background; PDB later) | — | — |

## B. What this work taught

1. **v5's architecture is part of fidelity, not only its features.** (P, D, C)
   - Why: Struct*'s load had dropped v5's model and structure properties nodes when it was rebuilt, with no recorded
     decision. Nothing failed until two extensions (ANVIL, SB-NCBR) needed them: their undo silently didn't reach the
     drawing. Found by a review in stage 2, fixed at the root (the author: "it's kind of a core way mol* works").
   - Proposed: **a v5 parity check of the state tree** (C): a test that loads the same file in v5's plugin and in
     Struct* and compares the trees' transformer chains (kinds and order, not params); a difference is either fixed or
     recorded in the spec with its reason. And in `principles` (P): "a rebuilt part keeps v5's structure where other
     code relies on it; a departure is a recorded decision".
   - Where: `packages/struct/plugin/src/load/_test`, `.scaffolds/principles/` (v5 fidelity).
2. **The scoped checks miss what pins a package from outside.** (C, L)
   - Why: FIX-1 changed a Seq* track's height; `seq/storybook`'s medium test (a card digest) went red on `struct-viewer`
     and no merge's checks ran it: the scope was the touched packages plus the viewer's importers. Fixed in the script
     (`35b992aca`: Seq*'s stories when `packages/seq` changes).
   - Proposed: the scope also takes each touched package's **story and pin packages** (a package's storybook, its
     digests), declared once in `inventory.json` (`pinnedBy`), not special-cased in the script.
   - Where: `scripts/workspace/inventory.json`, `merge-checks.mjs`.
3. **Three lanes at once break the measurements and make flakes look real.** (L)
   - Why: with three lanes and their checks, the load reached 85; 10 tests timed out, all green alone; no lane had a
     clean quick-lane time for half the slice. The flakes fix then found real order and wait bugs (fixed sleeps,
     counted turns) that only showed under load.
   - Proposed: **two lanes at most**; a lane's merge-checks only when `uptime` is under 10 (it waits); the orchestrator's
     merge run on a quiet machine. And in testing rules (P): "a wait counts nothing: it waits on its condition with a
     load-sized budget" (the remaining ~40 counted waits pruned at the close).
   - Where: `_method/loop.md`, `testing/rules.md`.
4. **A review needs an installed worktree.** (L)
   - Why: early reviews ran in detached worktrees with no `node_modules`; they couldn't run a test and judged "red on
     parent" by reading. From EXT-DATA on, the review worktree was installed; two reviews then ran the tests.
   - Proposed: the review worktree is made like a lane's (`install --frozen-lockfile`, the background images), and the
     review runs the lane's new tests on the parent once (a claim checked, not read).
   - Where: `_method/loop.md` › Review.
5. **The browser pane's tabs are shared and capped.** (L)
   - Why: HOSTS couldn't run its look: eight tabs of finished lanes filled the pane; the orchestrator closed them.
   - Proposed: a lane opens at most one tab and closes it at its report; the orchestrator closes a lane's tabs at its
     merge.
   - Where: every brief's How; `_method/loop.md`.
6. **Hot files committed by the orchestrator: every lane, the same steps.** (L)
   - Why: all five extension and host lanes changed manifests, references, the lockfile, `biome.json`; each time the
     orchestrator inspected and committed them on the branch, and resolved the app's budgets at each merge (a conflict
     in every one).
   - Proposed: a lane commits its manifests, references, lockfile (workspace links only) and `biome.json` blocks in
     one commit of their own, listed in the report; the orchestrator checks that commit (no external dependency
     without the author's word). The app's byte budgets move to a file the build reads per entry and a merge adds, not
     two numbers every lane edits.
   - Where: briefs' Where; `apps/struct-viewer/package.json` budgets (C).
7. **A brief's wording can introduce a regression.** (L)
   - Why: FIX-1's brief said "Every chain apart keeps one copy a row"; the lane split apart rows per copy (300 rows on
     1RB8). The review caught it; the brief was wrong, not the lane.
   - Proposed: a brief that changes existing behaviour quotes the spec line it changes and the author's words; anything
     else stays as the spec says.
   - Where: `_method/loop.md` › Briefs.
8. **Messages crossing a lane's report.** (L)
   - Why: twice an approval reached a lane after it had reported; once it reported "held" while the approval was
     queued. The resend worked.
   - Proposed: after a SendMessage, wait for that lane's next notification before concluding; a report that predates
     the message is not its answer.
   - Where: `_method/loop.md` › Lanes.
9. **Rules the lanes broke.** (L)
   - Why: `git stash` once (V5-GAPS), a shell `&` once (TESTS-2); both said so; nothing lost.
   - Proposed: keep them in every brief; a lane's report lists any rule it broke (they did).

## C. What held

- Fresh reviews on every lane: every lane's review found something; the bugs found by review outnumber those found by
  looks two to one.
- The author's decisions in one line each, recorded where they apply (the brief, the spec, the TODO).
- The scoped checks: the quick lane 19–35 s on a quiet machine after TESTS-2 and the flakes fix (budget 40 s).

## D. Decisions (the author, 2026-12-01)

"rest we can use, be concise as always"; B3 changed: "with the 3 lanes: it's only when we run all the perf etc tests for
everything at once". Applied: B1 the rule in `packages/struct/AGENTS.md`, its check (a tree parity test) a slice-7
item; B2 a slice-7 item (`pinnedBy` in the inventory); B3 as "one wide test run at a time" (`_method/loop.md`); B4, B5,
B7, B8, B9 in `_method/loop.md`; B6 in `_method/loop.md` (the lane's own commit), the budgets file a slice-7 item; the
counted waits in `testing/rules.md`.
