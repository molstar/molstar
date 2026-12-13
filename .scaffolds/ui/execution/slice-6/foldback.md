# Fold-back: what slice-6 taught (draft, for the authors)

slice-6 built the canaries of every shared test check, the authors' answers to slice-5's open questions, slice-5's
residue, one announcer in `@molstar/ui` (asked at GATE 1) and the authors' three GATE 1 items (the selection's words,
its clear icon, the queries back); five lanes, each reviewed and re-reviewed. It was the first slice to run slice-5's
fold-back (B1–B4): the canaries, the re-review naming the calls, the main-line merge step (no main-line merge this
slice), design gates planned (Gate 0's nine questions answered before any lane).

Codes: **P** principles, **D** a design, **S** a package `_spec`, **C** a check, **L** the next loop file (and
`_method/`).

## A. What each gate, lane and use found, by kind

| Gate, lane or use | Bug | Missing design | Look | Other |
|---|---|---|---|---|
| the reviews before each merge (5 lanes) and the re-reviews (QUESTIONS, ANNOUNCE, FIXES) | 13 confirmed + about 20 of their "plausible" items, found real | 0 | 1 (the eye drawn pressed against its `aria-pressed`) | 12 of the orchestrator's calls found partly built by a re-review, each fixed |
| the orchestrator (merges) | 1 (a merge conflict hidden by a filtered command: the checks ran on an unmerged tree, the record written with an empty hash) | | | 3 budget raises asked (+2, +2.5, +3) |
| the authors' use (GATE 1) | 0 | 1 (the selection said no place) | 1 (Clear drawn as close) | 1 (v5's queries gone) |
| Gate 0 | | | | 9 questions as recommended |
| the measurements | | | | the shell view +2.7 kB (the announcer about 2 kB, the clear glyph 0.3) |

## B. What this slice taught

1. **A merge's result is read before anything runs on it.** (L)
   - Proposed: after `git merge`, the orchestrator reads its exit and `git status` for unmerged paths before the
     checks and the record; a merge command's output is never filtered to a few lines.
   - Why: a conflict in one test file was hidden by a filtered output; the checks ran on the unmerged tree (11 of 15)
     and the record's findings row was written with an empty commit hash, corrected after.
   - Where: `_method/loop.md`, Each step (merge).
2. **A brief that adds a part on a measured path estimates its size.** (L)
   - Proposed: an item that adds shipped code on a budgeted path (the shell view) names its expected size in the
     brief, from a similar part's figure, and the raise is asked at Gate 0 or the gate, not after the lane.
   - Why: the announcer and its modal rules (about 2 kB) and a glyph (0.3 kB) took the shell view past its budget three
     times in one slice; each raise was asked after the code was built.
   - Where: `_method/brief.md`, Items; `_method/plan.md`, Measurements.
3. **A flake is reproduced by order before it is fixed.** (L, C)
   - Proposed: a test that fails once is run with a seeded shuffle of its folder (`--sequence.shuffle`, the seed in
     the report) until it fails again; its leak is fixed where it is; a flake not reproduced in 20 seeded runs is named,
     not guessed at.
   - Why: two flakes found their causes this way (a menu press left in module state; a wall clock under a 2 ms label
     budget); a third was fixed by its likeliest cause only.
   - Where: `_method/loop.md`, Checks; the instance's AGENTS (Checks).

## C. The earlier fold-backs' rules, checked against this work

- slice-5 B1 (a check proves it can see): built (CANARIES); each canary's bite shown by hand, not kept as a test.
- slice-5 B2 (a main-line merge read for composition): no main-line merge this slice.
- slice-5 B3 (the re-review names the calls): held; it found 12 calls partly built in three lanes.
- slice-5 B4 (design gates before an unattended run): held; no unattended run.
- slice-4 B3 (no budget met by deferral): held; every raise asked, nothing loaded late.
- slice-4 B5 (a real-layout case): ANNOUNCE's screen-reader behaviour not run with a real reader (named in the record).

## D. Not proposed

- A real screen-reader tier: one lane needed it; weigh it when a second does.

## Self-check, on the claim "these proposals make the loop truer to what was built"

1. **Assume it holds.** B1 closes the hidden conflict; B2 moves budget questions before the code; B3 keeps flake fixes
   honest.
2. **What it rests on, negated.** The hidden conflict was a one-off of one command's filter.
3. **The negated world.** Refused: every merge step since slice-1 pipes its output; the same filter would hide the next.
4. **Both held.** A merge read costs one command; carried as a standing tension: the authors' look remains the net for
   what no estimate foresees.

## Questions for the authors left by this close

1. B1–B3 as proposed? (Recommended: merged.)

## Decided by the authors

Decided by the author, 2026-12-07: merged: "Yes, as recommended"

Applied:

- B1: `_method/loop.md`, Each step (merge: its result read first); the instance's AGENTS (Checks).
- B2: `_method/brief.md`, Items (a size estimated for code on a budgeted path); `_method/plan.md`, Measurements.
- B3: `_method/loop.md`, Checks (a flake reproduced by a seeded shuffle); the instance's AGENTS (Checks).
