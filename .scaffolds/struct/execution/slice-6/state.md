# State: slice-6

Branch: `struct-viewer`   Head: `a57d67688`.

## Where it stands

Slice-5 is closed. Slice-6's `plan.md`, `loop.md` and `checklist.md` are written; nothing has started. Gate 0 passed:
the lanes and stages as listed, all 12 extensions in. TESTS, SCENE-FORMS, PATTERNS-2, TESTS-2, SEQUENCE-2 and PLAYBACK merged; TESTS-2's DOM reset merged (`4de3deab8`). Gate 1's look collected in `review.md` (8 entries, all here); FIX-1 and EXT-DATA merged; EXT-PAE merged (`954982a83`); EXT-ANALYSIS merged (`ed6cd8075`; v5's properties nodes in the load, the author: "yes, add v5's properties nodes .. it's kind of a core way mol* works"); HOSTS merged (`fba902033`); V5-GAPS merged (`bb714dd9f`); DOCS runs (the author: "start DOCS after V5-GAPS merges"; briefed) (the author: "can we start the hosts/v5-gaps in parallel?"; V5-GAPS' AddTrajectory waits for EXT-ANALYSIS' merge) (the author: "start EXT-ANALYSIS after these merge, maybe run PAE in parallel since its just small sonnet lane?"; briefed).

## In progress

- 2026-12-01: DOCS, strong (a fresh agent), `briefs/docs.md`, worktree `.claude/worktrees/docs`.
- 2026-12-01: the quick lane's two flakes (`include-words`, debug helpers' viewer test; 1 in 3 each on a quiet machine) and the waits too tight under load, on TESTS-2's agent, worktree `.claude/worktrees/flakes`.

## Owners

Slice-5's lane agents are cold. PATTERNS-2 and SCENE-FORMS touch what PATTERNS and SHELL built; SEQUENCE-2 what
SEQUENCE built; PLAYBACK what SHELL built (Snapshots): fresh agents, briefed from slice-5's `findings.md` rows.

## Next

1. Gate 0: the author's answers.
2. TESTS' brief (`briefs/tests.md`), run alone; its merge with the budget recorded.
3. On TESTS' merge, PATTERNS-2 and SCENE-FORMS start together (the author: "start PATTERNS-2 and SCENE-FORMS when
   TESTS merges"; briefs written); then TESTS-2 alone (briefed); on its merge SEQUENCE-2 and PLAYBACK start together (the author: "start
   SEQUENCE-2 and PLAYBACK after TESTS-2"; briefed); Gate 1.
