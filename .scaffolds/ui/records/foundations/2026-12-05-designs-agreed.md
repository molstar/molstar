# foundations: the designs agreed (2026-12-05 to 2026-12-05)

## Asked

- Improve `@molstar/ui` as the shared base of every v6 app, with findings from another viewer's work read as input
  only, through the scaffold method: drafts, gate 0a, mocks, gate 0b, then slices.
- Gate 0a: "agree the rest as recommended"; no API change of `@molstar/ui`, Struct\* or Seq\* is a break: "the ui and
  struct is new to v6 .. so we are not breaking anything .. it waas never released".
- Gate 0b, played through the mocks, with remarks folded in the same day: a window from the content's centre and one
  close rule; docking guides; a selection drawn as the row's fill; folds that cost the main area least, the fold
  button last; bands along the content's edges ("we need a more generic concept for "over the canvas" thing"); a view
  that stands alone; Reset layout options; the rail as a target; folded bands taking no room, stacked in an app's
  corner; a window's drag docking only on a guide; type at weight 500, titles 12 px; the rail toggle the app's Home
  icon; the active pane's line optional; chosen views move by default ("only allow say extensions etc to enable it in
  struct*"); Move to instead of a move mode.
- "ok close this and write plan for next slice"; then "we can skip foldback for this. and continue".

## Decided

- Gate 0a's seven questions: 1–6 as recommended; 7, none a break (the authors' words above).
- Gate 0b's 65 questions as recommended, those decided in play as decided; the designs in `design/` (docking, shell,
  menus-and-selection, keys, components). One detail Provisional: which of ✕ and the fold button is last at a
  header's end (shell D2), settled at slice-1's look.
- In the package during the gate: `--msui-weight-strong` 500; a view's title 12/16; the rail toggle shows the Home
  view's icon; `paneMark` off by default, a peer predicate (styles and shell `_spec`s).
- The fold-back: not merged ("we can skip foldback for this").
- One slice planned at a time, each at the close of the one before.

## Delivered

| Lane | What | Commits | Verified by |
|---|---|---|---|
| scaffold, sources, drafts | the instance, four sources, five drafts | `bb344154c` | the instance's checks |
| MOCKS-KEYS, -SELECTION, -DOCKING, -SHELL | the first mocks, each with its jsdom twin | `4e3e6e971`, `64ec71c7d`, `f174cf8e0`, `4a7b6d829` | twins; the authors' play |
| MOCKS-SELECTION-2, -SHELL-2, -DOCKING-2, -BANDS | the second rounds and the bands | `713c6eef1`, `b01b415cb`, `0dddeaf99`, `0d4ef3662` | twins; the authors' play |
| gate 0b plays | join lock, resets and layouts, the rail slot, window drag, Move to, chosen views; fold stack and fade; the shell's type and marks | `f642051b3`, `bca906eb7`, `4ebf28c42` | 129 mock twins; the ui, Struct\* and struct-viewer quick lane (4098 passed); the medium lane |
| gate 0b close and slicing | the designs moved and answered; slice-1's plan | the close's commit | links, principles-ids, designs-in-specs, closed-work, merge-gate |

## Learned

- The authors' plays found more than the lanes' reviews (13 missing designs and 10 looks in twelve plays, against 26
  and 5 in eight lanes), all from a hand on the mock. Four proposals were written (play back at once; a question's
  recommendation in the draft; checks before a gate's package commit; a mock's bugs to the next slice); the
  fold-back was not merged.

## Left open

- Three bugs on `master` (region panes not clamped on `split`/`move`; a folded group of one view lost; a body missing
  after `restore` then a move into a folded group): slice-1's BUGS lane.
- `shell-view.tsx` past its file-size baseline (2285 against 2263): slice-1's SPLIT lane.
- The header's end (Provisional): slice-1's GATE 2.
- The worktrees `.claude/worktrees/ui-mocks-*` to remove.
- C9's jsdom warning: reproduce in a consumer first.
- The next session picks up at slice-1's Gate 0 (`execution/slice-1/`).
