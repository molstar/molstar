# slice-3: menus, selection and keys (2026-12-06)

## Asked

- Gate 0: "Yes, as recommended" (the eight questions). GATE 1: "Yes, as recommended".
- At GATE 2's look, a bug: "when i select something (e.g. range) and right click and then choose color, it will only
  color the single residue. / same problem with "show as""; "the same thing with focus: if there is a selection, i
  would expect the selection gets focused".
- On the notices: "i wonder if clicking the toasts outside the "restore" button should make them disappear? or add X
  button next to the restore?"; "would work with toasts with undo as well".
- On focus: "yes, as you recommend" (clicks and double-clicks stay on the thing picked; a scene node's Focus follows
  the selection). On the scale bar under a notice: "Stage keeps it clear".
- After the novice pass: "Actions drop words first"; on Struct\*'s search field's Escape: "2nd esc ends the tool?",
  then "Just clear the text". "go on with the measurements"; "Go on with FINALIZE"; the fold-back: "Merge all five".

## Decided

- Gate 0 as recommended: the lanes and their order; Struct\*'s moves (its menus onto `ContextMenus`, its Escape onto
  `escapeLadder`, its chord rules onto the exported ones), each as it behaved; its bar onto `SelectionBar` with a look
  difference asked at GATE 2; the size bounds re-set at the first drawing lane's merge; three lanes at once.
- GATE 1 as recommended: a context's rank rule and Help's fold, the page's Escape to the last-used shell, the field
  chords (keys K1, K2; shell D4); `headless models` and `commands alone` re-set at 220 and 193 kB.
- GATE 2 as recommended: the selection bar's gaps (a toolbar, its actions described, its menu's side), the field rule
  keeping Mod+Shift+V, five look items; Struct\*'s bar and field chords on the shared parts.
- A right-click inside the selection opens the selection's menu, a narrow step to the thing's own; clicks and
  double-clicks stay on the thing picked; a scene node's Focus follows the selection (the authors; Struct\*'s spec).
- A notice with an action has a ✕; a press elsewhere on it does nothing (status spec).
- The stage keeps an app's canvas overlay clear of its bottom row (`StageModel.setOverlayBox`; stage spec).
- Short of room, the selection bar's actions drop their words before its count is cut (status spec; menus and
  selection, M3).
- A field's own Escape is the field's: a search with text clears it, a draft reverts, the next Escape goes on
  (params spec; Struct\*'s viewer spec, "decided by the authors").
- The fold-back's B1–B5 merged into `_method/`, the instance's principles and the dom spec.

## Delivered

| Lane | What | Commits | Verified by |
|---|---|---|---|
| SELECTION | `ListSelection` over a port, `fromPointer`, `fromKey`; `PickPath` | `80180607a` | review (4 fixed, 2 plausible real); `list-selection.quick.ts` |
| KEYS | key contexts, `escapeLadder`, `parseChord`, the field chords | `a7c58cb6b` | review (3 fixed, 4 plausible real); `contexts.quick.ts` 0 B warm |
| MENUS | `ContextMenus` by kind, routes, the title row's widen and narrow, `flyoutSide` | `9f5dee4d2` | review (3 fixed, 6 plausible real); the shell view's bound set (291 kB) |
| BAR | `SelectionBar`, find sources, `Breadcrumb` | `63d15a5f9` | review (5 fixed, 5 plausible real) |
| LISTS | a list's selection in `Tree`, `VirtualList`, `OptionList`; `RowHover` | `14d95a0d3` | review (3 fixed, 5 plausible real); `hover.quick.ts` 0 B |
| MOCK | the selection mock's twins held by the built tests; the mock deleted | `47eaeb866` | the orchestrator's read |
| CARRIED | a band's view dragged by its fold; the guides clear of the stage's chrome | `b8e550ea9` | review (3 fixed, 4 plausible real); played at 800 px |
| STRUCT | Struct\*'s menus, Escape and chord rules on the shared parts; `msui-list` gone | `c135f82fa` | review (2 fixed; three unasked changes reverted and asked); Struct\*'s before-tests |
| FIXES-STRUCT | the selection's menu; nine rows; a node's Focus on the selection | `bbf3fb35f` | review (5 plausible real); the authors' report reproduced |
| FIXES-UI | GATE 2's items; a ✕ on a notice with an action; the stage's overlay box | `2d50dc167` | review (1 fixed, 3 plausible real) |
| FIXES-STRUCT-2 | Struct\*'s bar on `SelectionBar`; the field chords; its Restore ✕; the scale bar declared | `f1e72c0da` | review (2 found, 2 plausible real); played in the viewer |
| the novice pass | 37 findings over the stories and the viewer | `92ea6152e` | 9 reproduced in the pane by the orchestrator |
| FIXES-2-UI | the focus after a ✕ and a step; a field's Escape; the bar's yield order; story files checked | `f048eb3aa` | review (2 fixed, 4 plausible real) |
| FIXES-2-STRUCT | a snapshot's Remove keeps the focus; names and keys never repeat | `62ce83d66` | review (3 plausible real) |
| FIXES-2-ESCAPE | Struct\*'s Escape takes the ladder's rule | `58bbf3c1c` | the orchestrator's read; played in the viewer with Measure on |
| the fold-back | B1–B5 | `fcd52ae6a` | the method's checks |

Quick lane 10066, medium lane 1091, perf 24, type check, lint, format, styles, workspace and the method's checks green
on the merged tree. Sizes: the shell view 265.7 kB (291), commands alone 189.9 kB (193), headless models 217.1 kB
(220), the stage view 207.5 kB (225); a keydown with contexts 0 B warm; a selection's extend over 100k rows one `set`,
800 044 B, the ids array it passes.

## Learned

- The reviews found 28 bugs in lanes whose tests were green, and 43 of their "plausible" items were real: slice-2's
  B7 held.
- Six parts dropped the focus to the page when they removed the focused element: B1 (a removal says where the focus
  goes, dom spec and principles) merged.
- A design API built in the package (the selection's menu) was never wired in the app, and the authors found the
  bug: B2 (each design API names its adopter in the plan) merged.
- A shared part's change reached an app behind a test on a stand-in element: B3 (every composition site listed; app
  tests on the real parts) merged.
- Four story files drew as broken stories: B4, the check built in FIXES-2, kept.
- A budget counted what the API cannot avoid: B5 (a budget names what it counts) merged.

## Left open

- Carried to slice-4's plan: app words left in the status line's tests, stories and spec; the command menu's
  announcement test waiting on real time; the allocation guard's exit on a moved row (a check to weigh).
- Filed in `packages/struct/TODO.md` (Viewer followups): the empty scene search's Escape doing two things; the
  Snapshots tests' shared scenario; the scale bar's geometry copied from graphics; a remove notice's time; the menu
  titles' words, the command search's matches, a node's Focus (for Struct\*'s authors); a flaky inspector test.
- `commands alone` within 3.1 kB and `headless models` within 2.9 kB of their bounds.
- slice-2's record carries two citations the principles check reads as malformed (written before that check ran at
  closes); left as written.
- The next session picks up at slice-4's plan (components).

## Self-check

- Claim: B1 and B3 make the principles truer to what was built. Integrated: the focus rule in the dom spec beside
  `keepFocus`; an app's behaviour kept through a shared part's change, not only a move. Standing tension: a lane that
  lists composition sites still cannot see an app's untested behaviour; the in-app play before each gate remains the
  net.
