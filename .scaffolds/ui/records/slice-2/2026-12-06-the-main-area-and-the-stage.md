# slice-2: the main area and the stage (2026-12-06)

## Asked

- Gate 0: "Yes, as recommended" (the six questions).
- Beside GATE 1: "we will not be including the layout state in the struct\* session, right ? (we should NOT be doing
  this)"; GATE 1: "Yes, as recommended".
- At GATE 2's look, on Struct\*'s sequence band: "i dont think we need to be this verbose about the panel"; "basically
  we need just tust the "collapse" icon in top right"; the end "aligned with the sequence bar ... customizable depending
  on context?"; "before it took normal space ... in this case it should be taking space"; "semi-transparent background
  and space it only to the chevron?".
- On the type: "when did we change to the font for the panel headers and the "Action buttons" to be this light?";
  "should the description text on the panel use "secondary" font color?".
- GATE 2: "Yes, as recommended". "we left the keys and selection for slice 3?" (yes).
- The fold-back: "Merge all seven" (2026-12-06).

## Decided

- Gate 0 as recommended: the lanes and their order; Struct\*'s moves onto the keeper, bands and `ordered`; the region's
  `top` home and `TopMode` removed with no shim; budgets set at the first drawing lane's merge; `beside` the default
  docking until GATE 2; three lanes at once where they do not overlap.
- The layout is a preference, never in a Struct\* session or snapshot (shell D9; Struct\*'s viewer spec).
- GATE 1 as recommended: the keeper's `onError` and host timers, `windowCorners`, the rest marker, `overridden`'s rule
  for an unknown id, where `ordered` lives; the free rectangle's splitter frame ≤ 0.2 kB (shell D9, D1).
- A band over or pushing is the app's, per band; Struct\*'s sequence band pushes (shell D10; the viewer spec).
- A band's end is its fold only (⋯ when its menu has rows), no box, a see-through ground per button, placed by the view
  (`band.end`) (shell D10).
- Three weights: titles and tabs 500, strong labels 600; `.msui-muted` defined (styles §2).
- GATE 2 as recommended: `beside` stays the default; the lead a column of lines (shell D6); the crowded rule folds the
  column opened last; a band dragged by its title carried to slice-3; Struct\*'s order rules kept beside the shell's.
- The fold-back's B1–B7 merged into `_method/` and the instance's principles; B4 a quick-lane test in the package
  (styles §9).

## Delivered

| Lane | What | Commits | Verified by |
|---|---|---|---|
| KEEPER | `keepLayout`, kept window places and a free corner, a view giving way, `lazyView`, `ordered` and `overridden` | `f18006f32` | a second agent's review (4 bugs fixed); fake-timer tests |
| MAIN | `docking` beside or over, the free rectangle, `contentRect`, focus on press | `592ff6d92` | review (5 fixed); tests failing on the parent |
| PLACEMENTS | `place` (replace, beside, over, off), refusals, Escape for `over`, `PaneLinks`, Move to holding the placement | `cf61f2432` | review (5 fixed); the shell view's size bound set (264 kB) |
| CHROME | the toolbar line and its fits, one-line slots on four insets, `CornerStack`, `relayHover` | `e8fe13671` | review (6 fixed); `test:perf` 0 B a pointer frame; the stage view's bound (225 kB) |
| BANDS | the `band` placement at four edges, over or push, the fit, the fold into a corner stack; the `top` home removed | `02415dd08` | review (5 fixed); medium lane |
| CARRIED | Layouts marks the current layout; a window's keyboard move; narrow widths; dark colours | `28ecac5a8` | review (4 fixed); a Crowded story played at 800 px |
| STRUCT | Struct\*'s viewer on the shell's giving way, `ordered`, `lazyView`, bands and commands; `conditionalTabs` deleted | `782abea81`, `c04383e18` | review (4 fixed); Struct\*'s tests |
| the look at GATE 2 | a band's end only its fold; the sequence band pushes; weights 600/500; `.msui-muted` | `707d0f9fa`, `13b9e1fa9`, `90f7d2923`, `caa1fc0ed` | the authors' look in the viewer; tests |
| FIXES | a toolbar item never presses into nothing; the crowded rule | `6e4348c12` | review (2 fixed); tests |
| FIXES-2 | the novice pass's items | `c63a7f3ee` | review (2 fixed); reproduced in the pane |
| the fold-back | B1–B7; the class test, `msui-list` removed from the package | `0c961ebcf` | the class test; links |

Quick lane 9792, medium lane 1089, type check, lint, format, styles, workspace and the method's checks green on the
merged tree. Sizes: the shell view 260.9 kB (264), the stage view 205.2 kB (225); the free rectangle 112 B on a
splitter frame.

## Learned

- The reviews found 39 bugs in nine lanes whose tests were green, and 18 of their "plausible" items were real: B7
  (send them back as "check and fix if real") merged.
- The authors' look inside Struct\*'s viewer found six items that stories, reviews and the novice pass had missed: B1
  (play the shared parts inside each app before the gate) merged.
- A plan picked an app's mode (`over`) it had never had: B2 (an app keeps its behaviour, recorded before the move)
  merged.
- A weight lowered for titles lightened every strong label a slice later: B3 (the narrowest token) merged.
- A class used by ten callers and defined nowhere: B4, the class test, whose first run found `msui-list` (dead) too.
- A layout write grew 296 B across two lanes with the perf run at exit 0: B5 (a moved row is a finding) merged.
- A merge into a running lane was refused by the permission system; the follow-up branch from the scaffold landed
  cleanly: B6 merged.

## Left open

- Carried to slice-3: a band dragged by its title; Escape on a view over the content before anything has the focus
  (the Escape ladder); submenus' side; a guide over a tool button; `msui-list` in Struct\*'s views and an extension (48
  places, defined nowhere); the allocation guard's exit on a moved row (a check to weigh).
- Kept: Struct\*'s order rules beside the shell's (three differences, a test each).
- Followups: Struct\*'s Home card fading in over seconds (its authors); the sequence band's fold over the ruler's last
  label on hover (accepted).
- `check:workspace`'s registry dump fails (an extension's image not copied by `tsc -b`): not this work's.
- The next session picks up at slice-3's Gate 0 (`execution/slice-3/`).
