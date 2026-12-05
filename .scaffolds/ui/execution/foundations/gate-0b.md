# Gate 0b: the mocks played, the drafts agreed

The mocks are on `ui/scaffold`, in `packages/ui`'s Storybook under `UI/Design/Mocks/` (each light and dark, each with
a jsdom twin: 129 tests). Play each, then answer the questions; each has a recommendation, and the
answers go into the drafts before they move to `design/`.

| Mock | Stories | Draft |
|---|---|---|
| Docking | DragTab, DragGroup, Region, MoveTo, LockedAndUndo, Touch, Close, StandsAlone, ResetAndLayouts, Chosen | [docking](../../design/docking.md) |
| Shell | Docking, Folds, ToolbarLine, Placements, Homes, Slots | [shell](../../design/shell.md) |
| Selection | Grammar, SelectionBar, ContextMenu, FindMode, BreadcrumbCut | [menus-and-selection](../../design/menus-and-selection.md) |
| Keys | Contexts, Help, Ladder | [keys](../../design/keys.md) |
| Bands | Edges, Stacked, OverOrPush, FitAndSize, ChromeAndFold, Hover, ByDrag | [shell](../../design/shell.md) D10 |

## Agreed (2026-12-05)

The authors closed the gate: "ok close this and write plan for next slice". Every question below is taken as
recommended, the ones answered or decided in play as answered; the answers are in the designs, which moved from
`drafts/` to `design/` ([docking](../../design/docking.md), [shell](../../design/shell.md),
[menus-and-selection](../../design/menus-and-selection.md), [keys](../../design/keys.md),
[components](../../design/components.md)). Where a recommendation differed from the draft's text, the text changed:

- 3: a split above the rail's group makes a lower group under it (docking L3).
- 4: the spoken targets "Above Notes", "Below Notes", "Files and 2 more" (docking L3).
- 6: a window floated when its old group vanishes takes its rectangle after the layout write (docking, edge cases).
- 8: an order of yielding per line; `topRight` scrolls, never cuts (shell D6).
- 12: `beside`'s 40 % of the free rectangle (shell, Defaults).
- 13, 14, 33, 35, 37: the folded column lists its lower groups' views; a late view active in a new home only; the
  handle 8 px in, the raised pill; a text badge counts 1; a reset keeps `docking` and late views at their homes
  (shell D2, D7, D11).
- 22: a refused context key: a chord taken, a plain key left (keys K1).
- 26–29: find's active row lit, not picked; Tab rings the last selected row; a pointer press hides the ring; a
  pointer-opened menu rings no row (menus-and-selection M2).
- 17: plurals through `Intl.PluralRules` (menus-and-selection, Defaults).
- 39, 41: ✕ hides the open view in every group, the rail's too; folding is the group's (shell D2). The mock's rail
  group still folds on ✕; the built shell follows the design.
- 45–49, 51, 53: the bands' stacking, colour, sizes and cap; Hide in place in a band's menu (shell D10).
- 52: the content's compass, beside guides 40 px and band guides 80 px from its centre (docking, Defaults).
- 63: chosen views move, the default (docking L1, Defaults, Tensions).

Left **Provisional**, settled at slice-1's look with the authors: which of ✕ and the fold button is last at a
header's end, and whether a group of one view shows both (shell D2: the authors asked for "collapse" last; ✕ was last
in every frame when played).

## Bugs the mocks found on `master` (slice-1 fixes them whatever the gate decides)

1. **The region's panes are not clamped on `split` and `move`**: two region panes at their default size left the
   content 0 px tall in a 440 px main area (the clamp runs only on `resize` and `setArea`).
2. **A group docked left of the main area vanishes** when its open tab is pressed (it folds with no strip to fold
   to) and nothing brings it back, as does any folded group of one view that is not the rail's: the edge fold (shell
   D2) answers it.
3. **A view moved into a folded group after a `restore` shows its header without its body**: `restore` a layout with
   a view in the region and the right group folded, then `move` the view into that group (it unfolds): the frame has
   its title and no rows. Without the `restore` first, the body shows.

## Played by the authors (2026-12-05), folded into the drafts

The docking mock, played: "once docked "over the content", i can no longer move the "dialog" around"; "when i docked
it to the very bottom and closed, it went fully away. so this is not consistent behavior"; "the left panel is missing
border on the right"; the bottom dock not registering under the cursor; "we need to be better about indicating where
you can dock … the "gray transparent panels" on the side aren't really all that good". Folded into
[docking](../../design/docking.md): a drop on the content's centre makes a window, `over` a menu placement only (L2); a
moved view's place is its home, ✕ hides it there and Put back returns it, in every place (L2); the docking guides
(a compass of pictograms over the group or the content, edge guides, outlines from the drag's start, a labelled
preview) and the hit order (an edge band wins over the group under it) (L3, L4); a hairline on every docked part's
main-area side (Defaults). The docking mock's second round (MOCKS-DOCKING-2) plays them. Question 1 below is answered
by it (MOCKS-DOCKING-2, merged `0dddeaf99`).

The selection mock, played: "the UI for the selection isn't really very nice .. e.g. with how the "borders
compose"": per-row boxes doubled where members met and fought the parent's edge. Folded into
[menus-and-selection](../../design/menus-and-selection.md) M2 (how a selection is drawn: the picked row's fill only,
contiguous members one block, a lit row the hover step, the focus ring on one row); MOCKS-SELECTION-2 plays it.

The shell mock, played: "the "fold right" composes very weirdly" (a strip beside the rail repeating its buttons);
"for the bottom fold .. should this collapse into a single icon instead? basically i would like the "canvas" to be the
"centerpiece" of the app". Folded into [shell](../../design/shell.md) D2 (what a folded group draws: the right column into
the rail, the left to its edge, the bottom to one button in the rail's foot or a handle, `bottomFold`); MOCKS-SHELL-2
plays both places for the bottom's button. And: "should the ... menu be to the left and "collapse" is the "last"
thing?": yes (D2, the header's order: ⋯ before the fold button, which is last; the menu holds the layout rows).

## Questions

### Bands (shell D10, asked by the authors at gate 0b: "we need a more generic concept for "over the canvas" thing
(even though its a separate panel) like for the "sequence" in the viewer")

30. A band replaces the region's `top` home and its `TopMode` (no other kind of part over the content's edge).
    **Recommended**: yes.
31. A band's default `over` (the content keeps its size, centres beside it) with `push` the other value. **Recommended**:
    yes.
32. The content's compass gives each edge a band guide outside its split guide. **Recommended**: yes.

### Bands, the mock (MOCKS-BANDS)

45. At one edge, pushing bands lie nearer the edge than bands over the content. **Recommended**: yes (the mock).
46. Corners: top and bottom bands take the full width, left and right ones the height between them. **Recommended**:
    yes.
47. A pushing band keeps the canvas's colour and ink, with a hairline. **Recommended**: yes.
48. A kept size from one 24 px line up to the cap, larger than the content allows. **Recommended**: yes.
49. The 0.4 cap of the whole main area, not of what other bands leave. **Recommended**: of the whole.
50. A folded band over the content keeps its fade. **Answered** by the authors' play (a folded band "still taking
    vertical space"; "same thing for horizontal space"): folded, a band takes no room, one icon button at its edge
    brings it back, no fade (shell D10).
51. A moved band goes last (farthest from the edge) in its new edge's stack, with a "Nearer the edge" row.
    **Recommended**: yes.
52. The compass's band guides 80 px from the centre, the beside guides 40 px. **Recommended**: as the mock, met with the
    docking compass in the slice.
53. Remove sends a band to the side panel. **Recommended**: no: Remove hides it in place (L2's one close rule), Put back
    returns it.
54. A band's hover relayed once a frame, its label the band's own words. **Recommended**: once a frame (`relayHover`
    coalesces); the words are the band's content's.

### Shell, round 2

33. The bottom's handle 8 px in from the group's start (the line's inset). **Recommended**: as the mock.
34. The handle drawn as the toolbar line's raised pill. **Recommended**: yes, in the stage's ink.
35. A badge sum counts a text badge as 1; the name reads "Notes · Output, 5". **Recommended**: yes.
36. ⋯'s menu without "Dock …" (Move… covers it). **Recommended**: keep Dock right as a short way, as the shell has it.
37. Reset layout keeps the docking option and the late views at their homes. **Recommended**: yes (late views at their
    homes, D7).
38. A rail button's press on an open column: reveal (no fold). **Recommended**: fold, as the rail does now (shell › 3.2):
    the open view's button folds its column.

### Docking

1. Over the content's centre is the `over` zone, so a window comes only from a drop outside the shell. Keep, or keep
   a window zone in the content's middle and `over` only by menu? **Recommended**: keep `over` on the centre only for
   a view whose placements allow it; for the rest the centre floats a window.
2. The rail covers the shell's right edge band: the band sits under the rail's last button. **Recommended**: as the
   mock.
3. A split above the rail's group makes the new view the rail's group. **Recommended**: no: a split above the rail's
   group makes a lower group under it in the column; the rail's group stays.
4. Spoken targets: "Above Notes", "Below Notes", a group "Files and 2 more". **Recommended**: as written here.
5. One view over the content at a time, a second sending the first back. **Recommended**: as the draft (D4).
6. A window floated when its old group vanishes lands off its preview. **Recommended**: a bug of the build to fix: the
   window's rect is taken after the layout write.
7. Unfolding a folded part on hover during a drag (500 ms) was not played. **Recommended**: keep it in the draft; the
   build's mock plays it at the slice's look.

### Docking, round 2

39. The rail's own group keeps the shell's rule (✕ folds it to the rail) instead of hiding the view. **Recommended**:
    no: one close rule (L2), ✕ hides the view in the rail's group too; the rail's button folds.
40. A group whose views are all hidden draws nothing; Put back is the only way back. **Recommended**: as the mock (the
    rail's button menu and ⋯ list hidden views).
41. ✕ on a tabbed group hides its open view only. **Recommended**: yes (✕ is the view's).
42. Refused guides greyed, `no-drop`, a drop there moves nothing (a window's splits, a lone view's own splits, a crowded
    group, its own group's join). **Recommended**: yes.
43. Edge labels: "New group at the left", "Join the bottom group", "New column at the right". **Recommended**: as the
    mock.
44. The right edge guide over the rail at mid-height. **Answered** by the authors' play ("it's not very apparent you can
    dock something to the rail on right"): the rail gets its own guide, a slot under its last view button shown for
    the whole drag, and the right edge guide moves inside the rail (docking L3).
59. The rail's slot under its last view button, the rail outlined, its labels "Into the rail, …". **Recommended**: as
    the mock.

55. A view's `moves.join: false` (docking L1, asked by the authors: "how do we distinguish tab and non tab
    panels?"): it never shares a group, both ways, its refused joins greyed with the reason ("Plot stands alone"); the
    mock's `StandsAlone` story. **Recommended**: yes.

60. A window's header drag moves the window with the pointer and docks only on a guide; a drop elsewhere leaves it
    there, Escape puts it back (docking L4, the authors: "it will try to dock immediately"). **Recommended**: as the
    mock.

61. Move to › in a view's menu replaces the move mode: every place a drag offers, in words, the active row previewed,
    a forbidden one greyed with its reason (docking L5, the authors: "going to the move mode is a bit confusing").
    **Recommended**: as the mock.
62. A view's title at 12 strong, as a tab (styles › Sizes by role, the authors: "the size is bigger?"). **Recommended**:
    yes (done in the package).

63. Chosen views move: `ShellOptions.moves` defaults to `chosen`, a view moving only when it opts in
    (`ShellViewDef.moves`); in Struct\*, the views extensions contribute (docking L1; the authors: "i would default to
    chosen actually, and only allow say extensions etc to enable it in struct*"). **Decided** by the authors; the mock's
    `Chosen` story.

64. A folded band's button joins one corner stack in the stage's chrome layer (over the bands and their fades), the
    corner the app's (`band.foldTo`, default top right), its own parts stacking there too (shell D10, D6; the authors:
    "this needs to be a stackable area ... controllable by the app"). **Recommended**: as the mock.
65. An over band's fade: 8 px from 70 % of the canvas's colour (was 24 px, full; the authors: "a lot more subtle").
    **Recommended**: as the mock.

### Resets and named layouts (shell D11, asked by the authors: "should we also have "Reset layout" option(s)?")

56. Reset layout is one undo step ("Layout reset", Undo puts the layout back), not a clear of the undo.
    **Recommended**: yes.
57. Reset location: one view back at its place in the default layout, the rest kept, in the view's menu (a lone view's
    header's right-click too); greyed when it is at its place. **Recommended**: yes.
58. Named layouts from the app (`ShellOptions.layouts`, the first the default), in ⋯'s Layouts › and the command menu;
    no layouts saved by a person yet. **Recommended**: yes; "Save layout as…" later on the same list.

### Shell

8. Do slots on different lines rank in one yield order, and does `topRight` yield? **Recommended**: an order per line;
   `topRight` never cuts, it scrolls in its own column (stage › 2).
9. The line's compact fit by the stage's width or the free width? **Recommended**: the free width (what the line has).
10. A crowded line where the chip and one menu do not fit: **Recommended**: the columns give way first (`MinMainSize`,
    shell › 3.3), the line never wraps.
11. A beside view changing side: slide or cut? **Recommended**: slide.
12. `beside`'s 40 %: of the free rectangle or of the region? **Recommended**: of the free rectangle.
13. A folded column's edge lists its lower groups' views too. **Recommended**: yes, a hairline between groups.
14. A late view that makes a home: active? **Recommended**: yes when the home is new (nothing else to show); no in an
    existing group (D7).

### Menus and selection

15. Can a shape on the canvas be a member itself, or does it select its item? **Recommended**: the app's: the grammar
    takes keys; which keys a surface picks is the app's (no change to the draft).
16. A selected group lights its items softly without selecting them. **Recommended**: as the mock (the app decides
    membership).
17. Words: "2 files" for one kind, "3 selected: 2 files, 1 folder" mixed. **Recommended**: as the mock, plurals through
    `Intl.PluralRules` in the labels (the mock's "1 items" is fixed).
18. Split the stories into Selection, ContextMenu and Find as the draft named them? **Recommended**: one topic, as the
    mock (they share one selection).
19. The title row's widen and narrow buttons were injected; `openContextMenu` gains a title-row slot. **Recommended**:
    yes (M1).

### Selection, round 2

26. Find's active row (the combobox's active option) takes the selected fill (`aria-selected` follows it); it is lit,
    not picked. **Recommended**: the hover step.
27. Tab into a list rings its first row when there is no cursor. **Recommended**: the last selected row, else the first.
28. After a pointer press the ring hides and the cursor stays on the pressed row, so the arrows move from it.
    **Recommended**: as the mock.
29. The package's context menu rings its first row when opened by the pointer. **Recommended**: no ring on a pointer
    open (the menu takes the focus without `:focus-visible`), the first row ringed from the keyboard only.

### Keys

20. With two contexts active, the last entered wins. **Recommended**: yes (as the draft).
21. A yielded command in the log line. **Recommended**: the status says only what ran.
22. A refused context key on a plain key (an arrow): taken (the mock) or left (commands › 6.1's rule)? **Recommended**:
    left, as commands › 6.1: a plain key that cannot run is not taken, so the next rung hears it.
23. The ladder listens on the app's root. **Recommended**: yes (only the focused app reacts).
24. Escape with no rung active: silent. **Recommended**: silent, as the draft.
25. Help's context caption a row or a heading? **Recommended**: rows, as the mock.

## Then

The slicing wrote slice-1's plan (`execution/slice-1/`: the shell's split, the three bugs above, the layout, folds,
the drag, Move to and the resets).
