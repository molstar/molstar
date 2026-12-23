# Plan: the shared UI made independent and composable, with the core and Seq\* needs

One branch, one pull request against `origin/master`, ordered by dependency. The evidence for every
line is in the readers’ reports in `reports/`: `ui-a-shell-stage.md`, `ui-b-commands.md`, `ui-c-components.md`,
`ui-d-apps-runtime.md`, `core.md`. Where two of them disagree, this file decides.

**The principle** (the maintainer): "things should be composable and packages/ui should be independent library". Two tests
for every part: can an app of another domain take it alone; does it know an app's words, defaults or concepts.

**Done means**: Struct\* and Seq\* run on the new library in the same change; every existing test passes; pictures of both
before and after were compared and each difference is one of those named under "Seen"; both were tried by hand; the specs
and designs say what the code does; the message of the pull request is drafted for the maintainer. Nothing is pushed.

## Stage 0: before anything moves

- Pictures of Struct\* and Seq\* (the ten-minute list, `ui-d-apps-runtime.md` section 8) in each theme, kept outside the repository.
- The measures before: `_measure/sizes.mjs`, what one entry loads (`ui-d` 1.2), a menu's opening time, a long list's scroll.
- A failing test for each bug found by reading: first tap on a compact tab (`compact-view.tsx:147`), a hidden strip placed
  again (`layout-move.ts:54`), preset values dropped (`manager.ts:431`), a whole word tied with scattered letters
  (`match.ts`), "nothing found" not shown (`find-mode.tsx:129`), a key listener left behind (`menu-routes.ts:133`), Seq\*'s
  accent in two themes, `Plus` or `+` in `aria-keyshortcuts`. A bug that does not show is dropped and said so.

## Stage 1: core and the build

`core.md`'s nine steps in its order, its five questions answered as it recommends. The 64-bit ids are first in weight:
v6's first release waits on them, and they change what a long number in a document means.

- Steps 2 and 3 land together: with exact text alone Seq\* throws in four places and is silently wrong in about ten.
- Step 4's reader and writer land together: alone, the reader turns `1e20` into a bigint.
- Step 5's guards in Seq\* land with the column. Step 8 only if one large file, measured first, gains.
- Its "Not now" list stays out.

## Stage 2: remove, move, one way

1. Remove: grouped list (the tree and the virtual list do its work), inline HTML, the settings view, `pane-map`, `placementItem`, `overItem`, `paneToggle`,
   status chips, the `PickPath` class (its type stays), the `commands` barrel, `workQueue` and `latest`.
2. To Struct\*: the marks and splash, the glass empty mark, the layer row, the iso level. σ is no default; the rail's and
   the canvas's default words and icon are neutral.
3. Layers one way: `dom`, `styles`, `components`, then `forms`, `commands`, `status`, `log`, `history`, then `stage`,
   `shell`. View rows and headings, the corner stack, the hover label, the stage block, `Floating`, `view-split`, `fit` move
   to `components/`; key names to a small module below both. The eight cuts of `ui-c` 0.1. A lint rule keeps it.
4. `testing/` opens to the workspace; the look check covers Seq\*.

**Decided against a report**: "no app of ours uses it" is not one of the two tests. Tabs stay: general, and taken alone.
The React bridge stays, as an optional entry: an independent library's most likely host is a
React page, and it costs nobody who does not import it. It gets one example that is built in CI, or it goes.

## Stage 3: small parts right

5. Theme and tokens for a drawing, in `styles/`; Seq\*'s colours come from it.
6. One form row (`Row`, `ChoiceRow`, `FactRow`); one drag for every field (press, release, cancel, unit, "several
   values", Escape gives a typed number back).
7. The command core: values, a preset's own title, ranking in tiers, "on" state, what a command takes apart from whether
   the menu asks, a catalogue as data, a person's run always reported, stubs as the rule for parts not loaded.
8. Doors: one icon alone, `sideEffects`, commands without `ParamDefinition`, no barrel imports from core.
9. Two input helpers: the pointer rested or the last input was a key; a viewer's keys as one function.

## Stage 4: the parts that carry others

10. One action shape that can name a command, in toolbars, menus, status, footer and button.
11. One floating part tied to its anchor; one floating card. `StageCard`, `overFrame` and `overSize` go.
12. One rule for cut text (whole words, then "…", the name yields last) and one scroll bar, together.
13. One search box for list and find. Status and log finished.
14. The shell as a core with optional parts, holds and "who did it" before the bands part; the main area as a frame; a
    view's place remembered; 24 px targets.
15. One line of items; both apps take `stageTools`; Struct\* takes the corner stack.
16. Picture export as parts: sizes, print and formats without DOM; the crop as a component.
    Video too: the encoder backend of `video-export` (Mediabunny, frames kept on the GPU) usable without the package's UI
    and engine peers, so any app can take it.

## Stage 5: Seq\*

17. Its own needs: ring labels clear of ticks, names said by name, a menu's title.
18. Its keys panel, hover card, badge on the library's; the legend last, only if measured as fast.
19. The command layer: measure the page weight first; if it costs more than it gives, take `keys`, `keymap` and `effect`
    alone. Folding a section of blocks waits for its three design questions.

## Seen (what a user of an app will notice)

Struct\*: names end in "…" where many fade today; a count stands beside a tab's name; larger targets; one scroll bar.
Seq\*: the theme's accent; the shared keys help and card. Anything else that shows is a regression, or is added here.

Added, each a fault put right: Seq\*, and the strip in Struct\*: a ligand's name on the ruler is in its pill, not over the
numbers; a header's menu has a title that says what it is about; ring labels stand clear. Struct\*: Settings shows the
canvas's true background color; a command search puts a whole word above scattered letters; commands
that are on are checked, one that cannot run says why; Escape in mid-drag gives
the value back; muted text is slightly stronger; high contrast covers the controls over the canvas; nothing opens under a pointer at rest; a plain key that cannot run says why; letters work from a focused row, and Escape there clears the focus, else the selection, as it does from a button; a crop's handles take a press over 24 px; tips and menus show more keys, as changed in Help; camera buttons say why they are grey; a button pressed twice while it works runs once; a tab's or a row's submenu keeps its arrow; a "…" menu opens below its button, which stays lit, and closes with it; another panel's scroll leaves a menu open; a card over the canvas looks like the other windows and closes on Escape; long messages wrap (three lines at most), beside their buttons' words while two lines are enough, and one pressed opens its log entry whole, a task's pill History; the command menu ends at a whole row; the measure bar's modes and Done are one even row of buttons; the strip's Fold is below its end; the scale line rises above the selection bar, messages start beside the axes; the wheel zooms while Draw is on; a stage pane hidden for a while keeps its marks and place, a pane squeezed by a narrow window regains its size; the strip spans the cards docked beside the view, and a second card opens in another free corner. on a narrow screen the names of the tabs stand apart, the rest under More. Seq\*: the keys panel lists keys and gestures as caps in the shared card; a genome ring's legend is always there; the canvas follows blue
and high contrast, with small shifts of color in light and dark.

## Cut first, if it grows too large

16, 18's legend, 19, then 15. Never cut: 1 to 9, 14's holds, the tests before the moves.
