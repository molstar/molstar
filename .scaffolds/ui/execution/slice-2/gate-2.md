# Gate 2: the look

Slice-2's drawing and app lanes are merged on `ui/scaffold` (PLACEMENTS, CHROME, BANDS, CARRIED, STRUCT; the keeper
move for Struct\* last), each reviewed by a second agent before its merge. Play the built stories and Struct\*'s viewer
at 1440 and 800 px, light and dark, pointer and touch; each question has a recommendation.

## Play

Storybook (`packages/ui`): Shell/Docking (Docking, AllFolded, SplitPane), Shell/Placements, Shell/Bands, Shell/Keeper,
Stage/Slots, Stage/ToolbarLine; the Crowded story at 800. Struct\*'s viewer (`apps/struct-viewer`): the sequence band,
the floating pane, Reset layout and its undo (mod+alt+Z), a panel that fails to load.

## Played by the orchestrator (1440 and 800, light and dark)

Shell/Placements (Chart beside right, the content's share following), Shell/Bands (Stacked, Chrome and fold),
Stage/ToolbarLine (light and dark), Stage/Slots narrow in dark (each slot cut, "4 more"): as designed. One bug: a
view's toolbar item whose default placement is refused does nothing on a press (Properties); a FIXES item.

## Questions

1. **The default docking** (Gate 0's question 5): the shell's default stays `beside`, or moves to `over` now that the
   stories play it. **Recommended**: stays `beside`; an app with a scene sets `over` (Struct\* stays `beside`, its
   authors' call).
2. **The stage's lead stacks its items** (CHROME): D6 makes the top-left slot one line; Struct\*'s viewer gives it a
   column (its story bar, frames bar, corner parts), so the lead stacks them, each line cutting on its own.
   **Recommended**: keep the column; D6 gains it (the lead a column of lines, each cutting).
3. **The sequence band over the structure** (BANDS): Struct\*'s spec records its author wanting the band never over
   the structure; it lay `over`. **Answered** (2026-12-06, the authors, before the gate): `push`, "before it took
   normal space ... in this case it should be taking space" (a structure's default zoom went behind the band). Done.
4. **A band dragged by its title** (the bands mock had it; not built). **Recommended**: carried to slice-3 with the
   drag's other sources.
5. **Three side columns at 800 px** (CARRIED): the content falls under its least when more columns are open than their
   least sizes leave room for. **Recommended**: the crowded rule folds the last-opened column past its least (a FIXES
   item), rather than lowering `MinGroupSize`.
6. **Struct\*'s order rules differ from the shell's** (STRUCT): an order list without the rest marker (shell: the rest
   last; Struct\*: dropped), an id listed twice (refused; taken once), an override of an unknown id (ignored; refused).
   **Recommended**: two rules for now, Struct\*'s kept; the shell's stays as GATE 1 agreed (a part registered late may be
   overridden before it exists).

## Answered

2026-12-06, the authors: "Yes, as recommended" (question 3 answered before: `push`). The default docking stays
`beside`; the lead a column of lines (D6 gains it); a band dragged by its title carried to slice-3; the crowded rule
folds the last-opened column past its least (FIXES); Struct\*'s order rules kept beside the shell's. Answered during the
look, before the gate: a band's end only its fold (⋯ when its menu has rows), no box, placed by the view; strong labels
back at 600 with titles and tabs at 500; `.msui-muted` defined.

## Then

FIXES (the answers' items), the novice pass, the measurements, FINALIZE.
