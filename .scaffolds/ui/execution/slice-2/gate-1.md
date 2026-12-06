# Gate 1: the model's API, read against D1, D8 and D9

MAIN (`592ff6d92`) and KEEPER (`f18006f32`) are merged on `ui/scaffold`, each reviewed by a second agent before its
merge and every confirmed finding fixed with a test. Read the API below against `design/shell.md` D1, D8 and D9; each
question has a recommendation.

## What was built

| Design | API | Where |
|---|---|---|
| D1 | `ShellOptions.docking` (`beside` default, `over`), `ShellOptions.focusOnPress` (on in `over`); `ShellModel.docking`, `free`, `freeInsets`, `contentRect` (states, computed from the layout, never measured; the same object on a write that moves no edge); the types `Docking`, `Insets` | `shell-types.ts`, `free-rect.ts` (internal), `docking-view.ts` (internal) |
| D9 | `keepLayout(shell, port, { debounceMs, onError })` → `{ pending, flush(), dispose() }`; `LayoutPort` | `keep.ts` |
| D9 | `ShellLayout.places`, `freeCorner(area, size, occupied, { inset, top })`, `ShellOptions.windowCorners` | `layout-geometry.ts`, `shell-types.ts` |
| D9 | a group whose active view goes absent shows the one before (8 a group, for the session) | `give-way.ts` (internal) |
| D9 | `lazyView(load, { what, labels })`; `ShellLabels.loadFailed(what)`, `retry` | `view-frame.tsx` |
| D9 | `ordered(entries, order, { rest })`, `overridden(entries, overrides)`, `RestMarker` | `contributions.ts` |
| D8 | `ShellSection.count`, `SectionList`'s `empty` | the section list |

Play: Storybook › Shell/Docking › Docking and AllFolded (`beside` and `over`, the free rectangle outlined); Shell/Keeper
› LazyView, GivesWay, SectionsThatCount, Keeper.

## Questions

1. **What the design did not name, added by the lanes**: `keepLayout`'s `onError` (a failed read or write said, not
   lost); `ShellOptions.windowCorners` (D9's "when the app gives `occupied`"); `RestMarker` exported. **Recommended**:
   keep all three; the design's D9 gains them.
2. **`overridden` and an unknown id**: ignored, not refused (D9 refuses only in `ordered`; a part registered late, D7,
   may be overridden before it exists). **Recommended**: as built.
3. **A bad entry in a stored layout's `places`** is dropped, the layout kept (window places are secondary).
   **Recommended**: as built; shell › 2 Persistence says so.
4. **`ordered` and `overridden` stay in `@molstar/ui`**: `@molstar/core`'s `data/util/` has no id-list order with a
   rest marker; they are generic. **Recommended**: keep them in the shell for now; propose them to core when a second
   package needs them.
5. **In `over`, panes beside the content** are still drawn over the whole box (under the parts) until PLACEMENTS gives
   them their part of the free rectangle; nothing uses `over` yet. **Recommended**: PLACEMENTS' first item.
6. **A splitter drag's frame** allocates what the layout write does (4.6 kB) plus 0.1 kB for the free rectangle; the
   budget "0 B warm" holds for the dock drag's frame, not for a frame that writes the layout. **Recommended**: the
   measurement's row says so: the free rectangle adds no more than 0.2 kB to a layout write.

## Answered

2026-12-06, the authors: "Yes, as recommended". All six as recommended: D9 gains `onError`, `windowCorners`,
`RestMarker`, `overridden`'s rule for an unknown id, the dropped `places` entry and where `ordered` lives; the
measurement's row reads as question 6; the region in `over` is PLACEMENTS' first item. Asked beside the gate: the
layout is never in a session or snapshot (D9, the plan's STRUCT line).

## Then

PLACEMENTS and CHROME together; BANDS after PLACEMENTS.
