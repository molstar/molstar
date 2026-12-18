# Plan: slice-10

The loop is slice-9's (`../slice-9/loop.md`): one lane, a commit an item, each new test shown failing without its fix.
The items are [checklist.md](checklist.md).

Work id `slice-10`. Small gaps of shared parts, from an app composing the shell over a canvas (N48–N58,
[sources](../../sources/README.md)): a rail press that reads as open, tips that never reach a menu or are cut, a row's
end slot, a status message with no room for its actions, a timeline's controls on a host's columns, an over view of a
size, and the compact sheet following `show` and folds.

## Where this is heading

| Work | Milestone | In one line |
|---|---|---|
| `foundations` to `slice-9` | designs to small gaps | each with its plan |
| `slice-10` | small gaps of a canvas app | N48–N57 built, N58 moved out |

## The items

| # | Need, in the package's terms | Approach | Test (lane) | API |
|---|---|---|---|---|
| N48 | A rail button pressed to fold its column keeps the hover shade (`--msui-control-hover`, step 3) under the pointer, one step from the selected shade (step 4): it reads as open until the pointer leaves. | After a press, no hover shade until the pointer leaves the button (`data-pressed`, cleared on `pointerleave` and `pointerenter`); the rule `:hover:not([data-pressed])`. | `shell/_test`, jsdom with the generated sheet: the background after a press, back after a leave (quick) | none |
| N49 | `ShellView` installs its tooltip layer on its own element; its menus open at the closest `.msui-root` outside it, so a menu row's `data-tip` (a greyed row's reason) never shows. | Once in the document, the shell also installs the layer on its menu root (the closest `.msui-root`) when that is outside it; nested layers never answer one event twice (the nearest answers). | `components/tooltip/_test` (nested layers, one tip) and `shell/_test` (a menu row's tip at `.msui-root`) (quick) | none |
| N50 | A title's tip (`data-tip`) is one line of at most 240 px, cut with an ellipsis: a long title ("… is computed step by step, from the last step kept") is cut at its width. | Every tip wraps at its width (240 px), never cut; a long word breaks; clamped to the window's height. A short title stays one line. | `components/tooltip/_test`, the generated sheet: `white-space` and `text-overflow` of a titled tip (quick) | none |
| N51 | A greyed menu row's reason shows below the row (the default side), covering the next row, and cut. | The reason's tip beside the menu (`data-tip-side="right"`, to the left where there is no room); it wraps (N50). | `components/context-menu/_test`: the row's `data-tip-side` (quick) | none |
| N52 | `Row(head, children, note?)` has no end slot: a value with a trailing control (a reset ↺) needs the app's own row. | `end?: Child` after the value, in the value column, never shrunk; the note still under the value. | `components/params/_test` (quick) | additive: `Row`'s `end` |
| N53 | A status message's actions never shrink (`flex: none`): at about 500 px, two actions ("Show only", "Replace instead") cut the message's words to a word. | As the selection summary's: short of room, its actions with an icon drop their words first (`data-compact`, the label still their name and tip), then the words cut. Measured, not estimated. | `status/_test`, laid out by hand (quick) | none |
| N54 | A timeline row on a host's columns centres play in its controls cell (`1fr auto 1fr`): a host's wide `actions` after play are counted again before it (440 px of controls, a track of 29 px). | `TimelineRowProps.controls?: 'centred' \| 'start'` (default `centred`): `start` lays the controls cell as its parts' widths, from its start. | `components/playback/_test`, the generated sheet (quick) | additive: `controls` |
| N55 | The `over` home covers the content's share less the edge and dims the content: nothing outside the view can be picked. | `ViewPlacements.overSize?: { width, height }` (`RegionSize` each): the framed over view of that size at the top right of the content's rectangle clear of the stage's chrome; the content neither dimmed nor covered outside it. | `shell/_test` (quick) | additive: `overSize` |
| N56 | In compact, the sheet picks only when the open docked views change: `shell.show(ref)` of a view already active in an open group picks nothing. | `ShellModel.lastShow` (a new value per `show` of a placed view); the sheet picks a docked or window view it names. | `shell/_test` (quick) | additive: `lastShow` |
| N57 | The app cannot put the compact sheet away: a group it rests still shows in the sheet. | A view whose group is folded (rested, folded, or under its folded column's head) leaves the sheet; woken, it is back. | `shell/_test` (quick) | none |
| N58 | A side column's head that rests alone, its lower groups open. | **Moved out**: the head's fold is the column's by design (`containerFolded`, shell §3.3: a folded column draws its edge, the rail takes the lower groups' views); a head folded to a header while the column stays open is a new fold place for the head, a change to folds, the rail and the edge strip, with a design and its mock first. | none | none |

## Gate 0

Taken as recommended, by the lane rules (the smaller additive change, recorded here):

1. **N48**: no hover after a press until the pointer leaves, rather than a lighter hover step: the shades stay, only the
   press's moment changes.
2. **N49**: the layer on the menu root as well as the shell's, never instead: a shell not yet in a `.msui-root` keeps its
   own.
3. **N54**: a prop, not a new default: centred play is the rule for a grid of rows each with play.
4. **N55**: a size on the view (`ViewPlacements`), never on a `place` call (one view drawn one way, as `overFrame`).
5. **N57**: the sheet follows folds, rather than a sheet state on the model.

The package is unreleased: none is a break.

## Testing strategy

Quick (jsdom) for every item; a computed style from the generated sheet (`applyGeneratedSheet`) for the looks (N48, N50,
N54). No browser tier: no pixel is measured.

## Done when

Each item's test passes and fails without its fix; `_spec/` says each rule; quick ui, struct and seq, `tsc -b`, lint and
format pass.

## Out of scope

N58 (above).
