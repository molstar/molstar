# A pane beside the content as long as its content across its side

Draft for Gate 1 (N60). Agreed, it amends `design/shell.md` D1 (the main area beside or under the parts) and shell
§2.1 (Placements, A placed view's size by side), §3.3 (the splitters' fit).

## Intent

A view placed beside the content (`place(ref, 'beside', side)`) takes a pane of the region: a split beside the
content, sized along its side (its width at the left or right, its height at the top or bottom), and across its side
the whole of it (its height at the left or right). A view whose content is short across (a square plot: 240 px tall in
a 900 px pane at the right) leaves the rest of its pane empty, a surface that hides the content under it and holds
nothing. A band, the other part laid along the content, is as long as its content already (`bands.setContent`).

With this, a view says its pane is as long as its content across its side. Placed beside, the pane's frame is its
header and its content, at the start of its side (the top at the left or right); the rest of the side is the
content's: under `over` docking the content shows there and takes the pointer.

## Precedents

- **Figma's and Photoshop's floating panels docked to a side**: a docked panel group is as tall as its panels, and the
  canvas shows below it. Taken: a docked part as long as what it shows, the work area under the rest. Not taken: their
  stacking of several groups down one side (the region's splits already stack panes).
- **The shell's bands** (§2.1, Bands): as long as their content across their edge, measured by one observer, capped,
  fitted again on a double-click. Taken: the measure and the fit; not taken: a band's place (a band spans its edge).
- **The over view of a size** (§2.1): a framed view of a size at the content's top right, the content outside it live.
  Its look is the one this gives a pane; its place is not (it is the one over view, not a pane).

## Decision

### B1. A view's pane fits its content across its side

- **`region.across?: 'whole' | 'content'`** on the view (`ShellViewDef.region`, beside `side` and `size`), default
  `whole` (as now). With `content`, while the view is the active view of a pane placed beside the content, the pane's
  frame is as long across its side as its header and its content (one observer on its body's content, as a band's),
  at most the side's whole length (then it scrolls, as now), at the start of the side (the top at the left or right, the
  start at the top or bottom). A property of the view, never of a `place` call, as `overSize` and `overFrame`: one view
  is never drawn two ways.
- **Only a pane alone along its side**: a pane that shares its side with another pane (split below it, a grid's cell)
  has the size its split gives, as now. Why: a split's sizes are the person's; a fitted pane in a split would leave a
  gap nobody sized.
- **The rest of the side is the content's**: the region's tree takes no pointer there. Under `over` docking (the
  content under the parts) the content shows there and takes the pointer; under `beside` docking the content's box ends
  at the pane's side, so the rest is the region's ground, as the pane's surface was. Why: `beside` keeps the content a
  rectangle beside the parts (D1); bending it round a pane is not that docking's promise.
- **The rectangles do not change**: `free`, `contentRect`, `contentInsets` and `stageInsets` count the pane's whole
  side, as now. Why: the content's clear rectangle is a rectangle (a camera's centre, a stage's slots); the corner below
  the pane is drawn, never laid out in.

### B2. Its size along the side, its splitter, the person

- **Along its side nothing changes**: `region.size`, its splitter (on the side toward the content, the whole side's
  length, as now: the pane's width is resized from any height), Move to, the pane's menu, maximize, linked panes.
- **The person keeps a length across** (as a band's: a drag on the frame's free end, its `separator`, 16 px a step, 64
  with Shift; from one header and a row, up to the side's length), one undo step, kept by the layout's sizes; a
  double-click on it fits it again. Why: a fitted length the person cannot change is a size forced on them; the band's
  gesture is the one they know.
- **Maximized, in a grid, replaced**: the pane takes what those give, as now; it fits again when it is back beside.

### B3. What the app composes

The app gives `region: { across: 'content' }` on the view; the view's body measures as it is (a body whose content has
`height: 100%` is as tall as the side: it says `whole`). Nothing else: the placements, their rows and their toolbar
items are as they are.

## Defaults

**Mock**: `Design/Mocks/Beside fit` in `packages/ui/core`'s Storybook (`shell/_stories/mocks/beside-fit.tsx`): a crude
stand-in of the region under `over` docking (the content a stand-in canvas, a pane beside it at the right with a
square plot), the person's drag across and its double-click, the plot's size changed, the side switched, `whole` and
`content` side by side. **Precedent**: Figma's docked panels (above).

What a reader sees with no setting: nothing changes (`whole`). With `content`: the pane's frame at the top of its side,
as long as its header and its content, a hairline and the frame's shadow at its free end; the content below it.

## Configuration

| Item | Default | Why | Alternatives |
|---|---|---|---|
| `region.across` | `whole` | a pane takes its side, as every app has it | `content` |

## Rejected alternatives

- **A beside pane laid over a band of the content** (the view drawn over the content at its side, as long as its
  content, the content under all of it): `over` with a size and an anchor. Rejected: it is the over view (one at a
  time, no splitter, no pane menu, gone from the region's tree), so the person's Beside would become an Over in all but
  name; and under `beside` docking it would lay a part over a content that docking promises to keep clear.
- **The app sizes the pane across** (`resize` of a node across its split): there is no such size today (a node is
  sized along its split only), and the app measuring a view the shell already measures for bands repeats the band's
  observer in every app.
- **A split below the pane, holding nothing** (the pane's group split in a column with an empty group under it): an
  empty group draws nothing (it is `display: none`), and the person can close neither.
- **Fitted by default**: a view whose content follows its pane's height (a list, a tree) would shrink to its first
  rows' height and grow as it fills; only a view with a size of its own asks.

## Consequences

- `region-view.tsx` and `docking-view.ts` (the pane's frame at its content's length, the rest of the cell taking no
  pointer), a measure as `band-view.tsx`'s, the layout's sizes (a kept length across, by the group's id), the pane's
  end bar (a `separator` as a band's), `ShellViewDef.region.across`.
- Shell §2.1 (Placements: a placed view's size by side) and §3.3 (the splitter's double-click, a band's resize bar)
  gain the fit across.
- A pane with tabs: the active view's `across` decides; switching to a `whole` view takes the side again.
- Motion: a fit that changes the length is a cut (as a band's fit); the frame never animates its height.

## Tensions

- **Under `beside` docking the gain is only the look**: the content's box does not grow under the pane. An app with a
  short view beside a framed content keeps the empty ground; it is what `beside` means.
- **The rectangles count the whole side**: the content shows below the pane but the stage's chrome (the bottom row,
  the corner's toolbar) stays clear of that corner, as now. A rectangle with a notch would let the chrome under the
  pane, and every app would read a shape instead of a rectangle.

## Self-check

The claim: a pane's length across its side is its view's, as a band's is. Negated: the length is the side's, which
explains today's empty frame and holds for every view whose content follows its pane (the default stays). The inverse
act (the person's drag across, the double-click) is the band's.

## In the specs

| Decision | Where |
|---|---|
| B1 a view's pane fits its content across its side | shell › 2.1 |
| B2 the length the person keeps, the fit again | shell › 2.1, shell › 3.3 |

## Questions for the author

1. **A pane fitted across (B1), or a beside pane laid over the content?** Recommended: fitted; it stays a pane.
2. **Under `beside` docking: fit the frame (the ground below), or ignore `across` there?** Recommended: fit; the frame
   then says what the view holds, and the app picks the docking.
3. **The person's length across (B2): now, or later?** Recommended: now; a size the person cannot change is forced on
   them.
4. **Its start: the top of the side always, or a `region.align` (top, middle, bottom)?** Recommended: the top; nobody
   asked for another.
