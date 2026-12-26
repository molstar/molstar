# The scale bar: a part of the page, told how much a pixel is

<!-- A draft of 2026-12-24, not agreed: Gate 0 of slice-12. The author, 2026-12-24: "i think the "scale" being rendered as
     part of the canvas directly is a mistake as it then uses the canvas' font rendering etc. we should write a component
     that does this using DOM and just render it on top. we could still leave this optionally in the canvas directly, but
     struct* (and possibly other stuff) should be able to render and position this anywhere on the page/ui etc". -->

## Intent

A length is read in the page's own type, sharp at any pixel ratio and in the theme's colors, and stands wherever an app
puts it: over the canvas, in a toolbar, in a panel.

## Precedents

- `@molstar/graphics`' `ScaleLine`: taken, its rule (the largest of 1, 2, 5 × 10ⁿ that fits `maxWidth`), its units, its length at
  the camera's target. Not taken, its drawing: text from the canvas's font atlas with an outline.
- What it costs an app to have it in the canvas, in Struct\*: a row that keeps 160 px clear for it (`bottomRow.reservePx`), and the
  canvas's props wrapped to raise it over what lies there (`helper-raise.ts`).

## Decision

**D1. `ScaleBar` in `@molstar/ui`, fed a number.** It knows no camera, no molecule and no unit but what it is given:

```ts
interface ScaleBarProps {
  /** How much one CSS pixel is, in the caller's unit; `undefined`: nothing to measure, the bar is not drawn. */
  readonly perPixel: ReadonlyState<number | undefined>;
  readonly format: (value: number) => string; // 500 → "50 nm"
  readonly maxWidth?: number;                 // 120
  readonly minWidth?: number;                 // less room than this: not drawn
  readonly align?: 'start' | 'center' | 'end';
}
```

The value and the length are a model of their own (`scaleBar(perPixel, maxWidth)`), tested in Node. A frame changes one style; the
words only when the value changes.

**D2. The 1, 2, 5 rule and the formatting have one home**, used by both drawings: `niceValue` into `@molstar/core`; `formatLength` and
`worldPerPixel` stay `@molstar/graphics`' (exported already).

**D3. A canvas host gives the state**: `perPixel`, from the camera and the viewport, told on a change of either, never by asking each frame.
Struct\*: `plugin.models.camera.perPixel`.

**D4. The canvas keeps its line, off in Struct\* on screen.** An image is drawn without a page, so an export's "scale" is still the
canvas's, and the export makes its own params for it: today it takes the screen's (`features/export/render.ts`), and with the screen's line off would
draw none. Export keeps its own toggle; the screen's setting is another. A stored device setting of the canvas's line turns the page's bar on, never both.

**D5. Struct\* places it as a part** (`core.frame.scale`, its slice-12), in the bottom row at the middle by default; laid out by the row,
nothing is kept clear for it. A host moves it, replaces it or mounts it alone.

## Defaults

The bar with a tick at each end, the value over it, in the text's color; over a canvas, a soft edge of the background's color, so it
is read over a structure. Empty (no structure, a lost context): not drawn. Small: under 60 px of room, not drawn. Dark, high contrast: the tokens.

**Mock**: `Design/Mocks/ScaleBar`: over a canvas light and dark, in a toolbar, at a pixel ratio of 1 and 2, beside the canvas's own.

## Configuration

| Item | Default | Why | Alternatives |
|---|---|---|---|
| `maxWidth` | 120 px | as the canvas's | any |
| the unit (Struct\*) | automatic | as the canvas's | Å, nm |

## Rejected alternatives

- **A sharper font in the canvas**: still not the page's type, and still not placeable.
- **The canvas's line removed**: an image and a headless render would have none.

## Consequences

`viewer/_spec/frame.md` › The scale bar; `bottomRow.reservePx` goes; the raise stays for the axes alone, its middle part gone. An image and the
screen show two drawings of one length: the same value by D2, a look apart.

## Tensions

- A screenshot of the page has the page's bar, an export the canvas's. Carried: the export's place and look are its own already.

## In the specs

| Decision | Where |
|---|---|
| D1 | a component spec of its own, `scale-bar` |
| D2 to D5 | design-only here: the other packages' specs, by the lanes that build them |
