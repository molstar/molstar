# Draft: three needs outside `repr`

Each becomes a design of core's at GATE 0 (`design/bounds.md`, `design/input.md`; C2 a fix, in the spec only).

## B1: a Ritter bounding sphere

`BoundaryHelper` (`math/geometry/boundary-helper.ts`; `getBoundary` in `boundary.ts:20–64` with 14 or 98 directions)
is tight and slow; `Sphere3D.computeBounding` (`primitives/sphere3d.ts:104`) is fast and loose (the centroid and the
farthest point). Ritter's two passes (an extreme pair's sphere, grown to every point outside it; "An efficient bounding
sphere", Graphics Gems, 1990) sit between: measured on 10 k and 100 k positions in a box, a slab and a ball, 0.4–0.9 ms
against 4.5–5 ms for `BoundaryHelper('6')`, the radius equal or 2–9 % tighter. Added as a mode of the helper,
`new BoundaryHelper('ritter')`: the include pass keeps the extreme points on the three axes, `finishedIncludeStep`
takes the sphere of the farthest pair, the radius pass grows it to each point (and ball) outside; the box as the
helper's. Its callers' two passes unchanged; nothing switched to it in this work.

## B2: bytes across realms

`ReadonlyUint8Array.is` (`util/type-helpers.ts:31–36`) is `x instanceof Uint8Array`, false for a `Uint8Array` made in
another realm (a jsdom window, a `vm` context, a worker's transfer seen through a proxy), so the CIF parser
(`io/reader/cif/text/parser.ts:894`) and the text tokenizer (`io/reader/common/text/text-byte-tokenizer.ts:72`) treat
such bytes as a string. The test is the tag (`Object.prototype.toString.call(x) === '[object Uint8Array]'`), true in
every realm.

## I1: the wheel's modifiers from the event

`onMouseWheel` (`util/input/input-observer.ts:1172–1189`) emits the modifiers the observer tracked from key events
(`getModifierKeys()`); a trackpad pinch is a wheel event with `ctrlKey` and no key event, so it reads as no control. The
wheel event's own `ctrlKey`, `metaKey`, `shiftKey`, `altKey` are its modifiers.

## I2: a pixel delta's size

`normalizeWheel` (`:1403–1468`) falls back to a spin of ±1 for any delta where no legacy `wheelDelta` gave one, so a
4 px trackpad event spins a whole notch. The spin stays as it is (its readers unchanged); the wheel input gains
`pixelSpinX`, `pixelSpinY`: a pixel delta (`deltaMode` 0) as `delta / 100`, the pixels of a notch where browsers send
both; line, page and legacy events as their spin. A reader that wants a trackpad's size reads them.

## I3: the pinch's centre in element pixels

`PinchInput` (`:198–208`, emitted at `:969–987` and `:1035–1054`) gives its centre in page pixels (`centerPageX/Y`);
every other input gives `x`, `y` in the element's. It gains `centerX`, `centerY` in the element's pixels.
