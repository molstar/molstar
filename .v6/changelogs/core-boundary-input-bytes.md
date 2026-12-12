## Core: boundary, bytes and input

- `BoundaryHelper` gains a `'ritter'` mode: a fast bounding sphere between the centroid sphere and the many-direction
  ones (100k positions in under a millisecond).
- Fix `ReadonlyUint8Array.is` (and text CIF parsing) for a `Uint8Array` from another realm (an iframe, a `vm` context).
- The input observer's wheel input gains `pixelSpinX`/`pixelSpinY`, a pixel delta's spin at its size; the pinch input
  gains `centerX`/`centerY`, its centre in element pixels.
- The wheel input gains an optional `isPinch`: a trackpad's pinch (a wheel with `ctrlKey` but no Control key held),
  its modifiers left the held keys.
