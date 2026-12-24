# Checklist: slice-13

<!-- Stage 1: the reported line -->
- [x] The near plane's marker no surface's depth: no unoccluded contour (`c45c22e4a`)
- [x] Its regression test on WebGPU; what the near plane clips stays unoccluded, tested (`c45c22e4a`)
- [x] GATE 1: the reported state drawn without the line (the author: "Do a pr")

<!-- Stage 2: the review's items -->
- [x] The packed texel: 8 bits of occlusion, 24 of view z, the markers in the chunks (`51d06756b`)
- [x] The blur exits on the background in both passes; 9 depth reads a pixel for the normal, view z from two rows (`ae1ce7ca2`)
- [x] The sample count as a uniform: timed, cut (the author)
- [x] A flat surface does not occlude itself: the sample's depth along the pixel's tangent plane (`46563582d`)
- [x] A kernel for each multi-sample that draws its own occlusion (`46563582d`)
- [x] The WebGL test: the near plane, a flat surface (`62c2bf163`)
- [x] The multi-scale kernel's cost: measured, cut
- [x] The normal from adjacent pixels, not through the background or what the near plane clips (`7f97a8399`)
- [x] Only the depth levels in reach of the kernel built; the WGSL shader's comments and dead parameter (`b4ffdb1a1`)
- [x] A resolution that follows the view: cut (the author)
- [x] Samples past the viewport: stay clamped (the author)
- [x] The independent review's findings verified, fixed or listed (`39f7efabd`)
- [x] GATE: last (the author: "write the spec section in effects.md and finalize")
- [x] FINALIZE: the open items to `packages/graphics/TODO.md`; what the code follows into `_spec/effects.md`; the record; `state.md`'s closing line (`d783c41c5`)
