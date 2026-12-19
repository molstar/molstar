# Plans

The graphics layer's v6 plans: the backend split and WebGPU (`gl/`, with [its own index](gl/README.md)), tiled images, physical parameters, pixel sizes, the particle residency and site colours, streaming; and the v6 designs of WebGPU and labels.

Written before the method, kept as written: each says where it stands in its own Status. They are not work folders;
work that resumes one opens a work folder in `execution/` from the [method](../../_method/README.md) and carries the
open items over. Designs here (`design-*.md`) are the v6 designs as agreed then; what the code follows is in the
package's `_spec/`.

| Plan | What | Status |
|---|---|---|
| [design-labels.md](design-labels.md) | Labels: fonts, layout and rendering | design, implemented; the rules are in the graphics spec (`text.md` §3–§5) |
| [design-webgpu.md](design-webgpu.md) | Mol\* 6.0: rendering backends and a path to WebGPU | design; built as the `gl/` plans record |
| [particle-residency.md](particle-residency.md) | Plan: Particle residency (pages made resident by what the cull draws) | Steps 1 to 3 done |
| [particle-site-colors.md](particle-site-colors.md) | Plan: A second coloring of particle target sites, blended in near the camera | Step 1 done |
| [physical-params.md](physical-params.md) | Physical params: the rest of the canvas | done. |
| [pixel-sizes.md](pixel-sizes.md) | Pixel sizes: the representations | done. |
| [streaming-prediction.md](streaming-prediction.md) | Plan: predictive streaming (wanting what a view is about to see) | proposed, nothing built |
| [streaming.md](streaming.md) | Plan: shared streaming | proposed, nothing built |
| [tiled-effects.md](tiled-effects.md) | Tiled images: every effect | done. |
| [webgpu-followup.md](webgpu-followup.md) | WebGPU branch: follow-ups from the review | all fixed or decided |
| [gl/](gl/README.md) | Graphics plans: the backend split, WebGPU and the work around it | its index lists where each stands |
