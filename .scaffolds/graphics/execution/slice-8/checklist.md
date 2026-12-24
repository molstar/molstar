# Checklist: slice-8

<!-- Stage 0 -->
- [x] the plan: the needs re-checked against the code, the approach and tests per need

<!-- Stage 1 -->
- [x] **U92** the `static-frame` viewport and the raster's buffer in whole pixels (4fc35211a)
- [x] **U112** the trackball's drag points in one unit (34b7b9ca2)
- [x] **U114** the pick read at its textures' ratio (ad82e89e7)
- [x] **U105** a fence settles after a context loss (6007b4a59)
- [x] **U95** (CULLER) the destroyed culler's reads ended (443efecd4; a Dawn case in `webgpu-paged-cull.test.ts`, red without the fix: the second phase's read issued, Dawn's error)
- [x] **U94** (CULLER) moved out: the cause not pinned in its time box (see `state.md`)
- [x] **U19** coarse sites' colour re-checked: holds on the base (`ParticleSites.coarsen` samples the elements with the sites; a coarse quantized read colours by its types; covered by `target-structure.test.ts`), nothing changed
- [x] **U21** the frame view's viewport documented (91b47b5d5)

<!-- Last stage -->
- [x] the checks: format, lint, type check, the whole quick lane, the medium lane of the touched packages (the branch's last commits)
