# Lane SPHERE-STEP: the sphere chain's step and size, prototyped in the orchestrator's session

**Written after the work** (the author: "I meant to do the prototype and after we are done add it to the scaffold";
"Stop, build here"). No lane: built and judged with the author, then committed as `84e68febb`.

**Why**: the author, on mesoscale packs at an LOD pixel size of 2–3: the stride chain 1, 10, 100, 1000 "does most of
the popping with spheres" and makes spheres cover "too much volume too early".

**Items**, what was tried, in order:

1. **Options for the chain**: its step (`lodStrideStep`) and its overcover (`lodOvercover`: 0 keeps the items' volume,
   1 the chain's own scale biases), to try by eye.
2. **Progressive levels**: each level a prefix of a progressive order of the target's sites (a multiplicative
   permutation in the vertex stage, no data), the count and size changing continuously with distance; then with the
   stride chain's levels as checkpoints, never coarser than them, and centered on them, over a band of each range.
   Dropped: the author judged it too detailed in every variant, and liked the plain chain at overcover 0 best.
3. **Measures**: the popping metric scores image-wide change and could not tell a smooth change from a pop; two scores
   added (per tile: masked by the camera's own change, and abrupt against the neighbouring frames). A fidelity run
   against full detail: coverage (the apparent volume) and the silhouette's mismatch; later SSIM and a luma difference
   after blurring (1, 2, 4 px) for lumpiness.
4. **Levels at their own distance**: snapping a level's start to the next ladder boundary made a larger step draw
   smaller spheres (a finer level held up to a band longer). Each sphere level now starts where the finer level's
   spheres are the pixel size across; a merged object's members keep their own ranges (their starts in the segment
   data, read by the vertex stage and the sphere raster), so near-equal ranges do not split objects.
5. **The defaults**: step 7, overcover 0, from the author's look and the measures.

**Not done**: depth against full detail (lumps in Å; the headless harness reads no depth); the page store's members
keep the chain as before (their stage rows carry their own ranges already).
