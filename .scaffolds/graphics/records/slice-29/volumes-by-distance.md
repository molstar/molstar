# slice-29: volumes drawn by their size on screen

## Asked

1. "lod levels for volume isosurfaces and direct-volumes. dots already have lod levels but could be more volume/area
   preserving if feasible"; "plan first".
2. "Coarser grids should be done fully on the gpu when possible"; "Mip levels".
3. "for all kinds we can have 100k+ copies when used as volume target for particles. Should have same scalability as
   structured targets. So also allow a placeholder"; "Placeholders should be same geo not something extra".
4. "WebGPU is slower than it should be - need to fix that before finishing. maybe a culling and/r drawcall issue?"; of
   its first fix: "I feel like we solved this for structure work already".
5. An independent review after each stage.

## Decided

- Copies first, then direct volumes; "a lone isosurface keeps full detail by default": the author, by stage 0's
  pictures.
- The tolerance of copies stays 4 pixels, not the recommended 3: the author, "conservative so it is not too bad on
  slower machines".
- A level keeps the area covered, not the volume enclosed: as recommended; by volume the ribosome withers to a stub.
- Whole volumes, not bricks at levels of their own: as recommended.
- Direct volumes are no particle targets: the author.
- Levels of an isosurface's wireframe cut, and a target's dots left as they were: by the figures.

Where it lives: `packages/graphics/_spec/levels-of-detail.md`, sections 1, 6, 7, 11 and 12, `particle-store.md`.

## Delivered

RTX 4070 Ti, ms a frame, WebGPU / WebGL2.

| Item | What | Commits | Verified by |
|---|---|---|---|
| GRIDS, FAR, TARGETS | isosurfaces and dots of particle lists by each copy's size, on the page store and off it | `8bccaab7e` | 353 copies of a map 26.6 / 88.4 before, 0.7 / 0.4 now; 103,823 zoomed in 8.2 / 9.5, as many of a structure 8.7 / 467 |
| caps | of the copies a plane cuts alone, told apart by the GPU's cull | `d3b02cdd9`, `98e4b45bf` | 2 million copies zoomed in 53 to 20 ms; structures gain too |
| surfaces drawn on | on the page store, as props change, till the new ones are made | `bb6f6bedb` | a test each for an iso value, an opacity, a resolution |
| RAYS | direct volumes by averaged opacity and color, a placeholder from the first frame | `b24df111f` | a tomogram a third closer to the full picture, the others as close as before; 4v5a seen after 46 ms, 140 before |
| SURFACES, DOTS | an isosurface alone, off by default; dots that cover as much far as near | `3c6403105` | a tomogram's dots −52 to +2 %, 4v5a's −66 to +1 % |
| the reviews' fixes | | `e7985b79f`, `f09479695`, `2fb3b892c`, `c39d817e2` | a test each, failing before |
| the tests' GPU | the high-performance one, over a remote desktop too | `1b8e3ea48` | 41 failures there, none now |

Not met of "done when": a tomogram's second isosurface level covers 21 % too much (15 asked); dots seen along an axis of
their grid cover up to 3.6 times as much (10 % asked, held for oblique views); direct volumes seen small are not faster,
4v5a's 0.1 ms slower. Five scenes without volumes take the time they took.

The last gate: all 1,481 visual cases on WebGL2, WebGL1 and WebGPU before the last review's fixes, those of geometry after
them; the quick and medium tests of every package with native GL, the WebGPU ones, the heavy ones of graphics, engine and
`tests` on the code as it is. Not run: the other packages' heavy tests. Never measured: a slower GPU.

## Cost

Outside the scaffold 123 files, some 9,500 lines added and 650 deleted, 42 of the files tests. No lanes; seven reviews by
agents that wrote none of it. Hours were not counted.

## Learned

- A level keeps the area it covers only by an iso value of its own, counted on its own points; the same iso value on
  averaged values lost 99 % of a crystal's volume at the first level.
- The mean and the mean of the squares do not stand for a cell with a little matter in much nothing: opacity itself is
  averaged, and made again as the transfer function changes.
- Levels make pictures better in noise and many copies faster. One volume alone gains no time on a large GPU.
- Each review found wrong pictures that the lanes, the visual cases and the looks had passed, the one of the fixes too.
- Over a remote desktop, Dawn and Chrome take the software renderer unless told otherwise: timings and timeouts there say
  nothing of the code.

## Left open

- `packages/graphics/TODO.md`: dots along an axis of their grid; a particle visual's instance grid that keeps old
  bounds; a layer's material size factor off WebGPU.
- Thin, fully opaque shells of a direct volume are 8 to 10 % darker when small.
- Maximum projections and the Gaussian volumes of structures have no levels.
- The shipped headless renderer asks for the default adapter, the software one over a remote desktop.
