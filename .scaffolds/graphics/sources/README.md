# Sources

What the graphics work is drawn from (§sources). Each source says what it is, what we take, what we leave and why.
Sources point at the designs, never the other way (§self-contained); the designs restate every idea taken as the
package's own, in its own words (manifest, §graphics-host-invariant).

## The table

| Source | What it is | What we take | What we leave, and why |
|---|---|---|---|
| **A host of the page store at scale** (read as input, never named) | an application drawing millions of particles in pages of a slot list, culled and composed on the GPU, opening documents in turn, marking copies by hover and selection, labelling them each frame, with its own picking and camera gestures | the needs below, each restated as the package's, with the evidence measured there (its scale: 2.1 M particles, 200 k copies on a scene) | its code, names and data; any API only it would use |
| **The package's code on `master`** (`f2754607c`) | the files each need points at, read and quoted by line in [Needs restated](#needs-restated) | the mechanisms already there: `state.disposed`, `Merged.replaceGeometry`, `Mesh`'s `screenSize`, `Representation.State.transform`, `Visual.mark`'s partial averages, `uObjectTransform` | — |
| **Ritter's bounding sphere** ("An efficient bounding sphere", Graphics Gems, 1990) | two passes: a first sphere from an extreme pair, grown to every point outside | the algorithm for C1, beside `BoundaryHelper` (core's) | a claim of minimality: within about 5–20 % of the least sphere, the helper's box kept |
| **Orbit controls that zoom to the cursor** (three.js `OrbitControls.zoomToCursor`, Blender's "zoom to mouse position", ParaView's) | a dolly that moves the target with the eye, keeping the world point under the pointer under it | zoom about the pointer as an option (G9), the target moved by the same fraction as the distance | a pointer read from a depth pick on every wheel tick (the ray's point on the target's plane is enough) |
| **Labels of constant screen size** (three.js sprites with `sizeAttenuation: false`, CSS2D labels, `Mesh`'s `screenSize` here) | a size in screen pixels, the world scale undone in the vertex shader | the size per CSS pixel at the label's depth, ortho and perspective (G5), as `Mesh` does | a DOM overlay (one element a label does not scale to thousands) |

## Needs restated

Each need as the package's own, with where it stands on `master` (**there**, **partly**, **missing**) and the work
folder that answers it. Line numbers are `master` at `f2754607c`; a **Corrected** note says where the evidence as
collected differed.

### Resources

| # | Need | Evidence | Stands | Work |
|---|---|---|---|---|
| G1 | **A page store's reset releases the GPU resources the sphere raster bound to its object.** | `target/paged.ts:428–443` `reset()` sets `object = undefined` (`:433`), and `createPool` again (`:507`), without `state.disposed`; `particles/visual.ts:466` sets it on `destroy`; `gl/compute/sphere-raster-pass.ts:185–189` releases an object's kernels only for a bound object marked disposed, so the object dropped stays in `bound` and its kernels stay: `sphere-raster.ts:498–500` (transforms, instances, clip objects) and `:575–581` (blocks, block firsts, regions dispatch). Measured on Dawn: 4 storage buffers never destroyed per document opened (~11.6 kB a set; ~30 MB a switch at 200 k copies) | missing | `slice-1` |

### Long tasks

| # | Need | Evidence | Stands | Work |
|---|---|---|---|---|
| G2 | **A mark of a few slots costs what it marks**, not a pass over every slot. | `target/paged.ts:1099–1118` `mark` → `markStore` (`:1388–1416`) → `Visual.mark` (`repr/visual.ts:195–331`) with the store's `markValues` (`paged.ts:283–289`: no `markerInstanceCounts`, no `previous`): a partial removal with status −1 gets no partial average (`core/util/marker-action.ts:296–318`) and falls to `getMarkersAverage(array, count)` over the store's capacity (`visual.ts:313`); also `paged.ts:1109` (a template's marks) and `:810` (pages written while marked). Measured: 207 ms of a 252 ms hover task at 2.1 M particles (Dawn) | partly (`Visual.mark` counts by range where it has counts) | `slice-2` |
| G3 | **The page store's first members and first merged renderable do not block a frame.** | `target/paged.ts:735–756` makes each new member in turn (`getMember` → `createTargetMember`, `target/common.ts:1482–1525`; awaited one by one); the object is made at `:816–821` and its renderable on the scene's add (`gl/renderable/merged.ts:2837`, `MergedRenderable`: sync, the culler made). Measured on Dawn at 2 M particles: `createTargetMember` ~60 ms; the first `MergedRenderable` 70–120 ms after an open | missing | `slice-2` |

### Changes in place

| # | Need | Evidence | Stands | Work |
|---|---|---|---|---|
| G4 | **A target id given another geometry replaces that member's geometry in place**; the store's pages stay. | `target/paged.ts:177–184` `isSameTargets` fails on a changed `ParticleTarget` of a known id; `:678` makes every member new, `:691–697` leaves `changes` undefined and resets the store. A member whose slot gets another target is already filled in place (`:731–756`, `Merged.replaceGeometry` at `:750`) | partly | `slice-3` |
| M1 | **A slot list's next version keeps a page whose particles are the same and whose targets alone changed.** | `model/particles/particle-slots.ts:170–189` (`ParticleSlots.create` with `from`): a replaced page is `posed` only where `Particle.isSamePoses` (`particle-list.ts:1437–1439`, by the poses' identity) holds, else removed and added; `getChanges` (`:221–223`) returns that diff. A page rebuilt by `ParticleList.withTargets` (`particle-list.ts:2038–2066`: the same particles, `movedFrom` of the same line, another `targetMapping`) is not of the same poses' line, so it is removed and added. **Corrected**: the diff is made in `create`, `getChanges` only returns it | partly | the model scaffold's `slice-1` |
| G6 | **A page store has a transform of its own** (a scale between units, a move), its bounds following, so a caller does not copy positions per page. | `target/representation.ts:605–606`: `slots?.applyState` takes visibility and pickability alone (`applyState`, `:495–498`); the comment there says "no transform of its own yet". The representation's other visuals take `state.transform` (`:583–603`). Example: a lattice centred 2.69 r 7.8 in nm is 26.9 r 77 in Å | partly (`Representation.State.transform` exists) | `slice-4` |
| G11 | **A value written to one render object inside `frameStarted` draws in that frame**, without forcing the frames after. | `canvas3d/canvas3d.ts:2621–2626` `update` sets `forceDrawAfterAllCommited` and `busy()`; `commit` (`:2178–2193`) draws when all is committed. Measured: a value written each frame (a label's size) draws up to 3 frames after the last write | missing | `slice-4` |

### Drawing

| # | Need | Evidence | Stands | Work |
|---|---|---|---|---|
| G5 | **Text sized in screen pixels**, constant at any zoom, on both backends. | `gl/webgl/shader/text.vert.ts:79–85`: `FIXED_SIZE` a commented TODO. **Corrected**: `gl/webgpu/shader/text.wgsl.ts` has no such comment; its scale is set at `:80–83` (`uModelScale`). `Mesh` has it: `geo/geometry/mesh/mesh.ts:738` (`screenSize`), `uScreenSize` in `webgl/shader/chunks/assign-position.glsl.ts` and `webgpu/shader/mesh.wgsl.ts`, the overlay's depth range by it (`canvas3d/helper/overlay-helper.ts:130–150`) | missing (text) | `slice-3` |
| G10 | **Marking's edges readable where many objects are marked at once**: an edge where a marked object meets the unmarked, not between marked neighbours; an outline seen through what is in front only by `ghostEdgeStrength`. | `canvas3d/passes/marking.ts:63–100` (`MarkingParams`: `ghostEdgeStrength` 0.3, its description), `:549` (`depthTest`). Measured on Dawn: a whole layer of copies marked at their atoms draws a lattice of edges; a selected copy's outline shows through its neighbours; `ghostEdgeStrength` 0 changed no pixel (the outline through neighbours comes from another pass) | partly | `slice-5` |

### Interaction

| # | Need | Evidence | Stands | Work |
|---|---|---|---|---|
| G7 | **The canvas's interaction picks can be turned off**, or its hover and click events carry the `PickingId`. | `canvas3d/helper/interaction-events.ts:98–106` (an async identify on every move), `:108–121` (a click identifies synchronously where it can); `Canvas3dInteractionHelperParams` (`:29–37`) has no switch; the events carry a loci and a position, not the id | missing | `slice-4` |
| G8 | **The input observer's wheel carries the event's modifiers, keeps a pixel delta's size, and a pinch gives its centre in element pixels.** | `core/util/input/input-observer.ts:1172–1189` (`onMouseWheel`: `getModifierKeys()`, the tracked keys, not the event's `ctrlKey`, so a trackpad pinch's Ctrl wheel reads no control); `:1403–1468` (`normalizeWheel`: a pixel delta without `wheelDelta` falls back to a spin of ±1, so 4 px zooms a notch); `:198–208`, `:969–987`, `:1035–1054` (`PinchInput`: `centerPageX/Y`, page pixels). **Placed**: `InputObserver` is `@molstar/core`'s | partly | core's `slice-5` |
| G9 | **The trackball zooms about the pointer** as an option. | `canvas3d/controls/trackball.ts:397–413` (`zoomCamera` scales the eye about the target), `:724–737` (`onWheel`: the delta, its clamp `maxWheelDelta`, the binding); a caller today empties `scrollZoom` and repeats the factor and clamp | missing | `slice-4` |

### In other packages

| # | Need | Evidence | Work |
|---|---|---|---|
| C1 | A Ritter bounding sphere beside `BoundaryHelper` (`core/math/geometry/boundary-helper.ts`, `boundary.ts:20–64`). Measured: 0.4–0.9 ms against 4.5–5 ms for `BoundaryHelper('6')` on 10 k and 100 k positions (box, slab, ball), the radius equal or 2–9 % tighter | core's `slice-5` |
| C2 | `ReadonlyUint8Array.is` (`core/util/type-helpers.ts:31–36`) uses `instanceof Uint8Array`, false for bytes from another realm (jsdom), so the CIF parser (`io/reader/cif/text/parser.ts:894`) and the text tokenizer (`io/reader/common/text/text-byte-tokenizer.ts:72`) encode the bytes as a string | core's `slice-5` |
| U1 | The status's task words shrink with an ellipsis (`ui/status/status-line.module.css:98–107`: the words never shrink, the line's clip cuts them); the stage's compact layout follows the area beside a docked column (`ui/stage/stage-model.ts:82–162`: by the stage's whole width); the cut-text tip spaces its label and words (`ui/components/tooltip/tooltip.ts`, `data-tip-part` joined) | ui's `slice-8` |

### The canvas and its images

Line numbers here and below are `master` at `81016e152`.

| # | Need | Evidence | Stands | Work |
|---|---|---|---|---|
| G12 | **The overlay's passes run only where the overlay draws something.** | `canvas3d/helper/overlay-helper.ts:228`: enabled by the scene's count, an object that draws nothing included; read at `passes/overlay.ts:48` and `passes/draw.ts:674`, where it asks a transparent-depth pass of every frame of a transparent scene | partly | `slice-7` |
| G13 | **An image is cut by the camera's fixed clip**, as the canvas is. | `passes/image.ts:454–458` copies the camera's state, its viewport and crop; `Camera.fixedClip` (`camera.ts:85–101`) is not in the state | missing | `slice-7` |
| G14 | **An image at full opacity is opaque.** | `geo/geometry/image/image.ts:328`, `:334`: `state.opaque = false` whatever the alpha; an image's own transparent texels are the case to keep | partly | `slice-7` |
| G15 | **The scale line's unit a setting** (automatic, Å, nm). | `helper/scale-line.ts:144–149` (`formatLength`): Å below 1000 Å, nm below 10000 Å | missing | `slice-7` |
| G16 | **A cylinder of no length adds nothing to a mesh.** | `geo/geometry/mesh/builder/cylinder.ts:112–123`: two equal points give a singular matrix, warned of by `Mat4` and drawn as degenerate triangles; met by the nucleotide visuals (`repr/structure/visual/nucleotide-*.ts`) | missing | `slice-7` |
| G17 | **A headless image says its camera and takes the canvas's marking.** | `packages/engine/headless/src/screenshot.ts:284`: orthographic, field of view 90, unsaid; `:199` gives the image pass the post-processing alone, where the viewport's screenshot gives the marking too (`packages/engine/core/src/util/viewport-screenshot.ts:247–251`) | partly | `slice-7` |
| G18 | **The marking pass draws the marked instances alone.** | `passes/marking.ts`: an object with a mark is drawn whole; to be measured | missing | the page store's work |
| G19 | **A camera held to a plane as one setting** (orthographic, pan and zoom, no turn). | `controls/trackball.ts`: a caller empties the bindings | partly | none yet: its shape is open |
| G20 | **The WebGPU pass times add up to the frame's.** | `gl/webgpu/timer.ts`: a pass's time is the sum of its encoders' spans, which overlap on a tiled GPU; a reading, not reproduced | unknown | none yet: reproduced first |
| G21 | **A WebGPU canvas's first frames draw what the scene holds**, from a cold pipeline cache. | seen as a scene black but for its axes after a cold load; not reproduced here | unknown | none yet: reproduced first |

### Volumes and clips

| # | Need | Evidence | Stands | Work |
|---|---|---|---|---|
| G22 | **A slice drawn from the volume's 3D texture**, its plane a uniform. | `repr/volume/slice.ts:117` (`createImage`): an image built on the CPU for each position | missing | the volumes' work |
| G23 | **A slice averaged over a thickness about its plane**, in its three modes. | `repr/volume/slice.ts:35–90` (`SliceParams`): no thickness | missing | the volumes' work |
| G24 | **An isosurface made from a plain array in a worker**, its buffers transferable. | `repr/volume/isosurface.ts:179`: a chunked task on the caller's thread; the app build has one entry an app (`scripts/esbuild/app.mjs`) | missing | the volumes' work, after a worker's entry in the app build |
| G25 | **Clip objects that cut as a union's complement**: a point removed only where every object removes it. | `gl/webgl/shader/chunks/common-clip.glsl.ts` and `gl/webgpu/shader/chunks/clip.wgsl.ts` (`clipTest`): removed where any object removes it | missing | the clips' work |
| G26 | **A clip object's handles beside the gizmo controller**, a part's alpha its own. | `util/gizmo/` has the controller, `geo/clip-volumes.ts` the bodies; the handles of each clip type are `packages/struct/plugin/src/features/clipping/handles-geometry.ts` and `handles.ts` | partly | the clips' work |

### The page store and its levels

| # | Need | Evidence | Stands | Work |
|---|---|---|---|---|
| G27 | **A member of spheres has level ranges of its own**, or a level picked once a member. | `_spec/particle-store.md` section 2: a member's ranges are its object's, and the spheres are one object | partly (a range row a member stands in the cull) | the page store's work |
| G28 | **A fade between two strides of one member's spheres.** | `geo/geometry/lod-levels.ts` (`LodLevelsValue.fade`): with `ranges`, a mesh's | partly (meshes) | the page store's work |
| G29 | **Coarse sites with elements draw each site's own color.** | `target/sites.ts:213–228` draws a coarse site as its stride's level, `target/site-color.ts` colors by type or group; by reading, not shown wrong | unknown | the page store's work |
| G30 | **A posed page is updated in place**, its marks and visibility kept. | `target/paged.ts:1165–1168`: let go and added again | missing | the page store's work, with `slice-6`'s concerns |
| G31 | **A store's cull settles the same way at each open and after each change**, a turn of the camera included. | a layer drawn or culled by the occlusion of the frame before; not reproduced here | unknown | the page store's work: reproduced first |
| G32 | **An occluder grid primed under an object's transform.** | `target/representation.ts:1032`: the identity only | missing | the page store's work, with `slice-6`'s TRANSFORM |
| G33 | **A store's copies colored from a column through a table**, beside a color a target. | `target/store-layers.ts`; to be read at its design | unknown | the page store's work |
| G34 | **The sphere raster's buffers sized down or released as a scene shrinks.** | `gl/compute/sphere-raster.ts`; to be counted on a device | partly (a dropped object's are released) | the page store's work |
| G35 | **An object's distance range set without an update of its representation.** | `geo/geometry/base.ts:286`, `:382`: `uLod` from the props alone | missing | the page store's work |
