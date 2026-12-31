# Canvas

The canvas (`canvas3d/canvas3d.ts`): its frame loop, what draws a frame and what a frame draws, and what an image of it
takes from it.

## 1. Frames

- **Made with a part of its props** (`Canvas3D.create`, `completeCanvas3DProps`): what is left out of a group has its
  defaults; a choice (`name`, `params`) is taken whole. Why: `setProps` takes such, and a `renderer` without its lights
  threw.
- **A changed representation forces a frame**: `update` (and adding or removing one) sets a draw forced once the scene
  is committed, at the next tick. Why: what changed is drawn though no camera moved.
- **Written in `frameStarted`, drawn by that frame**: an `update` with `keepBoundingSphere` made while a fresh scene
  frame's `frameStarted` is emitted forces no frame after; the frame's passes, which run after the event, draw its
  values. Fresh: drawn anew (`shouldRender`), so its accumulation (temporal samples, illumination) was restarted before
  the event and its picks are marked stale after it. Why: a value written each frame (an animation's) would otherwise
  force a frame after its last write. Forced as before in a further sample or iteration over the last frame (its
  accumulation would blend the old values with the new, its picks read stale ids), in a marking or output frame (they
  draw no scene), and where the bounds change (the camera's planes were fitted before the event: the forced frame fits
  them again). An update needing new programs, or a representation's objects replaced by others (a list switched from
  spheres to surfaces: else frames with neither), holds the frames until they are ready, and the hold's release asks for
  a frame.
- **Illumination is drawn once all it draws with is compiled, the view without it till then** (`illuminationAwaited`):
  turned on, the view goes on as it was, held only for what it lacks itself; changed while on, the last image is held
  first (`MaxFrameHoldMs`). It waits for compiles alone (`PendingWork.whenCompiled`): an image that loads would keep it
  off without a limit. No pass target is released meanwhile: the plan is of the frames with it. Its progress is 0 of its
  iterations meanwhile (`accumulation`), and the canvas wants frames. Why: a trace or compose skipped while it compiles
  is a black image, and holding the frames for seconds a frozen canvas. Where no frame without it was drawn or compiled
  (on from the start, a new context), its frames are held as after any commit or change, then drawn as they are:
  compiling the others too would delay it.
- **With illumination, the canvas's loop waits for the GPU** (`UnfinishedFrames`, `isHeldBack`): an iteration for the
  frame before it, a new view, scene or marks for all but one. Why: a browser takes about five frames ahead of a busy
  GPU, and what the user did showed only after them (a tenth of a second to two); one ahead, as without any the GPU
  idles while the page draws. A frame held back consumes nothing (requests, marks, a resize): the next one draws them,
  and the camera as it is then; controls and picks go on. Not held: a synchronous tick, unless its caller says that it
  may (`mayWait`: a loop that asks again while the canvas is not idle), `renderView`, a commit's own frame, images, XR,
  and with `targetFps` 0; nor a drawing buffer sized anew, which is empty until drawn. All but images and XR are counted
  and timed. An output drawn alone is no new view. For a second on end at the most, should the GPU not answer. WebGL1
  has no fence: nothing is held there, and an iteration's time is that till the next frame.
- **The camera reset to new content alone**: after a commit the camera is fitted again where the scene was empty, where
  the view overlaps none of it, or where an object reaches past the visible bounds before the commit by more than
  `CameraResetMargin` (0.15) of the smaller radius of the two, the view off it (`camera-reset.ts`). Why: the same
  content drawn otherwise (cartoon for spacefill 10% larger, a particle list on a page store, whose bounds are a looser
  bound of its copies, up to 7%) is no new content, and an object small against the bounds (a protein added off a cell)
  is by a part of its own size; any object past the old bounds reset a view zoomed into it. Compared commit to commit:
  content growing a little each commit is not followed. An addition (`Representation.State.addition`: streamed density,
  a unit cell, a membrane, symmetry axes) is no content to follow, whatever its size. Why: it is switched on and off
  beside what is looked at, and a switch moves no camera.
- **A placed camera stays** (`Canvas3DAttribs.keepPlacedCamera`, off by default): one placed (`Camera.placements`,
  controls §1) since a reset last fitted the scene is not reset by what comes, moves or goes, while anything it was
  placed over is there and visible (`Canvas3D.isCameraPlaced`). A scene that was empty, or one all of whose content was
  replaced by some elsewhere, has no camera of its own and is framed as above; the same drawn anew where it was keeps
  it, also where the scene was empty for a commit between (a step or a document made again). A reset without a view, or
  one that says its view `fits` the scene, places nothing. Why: a story's step lost its camera to a commit that removed
  something else. Off by default: the classic UI frames a second structure loaded after a turn, as v5. Left as they are:
  what moves out of view is not followed (a trajectory that drifts), and a scene cleared, then something much smaller
  inside the old bounds, is seen from the old distance (a host frames its first load).
- **What comes during an eased move** is asked about once the move ends (`Canvas3DCameraReset.afterMove`), where nobody
  placed the camera; with `keepPlacedCamera` only. Why: a reset in the move would cut it, and not asked again, what came
  stayed out of view.
- **The wheel's reach follows the scene** (`maxDistance` by `autoAdjustMinMaxDistance`): at a reset, and at every commit
  without moving the camera (never nearer than it is or goes to), in the classic UI too. Why: over a camera that stays,
  the first scene's reach kept a person from zooming out to a larger second one.
- **So does the depth it clips by** (the camera's `radius`), at every commit, where that was the whole scene's: wide
  enough for all of the scene as it reaches from the camera's target, never less than it was, back to it once what came
  is gone; the view stays, and `cameraClipping.radius` stays 0. A smaller radius (a person's clipping, a focus's) is
  theirs and stays: `Canvas3D.clipsWhatComes`. Why: what came deeper than the first scene was cut however far one zoomed
  out; and never narrower, so the fog on what is there does not jump as a part is hidden.
- **Additions only widen the scene's bounds** (`calculateBoundingSphere`): the sphere is the content's, its radius then
  extended to reach the additions, its center kept. Why: one approximate sphere over everything can come out smaller
  with an addition in it, and the camera's radius is clamped to it for good: axes shown and hidden left the camera
  closer.
- **The view's frame in whole pixels**: the `viewport` prop's frame (`setViewFrame`) is in whole drawing buffer pixels,
  a `static-frame`'s CSS px times the pixel ratio rounded as a `relative-frame`'s shares are. Why: per-pixel buffers
  (the sphere raster's visibility, the pick's targets) are sized from it, and a fractional ratio (1.7) made their sizes
  fractional.
- **The passes are sized wherever the viewport is taken from the drawing buffer** (`Passes.syncSize`), `create`
  included: nothing done where the size and the pick's ratio are theirs. Why: a canvas sized after its context was made,
  and before its `Canvas3D`, drew nothing until a resize; the passes may be shared with other views.
- **A view has a number by its values** (`LodView.version`, `createViewNumbers`): its planes, its levels' scales and the
  model scale compared once, as it is set (`Renderer.update`); the same values the same number, whatever the camera, the
  pass or the frame. What is made for a view (culled lists, visible rows, recorded draws, the levels it wants) is kept
  by that number and compares nothing else of it. Why: a dozen places compared planes, matrices and frames each in its
  own way, and each missed another case. A view of the last two frames keeps its number, however many they set (each
  screen object has a camera): what a frame culled is what its passes draw.
- **What was culled is drawn only for the view it is of** (`MergedCuller.view`; the CPU's lists once a frame and view,
  `CullView.isOf`): every pass that draws a view but a frame's first asks for it, no pass open
  (`Renderer.prepareCullView`: a pick, illumination's iterations and its thickness), and an object culls where its lists
  are of another view (a ray's pick culled its own) or of none: it changed since (its clip objects and transient
  transform too, which no update of it tells), or its copies' slots were moved (`particle-store.md`, a list's poses held
  once: also by what another canvas let go). Why: the pick went through it, its marks were gone till a frame was drawn,
  and its glow was missing in the accumulated image; and by the number, a mark over a still view or a further iteration
  culls nothing.
- **Marks redrawn over a frame are culled as it was**, by its depth levels (`MarkingPass.redraw`, `prepareCull`), not as
  a further view against none. Why: the outline of a hidden copy is drawn too (a ghost), so copies the frame left out as
  hidden showed theirs once marks were redrawn after a ray's pick, and were gone again with the next frame.
- **What is shown has a number, and a cull against the depth of before holds for the same number only**
  (`HiZPass.setShown`, `OcclusionPyramid.now`): the view (`Camera.viewVersion`), the objects (`Scene.contentVersion`),
  the props set and the frames of an animation or XR. The objects' advances where one is shown, hidden, added, removed,
  updated, moved (a drag too), clipped or made transparent, or a member's geometry is another; not by a mark or picking,
  nor by what culls and draws write into an object (`DrawTable.hasChangedMembers`). Why: a still view culls nothing
  again, so what was left out behind an object stayed missing at rest once that was hidden, moved or clipped. The levels
  of before are kept, as those of another number, not cleared: each frame of a drag or a trajectory would be drawn with
  nothing hidden.
- **A still view's cull holds once what it left out cannot be in view** (`createCulledAgainst`): once a second phase
  tested that against the frame's own depth (the page store's), else once made against settled levels
  (`OcclusionPyramid.isSettled`): of the number shown now, and built after others of it. Why after others: the first
  such levels are of a frame culled against older ones, which can lack occluders. Where no second phase runs (stereo,
  XR, `hiZ.twoPhase` off) a frame is asked for while the levels are of another number (after `frameStarted`, in which a
  host may change that), for the CPU's test as they are read back, or failed to be (`HiZPass.takeCatchUp`): what comes
  into view shows a frame late.
- **Illumination's thickness is culled from behind** (WebGPU; `HiZPass.planBacks`, `BackLevels`): what lies wholly
  before the farthest back faces leaves it as it is. As the front's, in two phases: by the backs of the frame before,
  then what that left out by those drawn so far, whose levels serve the next frame too (built once a frame, 2 to 4 ms; a
  back only the second phase finds is missing in them, which hides less). None without the second phase, or in an image,
  nor for an object the frame leaves to the CPU culling alone (the levels would cost a small model more than they save).
  Why: it draws all of the view, the front's occlusion being no use to it, and was two thirds of what a full cell took
  to illuminate. It hides less than the front's: a view holds more at its far side.
- **It is drawn before the tracing input** (`TracingPass.renderInput`). Why: the passes after draw by the lists last
  culled, which have to be the front's; those from behind lack what is seen. A page store culls for the input again even
  where both are of one view with nothing to test against. Why: only a frame's own cull asks for the pages it wants.
- **Its levels hold the nearest of the backs a texel covers, negated**, so that the smallest of four is the next level's
  as the front's is. A sphere is tested by its part in view, for the front not at all where it reaches past the border.
  Why: close to the camera most of what is before the backs does.
- **An occluder grid is an estimate, and `hiZ.occluderGrid` turns it off**: what is drawn hides alone, by its depth.
  Why: the grid closes the gaps between molecules by their density, without which a dense cell hides little, but what
  shows through a gap can be missing. With it illumination takes no thickness drawn (`effects.md §4`), so nothing is
  culled from behind by it. It is loaded once a frame for both (`FrameOccluder`), and an image has the canvas's.
- **At most four frames in a row only follow the one before, the last culled by the frustum alone**
  (`FrameRequests.requestFollowUp`). Why: a host that writes in each `frameStarted` makes every frame one of another
  number than its levels, so each asked for the next, without end; the last must hide nothing by what was before it, or
  what it lacks stays missing.
- **A frame that gives no levels is culled by the frustum alone** (`DrawPass.planScene`): its depth in no texture (drawn
  straight to the drawing buffer, opaque and blended), or no opaque object to draw (`Scene.hasOpaque`). Why: neither a
  second phase nor a next frame finds what the levels of the frame before hide and this view shows (the effects turned
  off as the camera moved last, the one opaque object hidden or made transparent).
- **What was culled with the CPU's test stands for no later frame** (`createCullView`), nor do the draws recorded of it
  (a snapshot's `occlusionTest`). Why: its lists lack what was hidden then, and at the same view a frame culled by the
  frustum alone (above), or one with the test turned off, would keep them.
- **What a frame culls is submitted before its passes are recorded** (`GpuCulling.prepare`), once, and only where
  something is culled anew (a sample or a view at rest takes what stands: nothing to submit). Why: the GPU culls while
  the CPU records the passes; all of it submitted at the frame's end, a frame of a full cell drawn alone took 2 ms of 25
  longer. What the culls wrote is read after the frame is recorded: each read begun within it submitted on its own (11
  submissions a frame), and read a frame's second phase as another's.
- **What pays off at rest alone, and changes no image, is done once a view rested, no frame drawn for it**
  (`createViewRest`: draws without instances left out of its lists, `recordsCompact`). Why: no frame of it may follow
  the one that culled it, but marks over it and picks draw its lists, each empty draw with them.
- **What a cull reads back asks for a frame only where one would differ** (a room to grow, other draws, a level or a
  page wanted): reading it is quiet work (`PendingWork.track`), which no frame follows, but `whenReady` waits for from
  the cull on. The last cull's is always read, those before it as they can be, by the kind of view: a frame's, another
  of a frame, an image's (`createCullReads`). Why: the canvas draws again as pending work settles, and each of two culls
  of a frame (illumination: its thickness by the backs of before, its input by the depth) takes the other's place, so
  both are new in every frame: a view at rest was drawn without end. A view read a few times only would rest too, but
  not find what changed after.
- **What a moving view wants is told once a while, its last by a timer that is quiet work** (`createLateTell`: levels,
  far targets, sticks). No frame waits for it, but `whenReady` brings it forward: the next cull asks for what that view
  wants (`whenLevelsMade` and an image wait for that too). Why: untracked, nothing could wait for it: what read the view
  after a move slept, or took the levels of the view before.
- **A frame's jittered samples are culled as its unjittered view**, a camera's (`setJitterCullView`) and a stereo one's
  eyes, whose joint view stays (`StereoCamera.update`; a host's own view offset is no sample's, followed). Why: one cull
  for all of them, and a view that is another at every sample is never at rest: its levels were told and its samples
  begun again without end.
- **All of a frame is of the view it began with**: a sample's jitter changes the projection alone, by the view and lens
  last updated (`Camera.updateOffset`, `StereoCamera.updateOffset`), so a camera a host moves in `frameStarted` is the
  next tick's. Without the jitter it is that view again to the bit, also after samples of no view (a viewport without a
  size, a state without one: `Camera.update` keeps all of the view before). Why: a sample made its matrices from the
  state, so the samples after a move were of another view than what was culled, and the tick after found nothing
  changed: the picture stayed a blend of both.
- **What a host changes in `frameStarted` is that frame's**: where it moves the camera and updates it, the frame is
  culled for the new view (also where the host picked before that), the eyes, the scale line and the views told in
  `frameDrawn` made again; and what the levels are primed from (`OccluderGrid`) is taken after it. A further sample or
  iteration is then over ones of the view before, for that one frame: the next tick begins them again. Why: nothing
  follows such a frame, so what was made before the event stayed at rest: copies missing behind an object hidden there,
  a scale line of the view before.
- **The camera's matrices change where it counts a move, and only there** (`Camera.viewVersion`; a sample's jitter
  apart): a move too small to be one (a damped move's last steps) leaves them as they were, to the bit. So what is made
  for a view (a cull, the levels, a recording) is compared with it exactly.
- **A move is found by that count since the last frame drawn** (`ViewHistory.hasMoved`), not by the tick's own
  `Camera.update` alone. Why: any update between frames (a host's, a view prepared, a warm-up's eyes) took the change
  the tick asks for. To another view and back counts too: a frame may have been of the one between, or a pick.
- **What is not of the canvas's view is culled without its levels**: a ray's pick, and each iteration of an illuminated
  image (`ImagePass.clearOcclusion`), between which the canvas draws and sets its own on the renderer they share. Why:
  they hide what the ray or the image sees.

## 2. The overlay and the screen layer

- **The overlay's passes run only where it draws** (`OverlayHelper.isEnabled`): an object of it is visible and drawn by
  a colour pass, or is picked through the scene's depths, which its picking has of the last draw (`occluderDepth`). Why:
  the overlay asks for the scene in textures and, over a transparent scene, for its front transparent depth; an object
  kept hidden between uses would ask for them in every frame.
- **Read from the rows of its scene's draw table**, not from a count nor a synced copy. Why: the rows follow a state or
  a value at once, so an object shown draws in the next frame whatever told the canvas, with no order of syncing to
  keep.
- **Asked of it apart**: what picks (`isPicked`: also pick-only objects and those of alpha 0) and what it holds
  (`hasObjects`). Why: an object that draws nothing may still be picked.
- **Where no frame draws it, its picking stands alone**: the pick culls its objects for the view (`preparePickCull`),
  and a frame without it clears the depths its picking tests. Why: both are otherwise what the last draw left, of an
  earlier view.
- **Prepared both ways**: while it holds objects, preparing plans the frames with it drawn and without it; a state that
  turns it on or off with nothing prepared since the last commit holds the frames until what they need is ready. Why:
  the scene itself then draws into other targets, and its draws would be skipped for a frame while those pipelines
  compile. The targets only the other way needs are not kept (`PassTargets.releaseUnused`).
- **The scale line's unit is a param** (`ScaleLineParams.unit`): Å, nm, or by the length (`auto`). Why: a figure's units
  are its author's, one over several views of different scales.
- **The scale line and its label have one halo** (`labelOutline`, `labelOutlineColor`; 0: none), a plugin's in the
  background's color. Why: grey over a grey surface is not read, on the canvas or in an image.

## 3. Images

An image pass (`ImagePass`, `Canvas3D.getImagePass`) draws the canvas's scene with its own camera, targets and props.

- **The canvas's camera at each render**: its snapshot and its fixed clip (`Camera.setFixedClip`), cleared with it. Why:
  an image shows what the canvas shows; copied apart, as in the snapshot a clip a host fixed would be saved and restored
  with every state.
- **Marks no frame applied yet are applied before an image**, and the canvas draws its next frame with them. Why: a
  canvas without frames (headless) applies them nowhere else.
- **Its props are its caller's**: the viewport's screenshot and the headless one give it the canvas's post-processing
  and marking (headless, a marking set on its image pass stays). Why: a mark is part of what the canvas shows; a preview
  or an export may want another.
- **The headless canvas's camera is orthographic by default** (`defaultCanvas3DParams`), where the viewer's is
  perspective. Why: an image made without a view set by hand is a figure, its sizes comparable across it; a perspective
  is the viewer's, for depth while moving, and is set where an image is to show the viewer's view.
- **Its CSS pixels are the canvas's, as laid out** (`ScreenHelper.pixelScale`: the frame's height over the canvas's,
  times the scale the view is shown at, §4): lines, fixed-size labels and gizmos, the axes, the scale line and
  occlusion's levels take the share of it they take on the canvas, and layers by size on screen change where they do
  there. Why: an export looks like the canvas, larger, and the same whether the view is shown small or whole.
- **One laid-out height** (`ImageTiles.laidOutHeight`), for the render, the tiles' reach and Struct\*'s export plan; the
  scale read at each render. Why: another in one of them shows the tiles' seams in the occlusion; a pass is kept between
  renders.

## 4. The scale a view is shown at

`Canvas3D.setShownScale(scale)`: the size a view is drawn at over the size it is laid out at, for an app that draws many
views on one canvas again at the size each is shown (a zoomable board: its zoom).

- **One ratio**: a CSS pixel of the view is the context's pixel ratio times the scale in device pixels
  (`ScreenHelper.pixelRatio`), as in images. What is sized in CSS pixels follows it: lines and points, fixed-size labels
  and gizmos with the overlay's planes, the axes and the scale line, multi-scale occlusion, the widths a pick draws, a
  hovered bond's atoms, the frame events' ratio. Why: a view shown at 12% with whole labels and lines is covered by
  them.
- **A method, not a prop**: where the page shows the view now, not how it looks. Why: a zoom of the page would enter
  states and the undo history. A value not finite or not above 0 is ignored: a place on a page has no size for a moment.
- **1 where the picture is stretched** (a CSS transform on the canvas). Why: the browser shrinks the lines in it with
  the rest, the scale would shrink them twice.
- **Of the view, not the context**: views share a context's passes, so what those hold of it is set at each frame and
  image (`PostprocessingPass.screenScale`), never by the setter.
- **Two CSS heights in the shaders**: `uCssHeight`, the view's (`Renderer.setPixelRatio`'s `viewRatio`: not derived from
  `uPixelRatio`, which a pick sets for its own target), for what is sized in its CSS pixels; `uDrawnCssHeight`, the
  device's, for what goes by the pixels drawn, with `LodView`: the levels of detail, a far tube's least width (a pixel:
  thinner it falls between the pixels' centers), the site colors, and on the canvas the layers by size on screen. Why: a
  small view needs no more detail than its pixels show, on the canvas and in a small image.
- **Not the pointer**: the size of the pick targets, the pick padding and `preferAtomPixelPadding` stay. Why: a finger
  is as large at any zoom.
- **Cheap at each step of a zoom**: uniforms and the scale line; no target made, nothing compiled.

## 5. Compiled at rest

`Canvas3DAttribs.idlePrecompile`: while the canvas is at rest, what the props likely next draw with is compiled, so that
a feature's first use waits for nothing (`idle-precompile.ts`, the scheduler; `likely-props.ts`, the candidates).

- **Toggles of the props as they are, one change each**: illumination, the other projection, each effect, the other
  transparency modes, in this order. Why: what a click changes, the slowest to compile first; two changes together or
  another quality multiply what is compiled for a small chance of use.
- **The picture's, not the hover's**: what a hover draws with a toggle on is left to the warm-up after the change. Why:
  it is ready 0.15 s after it, and would be a compile more for each effect.
- **Not in the way of a frame**: planned and begun in `requestIdleCallback` only, half a second after the last frame and
  with nothing awaited; two compiles at a time. Why: a compile cannot be stopped, so a frame's own waits behind those
  begun. Without `requestIdleCallback`, or where a compile blocks (WebGL without `KHR_parallel_shader_compile`), nothing
  is compiled ahead: a timer cannot tell idle time.
- **No pending work until a frame asks for it** (`GraphicsResources.collectCompiles`, `Compile`): it asks for no frame
  and holds no image. A frame that needs one still waiting or compiling has it from then on as its own; so has one that
  asks for its status alone (`getProgramStatus`: a background of a shader draws nothing until that says ready).
- **Dropped and planned anew** as the scene or the props change; at most 256 compiles a canvas. Why: what is compiled
  stays for the context's life, with its memory.
- **Planning makes passes, not their targets**: what is planned is never drawn. What such a pass loads (SMAA's lookup
  images) is no frame's work either until one needs it (`GraphicsResources.isCollecting`). Why: work that settles draws
  a frame, which starts an illuminated image over.
- **On by default, off in headless canvases**: one draws what it is asked for and is gone.
