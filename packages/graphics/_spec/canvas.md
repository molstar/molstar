# Canvas

The canvas (`canvas3d/canvas3d.ts`): its frame loop, what draws a frame and what a frame draws, and what an image of it
takes from it.

## 1. Frames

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
- **`create` sizes the passes to the drawing buffer** (`Passes.syncSize`): nothing done where the size is theirs. Why: a
  canvas sized after its context was made, and before its `Canvas3D`, drew nothing until a resize; the passes may be
  shared with other views.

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
- **Where no frame draws it, its picking stands alone**: the pick culls its objects for the view (`prepareOverlayCull`),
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
  occlusion's levels take the share of it they take on the canvas. Why: an export looks like the canvas, larger, and the
  same whether the view is shown small or whole.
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
  thinner it falls between the pixels' centers), the site colors. Why: a small view needs no more detail than its pixels
  show, on the canvas and in a small image.
- **Not the pointer**: the size of the pick targets, the pick padding and `preferAtomPixelPadding` stay. Why: a finger
  is as large at any zoom.
- **Cheap at each step of a zoom**: uniforms and the scale line; no target made, nothing compiled.
