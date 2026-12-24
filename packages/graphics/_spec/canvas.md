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
  content growing a little each commit is not followed.
- **The view's frame in whole pixels**: the `viewport` prop's frame (`setViewFrame`) is in whole drawing buffer pixels,
  a `static-frame`'s CSS px times the pixel ratio rounded as a `relative-frame`'s shares are. Why: per-pixel buffers
  (the sphere raster's visibility, the pick's targets) are sized from it, and a fractional ratio (1.7) made their sizes
  fractional.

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
