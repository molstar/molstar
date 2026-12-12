# Draft: four options of the canvas and the page store

For [page-store](../../../design/page-store.md), [interaction-picks](../../../design/interaction-picks.md) and
[trackball](../../../design/trackball.md); folded into them when agreed.

## O1: a page store placed by the representation's transform

The representation's `setState({ transform })` (`target/representation.ts:577–611`) places its visuals
(`Visual.setTransform`); the store's object takes visibility and pickability alone (`:605–606`). The store takes the
transform too: composed with the poses where they are composed (the paged cull), its object's bounding sphere the
transformed sphere, picks and marks by slot as before. Why: a caller placing a store (a scale between units, a move)
would otherwise copy every page's positions.

## O2: the canvas's picks optional, and the id on the events

`Canvas3dInteractionHelperParams.picking` (`'on'` | `'off'`, default `'on'`): off, a move and a click run no identify
(`interaction-events.ts:98–121`) and the hover and click events fire with `EmptyLoci` and no position. The hover and
click events carry `pickingId` where a pick made their loci. Why: a host with its own picking pays twice today, and a
click's synchronous identify on WebGL stalls the frame.

## O3: zoom about the pointer

`TrackballControlsParams.zoomAbout` (`'target'` | `'pointer'`, default `'target'`). With `'pointer'`, a wheel tick
(`trackball.ts:724–737`) or a pinch (its centre) scales the eye's distance as today and moves the target toward the
point P where the pointer's ray meets the plane through the target facing the camera, by the same fraction:
`target' = P + (target − P) · factor`, the eye kept at its new distance from it. The clamps (`minDistance`,
`maxDistance`, `radiusMax`) as for the target. Why: callers empty `scrollZoom` and repeat its factor and clamp.

## O4: a value written in `frameStarted` drawn that frame

`Canvas3D.update` (`canvas3d.ts:2621–2626`) sets `forceDrawAfterAllCommited` and wakes the loop, so a value written each
frame forces the frames after its last write (up to 3 measured). An `update` made while `frameStarted` is emitted is
committed before the frame draws and sets no forced draw. The first item traces the frame (where `frameStarted` runs,
when the commit lands) before the rule is built.
