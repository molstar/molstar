## Graphics

- `Canvas3D.setShownScale` (and `shownScale`): for an app that draws many views on one canvas at the size each is shown,
  such as a zoomable board. Lines, fixed-size labels, gizmos, the axes and the scale line shrink and grow with the view
  instead of keeping their size on screen; images stay as of the view at its full size
- Fix fixed-size labels and gizmos (`screenSize`) in images of another size than the canvas: they kept their size in
  pixels, so an image twice the canvas's height had them at half their share; they now take the share they have on the
  canvas, as lines and the axes do

## Struct\*

- The camera's pixel size (`models.camera.perPixel`) and the export plan follow the scale a view is shown at
