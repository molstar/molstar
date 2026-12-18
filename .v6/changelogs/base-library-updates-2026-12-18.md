## Shared library fixes: graphics, ui, core and Seq\*

- Graphics: a `static-frame` viewport is rounded to whole device pixels, as a `relative-frame` is, and the sphere raster
  sizes its visibility buffer from whole pixels (at a fractional pixel ratio every frame failed with an invalid storage
  buffer range)
- Graphics: the trackball reads a drag's points as the element's CSS px times the pixel ratio; a pixel ratio changed
  under a held drag no longer turns the camera tens of degrees for a few pixels, and a pinch pans by its centre
- Graphics: a pick reads at the ratio its targets were sized at (`PickPass.pickRatio`), not past them while a pixel ratio
  change is pending
- Graphics: `waitForGpuCommandsComplete` settles after a WebGL context loss
- Graphics: a destroyed merged paged culler issues no read of its draw records (no "used in submit while destroyed"
  WebGPU warnings while store objects come and go)
- Graphics: `Canvas3DFrameView.viewport` documented as the camera's viewport, its origin the backend's
- Core: the input observer reports a key let go wherever it is let go (a key pressed on the page and released in a field
  that took the focus), and lets every held key go when the window loses focus: trackball key moves no longer run on
- UI: a rail button pressed to fold its column shows no hover shade until the pointer leaves
- UI: the shell's tooltips reach its menus opened at the app's root; nested tooltip layers show one tip
- UI: tooltips wrap at their width instead of ending in an ellipsis; a greyed menu row's reason shows beside the menu
- UI: `Row` takes an `end` slot after its value
- UI: a status message's actions with an icon drop their words before the message's words are cut
- UI: `TimelineRow`'s `controls: 'start'` lays a host-column row's controls out from their start
- UI: `ViewPlacements.overSize` draws an over view at a size, the content outside it undimmed and pickable
- UI: the compact sheet shows the view of every `show` (`ShellModel.lastShow`), and a folded or rested group's view
  leaves it
- Seq\*: pLDDT colours use AlphaFold DB's bands (> 90, > 70, > 50); a binned palette can be closed above
  (`closed: 'above'`)
- Seq\*: codon maps read every NCBI genetic code (`table` 1–6, 9–16, 21–33), e.g. 4 (UGA tryptophan)
- Seq\*: `emphasis.minBandPx` gives the selection's and highlights' bands a least width in CSS px (default 0: as before)
- Seq\*: `setSectionFolded` loads the groups chunk itself, so the folded line draws
- Seq\*: a section's `summary` names the track its folded line draws (language 0.13.0)
