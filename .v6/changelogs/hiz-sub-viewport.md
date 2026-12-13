## Graphics

- Fix Hi-Z occlusion culling in a viewport framed in the canvas (`static-frame`, `relative-frame`: a panel docked
  beside the view): the depth pyramid spanned the drawing buffer while the tests read it as the viewport's, so objects
  were tested against the depth of another part of the screen and hidden where they were in view (bands of a
  cellPACK membrane missing).
