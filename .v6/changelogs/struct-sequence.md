## Struct\*: the sequence band

- The sequence band joins the canvas seamlessly; chain names and residue numbers share one row; the zoom rail is
  always shown; tracks sit in wells.
- Hovering a residue in the band shows the canvas's hover label.
- An assembly's copies of one chain show as one block (`A ×60 · copy 1`), and a hovered secondary-structure element
  lights one copy.
- Text mode wraps the sequence across the band in whole groups, centred, and fills the band's height; a Compact text
  style.
- A plain vertical wheel over the band scrolls the page unless the band itself scrolls.
- Seq\*: new options `render.blocks.labels: 'ruler'`, `render.navigator.rail.atFit: 'shown'`,
  `pointer.verticalWheel: 'page'`, and the host options `setFillHeight` and `setTextDensity: 'compact'` (defaults
  unchanged).
