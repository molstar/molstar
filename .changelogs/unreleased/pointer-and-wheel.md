## Core

- [5.x] Fix the pointer in a canvas with a CSS transform: `InputObserver` (and `eventOffset`) give the element's own
  pixels, so a pick, a drag and a pinch land where they point; the new `clientToLocal` and `shownScale` do the same for
  other parts

## Seq*

- Fix pointing, the header menu and the hover card in a view shown at another size than it is laid out (a CSS transform)

## UI

- Fix the wheel doing nothing over a view in a band with nothing to scroll of its own
