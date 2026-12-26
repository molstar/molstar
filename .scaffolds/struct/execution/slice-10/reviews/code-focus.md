# Review: FOCUS and its end (2026-12-25)

Read in headless Chrome with real events and 15 breaks (12 noticed). In a fix lane, 1 to 5 read again after.

1. A real double click on a residue ends the focus: the first click moves the camera, so the second hits something else.
2. An end click that slips 2 to 3 px counts as the person's turn and leaves the camera behind.
3. A step's camera and 4. a load's framing are undone by the focus's end. The rule now: whoever sets the camera on purpose drops the way back; only a spin or a rock does not.
5. Camera keys do nothing after a click on the canvas.
6. A band zoom that changes nothing counts as the person's. 7. An assembly switch strands the band's zoom. 8. Words of a band double click; a band showing another structure.

Holds: camera and band return together from every other gesture; menus close first; Select mode keeps its own click; undo, redo and a failed load leave it right.
Not checked: real touch hardware.

Fixed the same day, with the pinch (it followed `zoomSpeed`, not the fingers; HEAD and v5 too); being read again.

Second read: 1 to 7 and the pinch hold (both backends, the wheel as HEAD). Two rests with LOOKS, then closed: a drag during the focus's own move turns nothing and strands the
camera; a session opened during a focus keeps the focus's camera. Accepted: a turn starts 3 px later; a second click within 500 ms is a double click.

Both rests fixed the same day, each with a test that was red: closed. A drag in the middle of a story step was not tried in a browser.
