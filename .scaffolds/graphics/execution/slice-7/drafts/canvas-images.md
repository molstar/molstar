# Canvas images: the canvas and its images draw what their settings say

## Intent

A reader of a setting knows what the frame and the image do with it: a layer that draws nothing costs nothing, an image
is cut, marked and scaled as the canvas is, and where it differs on purpose it says so.

## As it stands

- **The image pass** (`canvas3d/passes/image.ts`, `Canvas3D.getImagePass`) draws the canvas's scene with passes, targets
  and a camera of its own. Each render copies the canvas camera's snapshot, sets the image's viewport and crop (a tile's
  part of the frame), and updates it. Its props are its own: what it takes of the canvas's, its caller passes.
- **The overlay** (`helper/overlay-helper.ts`, `passes/overlay.ts`) is a scene of its own (gizmos), drawn over the finished
  image with its own depth, tested against the scene's opaque and front transparent depths; its picks test against the
  depths of its last draw. An image leaves it out unless asked.
- **The scale line** (`helper/scale-line.ts`) is an object of the screen layer: a round length at the camera's target, its
  label made again only when the value changes.
- **An image geometry** (`geo/geometry/image/`) is a textured quad. Its fragments take the texels' alpha, or the
  object's where an iso level cuts it; it is drawn in the opaque and the transparent pass, each keeping its own
  fragments.

## Decision

| Rule | Why |
|---|---|
| The overlay's passes run where an object of it draws: visible, with something to draw in a colour pass, or picked through the scene's depth. Read from its scene's draw rows, which follow the objects at once, so no order of syncing matters | an object kept hidden between uses asked a depth pass of every frame of a transparent scene |
| Pipelines and programs are made ready for the overlay shown and hidden while it holds any object; picking asks for pickable objects, apart | a state alone shows or hides it, and prepares nothing: its first frame would skip draws |
| An image geometry says that its fragments are as opaque as the object (`opaque`); at alpha 1 it then draws in the opaque pass alone. Never read from the texels | scanning texels costs each update; only the maker knows |
| The canvas camera's fixed clip is the image camera's, and cleared with it | in the snapshot it would be saved and restored with every state |
| The scale line's unit is a param: `auto`, `angstrom`, `nanometer` | a figure's units are its author's |
| A cylinder of no length adds nothing to a mesh | it has no direction: a singular matrix and triangles without area |
| A headless image is orthographic by default, said where it is set, and takes the canvas's marking unless the caller gives the image its own | perspective would alter every image taken by default; a mark seen on the canvas is part of what it shows |

## Defaults

As now: the scale line off, its unit `auto`; the overlay left out of images; the headless camera orthographic, its field
of view 90 degrees. What changes by default: a marked scene's headless image shows its marks.

## Rejected alternatives

- The overlay's visibility synced by the canvas and counted there: a second record of what the rows hold.
- Alpha scanned per texture: the cost of an upload again, for what the maker knows.

## Consequences

`_spec/canvas.md` gets the overlay's and the images' sections; the headless screenshot's comment names its camera.
