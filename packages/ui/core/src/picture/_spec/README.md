# Picture: the specification

`packages/ui/core/src/picture/`: what an app that makes a picture decides before it is made: its size, its format, its
crop. No DOM and no styles, so a headless host plans as a page does. Drawing the crop is the
[crop](../../components/crop/_spec/README.md)'s. Code comments cite its sections (`picture §1`).

| File          | What                                                                                                                                                        |
| ------------- | ----------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `size.ts`     | `NamedSizes`, `CanvasMaxSide`; `PrintSize`, `PrintUnit`, `PrintLimits`, `toMm`, `shownLength`, `printPixels`, `lengthPixels`; `sizeProblem`, `mostDpi` (§1) |
| `format.ts`   | `PictureFormats`, `pictureFormat` (§2)                                                                                                                      |
| `crop-box.ts` | `CropBox`, `clampCrop`, `dragCrop`, `drawCrop`, `growCrop`, `croppedTo`, `cropMin`, `cropPixels`, `cropStyle` (§3)                                          |

## 1. Its size

- **Sizes by name** (`NamedSizes`: HD, Full HD, 4K, 8K) are data: an app lists them with its own, the size of what it
  draws first among them, in its own word.
- **A print size is kept in millimetres**, whatever unit it is typed and shown in (`toMm`, `shownLength`: a tenth of a
  millimetre, a hundredth of an inch). Why: a switch of the unit is then no change of the paper, and no rounding shown
  is ever the size made.
- **What a size may be is the caller's** (`SizeBounds`): the smallest side always (what still says something is the
  app's to know), the largest and the pixels in all where something bounds them (`CanvasMaxSide`, a format's `maxSide`,
  memory). `sizeProblem` says which bound, not a sentence; `mostDpi` what a print too large could have.

## 2. Its format

- **What a format holds is in its row**: transparent pixels, a quality to write at, light above white, the largest side
  its files can say; its type and extension. A form shows and hides its fields by these, never by a format's name. Why:
  a list of names at each place misses the format added later.
- **What a page can encode is not here**: it is asked of a canvas, by the app that encodes.

## 3. Its crop

- **Fractions of the picture, from its top left**; no box is the whole picture, and a box that is the whole picture is
  none (`croppedTo`). Why fractions: another size keeps what is in the box.
- **Inside the picture, never under a smallest side** (`cropMin`: pixels as fractions), by every way it changes: a drag
  of an edge or a corner leaves the opposite ones where they are, a move keeps the size, a box drawn keeps the corner it
  began at.
