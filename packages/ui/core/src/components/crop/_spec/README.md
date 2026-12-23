# Crop: the specification

`packages/ui/core/src/components/crop/`: a box over a picture that says what of it is kept. Its box and rules are
[picture](../../../picture/_spec/README.md) §3. Code comments cite its section (`crop §1`).

| File       | What                                                   |
| ---------- | ------------------------------------------------------ |
| `crop.tsx` | `Crop`, `CropProps`, `CropLabels`, `DefaultCropLabels` |

## 1. The crop

- **Over any picture**: the children (an image, a canvas, a drawing), and what else the app lays on it, under the box
  (`cropStyle` places it). The value is the app's (`value`, `onChange`); `size` is the picture's own pixels, whatever it
  is shown at; `minSide` the smallest side in them.
- **By pointer, a mouse or a finger**: a drag on the picture draws a box, on an edge's or a corner's handle resizes it,
  inside moves it. A press that goes less than 4 px on the page draws none, so a click beside the box keeps it. The
  handles lie inside the box, so none is past the picture; what takes their press is 24 px and reaches out of the box,
  so the inside of a small box still moves it. A drag scrolls nothing and selects nothing.
- **By keys**: an arrow moves the box by a pixel of the picture, Alt and an arrow moves its right or bottom edge, Shift
  ten; Delete clears it. With no box, Alt and an arrow begins one from the picture's own edge. What a key did is said
  when it is let go, in pixels. Alt is the crop's here, so an arrow with it holds an edit as one without (field §3
  leaves it to others); with Ctrl or Cmd the keys are the page's.
- **One drag or one held key is one edit** (`fieldEdit`, field §3): one undo step of the host's `gesture`; Escape, a
  pointer lost or the crop gone gives the box back. A host whose crop is more than a box (one that follows the content)
  puts that back in `gesture.cancel`.
- **No stop for Tab before there is a picture** (`ready`). Why: until then it has no size to see the focus on.
