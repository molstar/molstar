# An app's document: what it said last, kept with its cells

K1 and K2 of [cdn-and-call.md](cdn-and-call.md), after [the review](../reviews/code-mvs-page.md) and a second reading. Built; the rules are in
the specs (`packages/struct/mvs/runtime/_spec/load.md` §2 and §7; plugin › Loading › MolViewSpec, Commands › Runner,
Security). Here: the choices, and what differs from the paper.

## The rule

What the document says differently from its record is written, and nothing else. Never what is there: what others
changed meanwhile is theirs until the document speaks of it.

| When | What happens |
|---|---|
| first load | no record: all is written, the camera is due |
| update | changed params, flags, tags, parents, dependencies, canvas items; the camera if it is said differently |
| a person hides, removes | stays until the document says that node differently |
| a person changes a picture's color, size, level or opacity | each stays until the document says that one differently |
| one removal, one difference in it | all of it comes back, dependents included |
| something new in a node a person hid | hidden with it |
| an item no longer named | the value before any document comes back, or what another document says, unless somebody changed it |
| undo, redo | record and cells go together, the canvas by Struct\*'s level; the camera stays |
| a session opened | refs are kept, nothing is rebuilt; its camera is the saved one |
| a canvas that comes later | items and camera are written when it comes, no step |
| a part failed | it waits; `retry`, and what failed outside an update, is tried again |

## What building it changed

- **Names**: `document: 'main'`, not `page`; `loadMVSDocument`, `mvsDocumentPrefix`, `struct.mvs.document-*`.
- **A model has no key.** Keyed by its structures' `ref`s it gave their unnamed siblings a new identity when one got a
  name. A `ref` below pairs models before anything else.
- **The camera waits for something drawn too**: a canvas keeps no camera over an empty scene, and frames what comes into
  one. So a document that mounts its camera first and its structures later keeps it.
- **A record with something due** (an undo's) is written whenever it comes, not only when a canvas does. A session's
  record of the canvas is not believed: what waited in it is written when the document is said again.
- **Every read has an owner**, the canvas's images too: kept with the value, for an undo, another document's update and
  a later canvas write it back for somebody else.
- **Files before the lane** (point 15): held by the asset manager, which has each URL once, so nothing is held twice.
  Only `download`s are known then; an archive's and a theme's reads stay in the lane. A read that failed there is not
  repeated in the lane (`withFailed`).
- **Trust by content**: what runs in a document's scope is only what the document says. A record from a session gives no
  trust, and refs and versions in a file prove nothing: its cells are compared, transformer and params, before anything
  of theirs is read.
- **One queue a name**: numbered at the call, rights first. One that waits is answered when the newer one's fate is
  known: applied, it is overtaken; stopped, refused, invalid or failed, it goes on. `retry` is handed on always, `camera`
  only for the same camera.
- **Params by branch**, for pictures only: the colors, the sizes and each param of the type are things of their own.
- **The same again** is answered before anything is read, from the source kept with the record it wrote.

## Tensions

- A part a person removed stays away though the document lists it: say it differently, or offer Undo.
- A stranger's session can carry a record and so keep a picture's look, or have a part of the document removed: it reads
  nothing by that. It can move a structure, hold back the camera and hide cells too. An app that opens those names its
  document apart, or clears first.
- A camera that waits over an empty scene is applied at the next update after something is drawn, a file a person opened
  included.
