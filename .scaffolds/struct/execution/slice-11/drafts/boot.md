# The start: nothing is queued, and the shell does not wait for the canvas (draft)

For `design/composition.md`, Creation. Evidence: [load.md](../audit/load.md). Rewritten after [a review](../reviews/boot.md): the first draft's `boot` list
is dropped for plain imports, and what a canvas on its way breaks is added.

## Decisions

**D1. What creation always awaits is imported statically**: the message catalog, the hierarchy presets, the transpilers, the load and
trajectory formats, the volume kinds. Creation asks for the extension host at once when it is composed; the viewer asks for the canvas's
backend and `view-props` as it starts.

- Why no declared list: it names each import twice and can drift; a chunk's own imports would still queue behind it. A build that leaves the
  feature out loses its code as before (`sideEffects: false`, one importer each).
- The start's budget and the preload links then see the true start with no new code: the figure rises, the bytes do not.
- An `import()` awaited inside `init` or creation is refused by a check; a late part's (D2) is not one.

**D2. A part the first screen does not need registers late**: particles, then the volume engine.

- It says what it reads from the start: its formats are declared as a lazy extension's are (`state: 'lazy'`, `loadedFormat`), and the small test
  that tells a CellPack mmCIF stays in the start. Else such a file opens silently as a structure, or every unnamed `.cif` waits.
- A late `init` that fails is said with a retry; one that ends after `dispose` is undone at once.
- The particles' transformers are listed for sessions: today a session keeps them as placeholders.

**D3. The viewer is up before its canvas.** `createStructViewer` resolves with the shell usable.

- **The canvas's making is a state**: `canvas: ReadonlyState<{ status: 'none' | 'making' | 'ready' | 'failed'; error? }>`. `settle` counts it.
  `viewer.view` goes (nothing reads it; `plugin.views` says it).
- **What needs the canvas waits for it**: framing the camera, an exported image, MolViewSpec. Else a quick load is framed for the wrong size.
- **MolViewSpec works with no canvas** (first, a fix of its own): a camera node reads `plugin.canvas3d!` and throws (`mvs/runtime/src/camera.ts`), and
  the canvas's props are dropped (`load.ts`).
- **Disposal** waits for a canvas being made, then detaches it.
- **No graphics**: creation no longer rejects; the state says `failed`, the stage says why with a retry. Breaking for a host whose
  fallback hangs on the rejection: said in the change log.

**D4. The page hands over at the shell.** The splash has no least time; if the star has not shown yet there is no fade.

## Not taken

- **A `boot` list on each part**: see D1.
- **The page's preload links alone**: they halve the app's wait and do nothing for an embedder.
- **Every `init` at once**: the order of registration is a rule others rest on.

## Tensions

- `plugin/_spec/architecture.md` (Lifecycle) says every `init` is awaited: D2 is an exception, written there.
- `viewer/_spec/panels.md` (The splash) says "no sooner than a second"; the code says 250 ms; D4 replaces both.
- `workspace/plans/plugin-size.md` counts the static start only and says a part loaded right after "helps the first response": corrected by D1.
