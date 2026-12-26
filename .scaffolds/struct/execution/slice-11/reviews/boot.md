# Review: slice-11, boot

**Verdict: build with changes.** Replace D1 by static imports; specify D3's in-flight canvas before anyone builds it; redo D2's detection.
Paths are under `packages/struct/` unless said. [V] read in the code, [I] inferred.

## Findings

**1. `boot` is not needed: import statically what creation always awaits.** [V]
- The reason against ("a build that leaves a part out could no longer leave out its chunk") does not hold. `plugin/package.json:15` has
  `sideEffects: false`. The chunks are imported only by their own feature's module, and those features are values only the specs and the entries
  name (`spec-minimal.ts`, `spec-full.ts`, `default.ts`, `index.ts`). No feature composed: no module, no chunk.
- A chunk `init` awaits is in the start already, only later. `boot` names each import twice (list and `init`), so it needs a test against drift.
- It also hides a wave: an esbuild chunk's own static imports are found only once it arrives (audit: particles in "two waves"). A test that
  counts `import()` calls passes and the network still queues. The entry names its static closure directly (LOAD-5). [I for embedders' bundlers]
- **Change**: static imports for the catalog (`reporting/codes.ts:39`), `structure/index.ts:618`, `selection/languages.ts:24`,
  `data-loads/index.ts:368`, `trajectory/index.ts:502`, `volume/index.ts:594`. Particles and the volume engine go to LATE, so `boot` would have
  no user left. Creation requests the extension host's module itself; the viewer requests backend and `view-props`.
- **Gains**: no API, no drift; `startBytes` and the preload links see the set with no new code.
- **Loses**: the start budget and `plugin-size.md`'s figures rise to the truth; a failed chunk fails the page's script, not
  `struct.compose.feature-failed`.
- If `import()` must stay: `load?: () => Promise<T>` and `init(ctx, loaded: T)`, one import, handed over, so it cannot drift.

**2. D1 cannot be built as written.** [V]
- "Before its first await": the parts are known only after `compose(spec)` (`plugin.ts:154`), which follows the awaited catalog (`:148`) because
  its errors use the texts (`compose.ts:43`).
- "The canvas's backend when a canvas is given": `createStructPlugin` is given none (`plugin-types.ts:41-54`). The canvas host is the viewer's
  option, and the backend depends on the kept device setting (`viewer.tsx`, `deviceCanvas`).
- Requested promises need a handler at once. Without one, a failure during an earlier `init` is an `unhandledrejection`, on which the page drops
  the splash (`index.html`, `splash-script`).
- "Every `import()` held" names no way to hold a native `import()`.

**3. A load before the canvas breaks MolViewSpec.** [V] The audit's "nothing found forces the order" is wrong.
- `mvs/runtime/src/camera.ts:146` reads `plugin.canvas3d!.camera`: a file with a `camera` node throws with no canvas.
- `mvs/runtime/src/load.ts:418` writes canvas props only when a canvas exists: background and effects are lost for good.
- So `?mvs-url=` would fail or not by which arrives first.
- **Change**: fix both for headless use first, with a test (they are bugs in Node today), or make `data.load-mvs` wait for the attach (4).

**4. The attach in flight has no owner.** [V]
- `EngineViews.attaching` is private and `settle` does not count it, so `await viewer.settle()` then `plugin.views.value[0]` finds none.
- `viewer.dispose()` during it: the detach is pushed only after the attach (`viewer.tsx:632-634`). With the plugin kept, the canvas attaches to
  a removed element, `xr.bind` runs after `xr.unbind`, and `views.max` 1 refuses the next viewer's canvas (`engine/views.ts:57`).
- `camera.frame` with no canvas frames for `headlessSize` (`camera/index.ts:205-218`) and the attach applies it (`:491`). A load that beats the
  canvas is framed for the wrong aspect [I: the visible effect]. Other camera commands are refused (`struct.view.none`).
- **Change**: `EngineViews` publishes "attaching"; `settle` counts it; `camera.frame`, `export.image` and MolViewSpec wait for it; disposal
  awaits it, then detaches.

**5. D3 names no API, and a host's contract changes.** [V]
- Today a page with no graphics makes `createStructViewer` and `createViewer` reject (`host.ts`, the catch after creation); a host's fallback
  hangs on that. After D3 they resolve.
- `viewer.view`: I found no reader in the repository. `plugin.views` is already the state to await.
- **Change**: remove `StructViewer.view` before the first publish; add one state for what `plugin.views` cannot say, e.g.
  `canvas: ReadonlyState<{ status: 'none' | 'making' | 'ready' | 'failed'; error? }>`. Name it in the draft, with what the stage says, a
  retry, and a `[Breaking]` note.

**6. D2: "its formats are detected" is false for particles.** [V]
- `Particles` declares no `formats`; its readers are engine entries in the late chunk (`particles/index.ts:386-391`). Before it, `.star` is
  `struct.data.unknown-format`.
- Worse: the particles' mmCIF reader takes `.cif` and `.bcif` at priority 10 by looking at the bytes (engine
  `formats/particles/mmcif-assembly.ts:123-131`). Without it a CellPack file opens silently as a structure.
- So every unnamed `.cif`/`.bcif` (a drop, `?url=`) waits for the 240 kB; `?pdb=` names its format and does not.
- Detection is synchronous in five places (`load/files.ts:71`, `pipeline.ts:523,699`, `volume/run.ts:206`, `sequence/runtime.ts:476`).
- **Change**: reuse `state: 'lazy'` and `loadedFormat` (`pipeline.ts:295`), which already wait for a lazy owner. The feature declares its
  formats; the CellPack test, small, stays in the start. Then only a real particle file waits.
- Also undecided: a late `init` that fails (all or nothing is over: say it, offer retry) and one that ends after `dispose` (undo at once, as
  `makeHost` does, `plugin.ts:525`).
- Sessions: no composed feature lists the particle transformers, so `session/read.ts:152` keeps them as placeholders whatever arrives.
  "A session's open waits" fixes nothing until they are listed.

**7. D4 does not say how the build learns the set.** [V] A `() => import()` in an object is not in esbuild's metafile as "boot". Finding 1
removes the question. The backend stays: a static link cannot know WebGPU from WebGL2, so a `modulepreload` wastes 157 kB on the wrong
browser; request it by script. The budget file counts raw bytes (`start-closure.mjs`), the plan's 2,325 kB is gzip on the wire with headers.

**8. RETURN is underspecified.** [V unless said]
- v5's worker deletes every cache of the origin but its own (`data/pwa/sw.js`, `deleteOldCaches`), so each v5 release empties Struct\*'s. Scopes
  do not overlap (`/viewer/`, `/struct-viewer/beta/`); caches do. Fix v5's to its own prefix, and never copy that code.
- A worker does not control the visit that installs it: with no list to fetch at install, the second visit still pays. [I]
- Nothing evicts old chunks. Leaving `beta/` needs a worker that removes itself.

**9. MERGE names no mechanism.** esbuild has no manual chunks, and cutting by size failed. Say how, as one file, or drop it.

## Gate 0

1. Resolve before the canvas: **agree**, once 3, 4 and 5 are in the design.
2. Splash gone at the shell: **agree**.
3. Service worker: **disagree for now**. Its case (4.8 s on return) is mostly the queue BOOT removes. Measure again after MERGE.
4. Merge: **agree**, after BOOT, as one file.
5. Particles late: **agree**, but the stated cost is wrong: without 6 every unnamed mmCIF waits too.

## Buildable

- Order: LOAD-BENCH, BOOT (now small), headless MolViewSpec and the attach's state, SHELL-FIRST, SPLASH. SHELL-FIRST is the core lane, not BOOT.
- LATE waits for ui ACTIVITY (`struct-polish.md`); the plan does not say so.
- "Same whichever part arrives last" needs its cases: CellPack `.cif`, `.star`, MolViewSpec with a camera, dispose during attach, a failed late chunk.
- Specs also touched: `frame.md` (Creation), `panels.md` (Canvas host).
