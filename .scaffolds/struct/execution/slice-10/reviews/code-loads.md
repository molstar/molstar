# Review: files read before the lane, `plugin.models.loads`, the ✕ on a load

Read 2026-12-25, uncommitted tree. Paths under `packages/struct/plugin/src`. "Seen": a probe ran it; "read": from the code.

## Faults

1. **High: `load(); color-by(...)` fails when the theme reads a property.** `commands/runner.ts` `ahead` › `start`: `before(signal)`
   starts at once, against the scene without the load it waits for; its throw is kept as `FailedBefore` and thrown after
   the load landed. Seen: nothing loaded, by code, `data.load-entry 1cbs` then `representation.color-by {target:'polymer'}`
   with a theme that has `ensureCustomProperties` → `struct.target.no-structure`; with `before` taken off it colors.
   With a structure there already, only that one's property is read before; the new one's is read in the lane.
   Cure: a run with `waits` calls `before` after them, not beside them. (Themes without a property are right.)
2. **High: a password in an address is shown.** `load/subject.ts` `fileOf`: an address without a path gives its host part.
   Seen: `data.load-url https://user:PASS@a.test/?id=…` → row and task pill `user:PASS@a.test` (it stays, as the refusal
   is a failed row; the Log's line is redacted). A `data:` address gives the tail of its content, `fixture:big.cif` itself
   whole (`progress.test.tsx` now expects that). Cure: the last part of `new URL(url).pathname`, else the host, else "File".
3. **Medium: a session file opened by drop waits for the load it replaces.** `data.load-files` (and `data.load-url` of a session)
   is a load, so it waits for the earlier ones. Seen: 1CRN reading, a `.molsx` by `data.load-files` → "session.molsx waiting
   1CRN" for as long as the server takes; then 1CRN lands and is thrown away. `session.open` stops it at once.
4. **Medium: a scene replaced inside a group stops nothing.** `ahead` is not asked for a group's runs, so `options.asked` is
   unset (`runner.ts`, `if (options.asked !== undefined …)`). Seen: a person's 1CRN reads, a page's group runs
   `session.clear` → 1CRN lands in the cleared scene. Cure: take `asked` where the run starts, or as the group does.
5. **Medium: `snapshot.play` stops no load.** It has no `replacesScene`, and `play` calls `model.apply` itself
   (`features/snapshots/model.ts` `play`, `playbackTick`). Seen: `play {restart}` shows step 1, 1CRN lands on it.
   `snapshot.apply`, `next` and `follow-link` with a step stop it (seen; the test that was missing).
6. **Medium: `annotation.apply {structure:'1cbs'}` by code right after its load no longer waits.** It has no `needs`, and
   `waitsFor` reads only `needs` and `target`. Seen: `struct.scene.not-found`; awaited, it works. Same shape:
   `volume.set-streaming` (seen), `volume.boxify-streaming`, `sequence.set-*`, `add-track`, `remove-track` (read).
   At HEAD the load had the lane meanwhile (read, not run). Cure: `needs`, or count a `structure` that names nothing there.
7. **Medium: `again` has no bound.** `ui/core/src/commands/manager.ts` `const next = await more`. Seen: a load whose `again`
   never settles: after ✕ its row stays "building" with the same ✕, every later load waits for it, and `plugin.dispose()`
   never resolves. Today only streaming has `again`, and it is no load; its Cancel waits for the lane to undo (read).
   `PendingLoad` has no "stopping", so the row says nothing after ✕. Cure: a time limit, and that state.
8. **Low: a run refused by `struct.load.missed` leaves its `before` reading.** Only ✕ aborts the signal. Seen: request
   open, signal not aborted, `settle()` answers settled. Its result is let go of when it comes. Cure: abort in `ended`.
9. **Low: a color stopped before its turn has changed the property.** `features/look/theme-commands.ts` `attachAhead`: seen,
   property at n=1, a run with n=2 waiting for the lane, ✕ → aborted, the structure's property stays n=2.
10. **Low: two short windows.** `loads.cancel` from a listener of `loads.state` as the load is added is lost (no `stops` yet):
    Undo says "Stopped loading 1CRN" and it lands (seen). Undo between "building" and the lane run takes back the step
    before, and the load lands (seen, 2 of 67 moments).

## Holds

- Trust: a refused address, link or guard asks no byte; a guard that refuses after the read: nothing made or held
  (seen). Each held file is judged again by who takes it; a link is judged by the loaded definition (read; tests green).
- ✕, task Cancel, Undo, `session.clear`, a step at about 65 moments each, dispose at 18: answer, step and scene agree, no row,
  task or held bytes left. 16 random walks of 25 acts: none stuck, nothing held after dispose. One address twice, one
  cancelled: the other asks again and lands.
- Tests, each file alone: all green. `themes` (2 → 0), `document-updates`, `streaming`, `scene-view:121` are right new
  rules. `origins` is right but weaker: `undefined` would also pass for a read with no scope; record `forScope`'s.
  `progress` accepts a raw address as the label (fault 2). Undo while a load is built is refused, "still running".

Not checked: a browser, HEAD side by side, real servers, a stub that says `safe` while its command does not.

## Second read: 1, 2, 6, 7 as mended (seen, unless "read")

- **High (2): a refused address is whole in the Log.** `commands/runner.ts:1108` writes `e.detail` (`SecurityRefusal`: "never shown") as the entry's `detail`: `https://user:PASS@a.test/1crn.cif`, `https://other.test/x.cif?sig=…`; ui's log view shows `detail` (read). Cure: `redactText` there.
- **High (7): ✕ moves from under the pointer.** The half-built structure's rows come in above the load's row: with 1CBS there it goes 402 → 522 → 594 px, out of the tree's view (ends at 475), and "More for 4V6X" is where ✕ was: the press opens that menu and 4V6X lands. The status pill's ✕ moves too (x 280, 232, 310, 317), so a press aimed while it reads misses. Cure: no rows of a structure before it lands, or the load's row in its place; the pill's ✕ at a fixed end.
- **Medium (2): `Waiting for ${asset.url}`** (core `util/assets.ts:711`; `:542` alike) in the tasks with token and fragment, when an address is read twice at once; HEAD has it. Cure: `locationName`.
- **Medium (1): `script.run` by code right after a load does not wait** (no `needs`, no `target`): `color red, chain A` → "nothing is loaded", `color red, 1cbs` → "No object or selection is named '1cbs'"; awaited, both work. Cure: `needs`, or a script waits for its asker's loads.
- **Medium (6): two loads of one name, the first stopped, the second lands:** an edit naming it is refused `struct.load.missed` "1CBS could not be loaded" with 1CBS there. Cure: refuse only when none of the name landed.
- **Low (2): `locationName` keeps** `x.cif;jsessionid=…`, `x.cif&token=…`, a twice-encoded `%253Ftoken%253D…`, `a%2Ftoken=…`; no length bound in the engine's label. A session file and the Log's Retry keep the whole address to load it again: say so in the spec, or strip `user:pass@`.
- **Holds:** undo, a load, a failed load between; three waiting for one that fails; a name nothing brings (1 ms); a cycle; given up at 5.0 s, its late work adds nothing; `dispose()` meanwhile 1.0 s; a ✕ that is hit (reading, downloading, building; 0.1 to 1.1 s at 8x slower CPU): "Stopping…" within 40 ms, same scene and steps, next load and Undo right; 50 loads, 25 stopped: no promise, asset, row or run left (50 listeners left are the test server's own).
- **Not checked:** 1JJ2 (no copy here; 4V6X, 12 MB, instead), ✕ while parsing apart from building, a stop of two of three while one builds, a real GPU, master side by side.

## Third read, in Chrome: 1 to 3 as mended (seen, unless "read"): the three high and medium faults are done; what is left is below

- **Medium: a touch scroll begun where a ✕ was swallows the next press anywhere.** ui `dom/rest-place.ts`: `isDown` is set by `pointerdown` and unset only by a `click`; a scroll ends in `pointercancel`, no click. Seen: load stopped, a touch drag from its place, 0.9 s later the first press on Export does nothing, the second works (same drag 2.5 s after the stop: the first works). Cure: end it on `pointercancel`, and on a `pointerdown` elsewhere.
- **Low: a tree scrolled to its end moves the rows above too.** 760 × 640, three loads, the 2nd stopped: the 1st's ✕ goes 24 px down and "More for Membrane" is under the pointer; the press opened that menu (the rest place covers only the ✕ that went). Cure: keep the ended row's place while others load, as the pills do.
- **Low: `toMVS(view)` gives an address with a key as it is and says nothing** (`lost: []`; `extensions/parts` `scene/to-mvs.ts`), a password in a proxied address (`?u=https%3A%2F%2Fuser%3APASS%40…`) too; a session drops the one and says the other. A session still keeps a password in `?u=//user:PASS@b.test/x` and in one encoded twice. Cure: `withoutPassword` and `holdsKey` in `toMVS`; the two forms in `withoutPassword`.
- **Holds, ✕:** row and pill keep their place from the press to the end; aimed while reading and pressed connecting, downloading, 0.15 to 1.5 s into the build (8x slower CPU): stopped, 1CBS stays; the 2nd and 1st of three stopped while the 1st builds: the 3rd lands. A press to 0.36 s after the ✕ went does nothing (row, pill, a second press on the row that moved up); from 0.6 s it is what is there. Tab reaches it, Enter stops it, a second Enter stops no other; the focus goes to what landed. 480 px: the pills work; the load rows are below the tree's fold.
- **Holds, the closed row:** "› #2 4V6X 237,685 atoms · 89 chains" over "big2.bcif loading": reads right, opens with the others at the end. Opened by hand it moves the ✕ below by 216 px, by the person's own act. **Addresses:** none in the page (text, attributes, pill, Log with entries opened), console, tasks, issues, `describe()`; `user:pass@` is refused, so no scene has one; with the old line of `runner.ts` back, one test of `ahead-cases` fails (29 of 30 pass). Also mended: a script after a load, two of one name.
- **Not checked:** a real GPU or touch device, 1JJ2 (4V6X instead), a row's ✕ at 480 px; Struct\* has no share link, `session.upload` sends what `session.save` writes (read).

## Fourth read: the third read's three, as mended (seen)

- **`rest-place`: done.** The same touch drag from the ✕'s place: the first press on Export is heard, 0.9 s and 2.5 s after; a press there whose release sends no click: the next press elsewhere is heard at once.
- **The kept row: done.** 760 × 640, tree at its end, 2nd stopped: the 1st's ✕ stays (277) and stops it, the 3rd lands. "stopped" and "dismissed" rows stay only while another load is on its way (one that hangs keeps all: 8 stood under it) and go with it. Arrows, Home and End pass over them, Enter, Space, F2, Shift+F10, Delete do nothing there; when they go the focus stays in the tree, on a row of what landed.
- **`toMVS`, `withoutPassword`: done.** Password left out and said, key kept and said, `?u=//user:PASS@…` and the twice-encoded one clean in a session too, `pkg@5` and `by=a@b.c` untouched. Left, low: `?u=user:PASS@b.test/x` (no `//`) is kept by both, unsaid.
