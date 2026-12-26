# Review: a script as a scene (2026-12-25)

Holds: 3360 random updates in three languages equal a fresh page; undo, redo, overlapping updates; 500 updates without a leak; no local file, no cookie, no redirect. With the builder:

1. The camera stays at the old place when a name it zooms to means other atoms, and a camera line that fails is passed over.
2. The install lines leave out three packages. 3. `run` may read more than the view: right, it is the page's own code; to be said.
4. Hints a page can't follow. 5. Localhost and a live page read differently outside the page's folder: to be said.
6. Local paths, a failed file asked for twice, a disposed view. 7. "A page can add it" after a typo.

Not checked: pixels, labels in the comparison, a page written by a separate agent.

## Second read: the camera, refusals, exports

On a real canvas (WebGL, `a` = 1cbs, `b` = 2ocj given as files) unless said; the stand-in canvas of `camera.test.ts` shows only 4, 5, 6 and 8.

1. A run anew loses the load's own framing: `bg_color white; load a; turn y, 30`, then `bg_color black; … turn y, 60` looks at 0,0,0 (fresh: the molecule). `#leave` replays camera commands, not the framing of loads it passed.
2. A pending framing of the canvas wins over the text's: `load a; zoom resi 5; as surface; turn y, 60` looks at the whole molecule; the same with a second load before `turn`.
3. No frames (hidden tab): nothing hangs, but `run(view, 'zoom resi 5')` answers "Framed 4 atoms" and the camera stays; `load a; load b; turn y, 60` does not turn.
4. An undo adds a turn up: `fetch; zoom`, a person colors, `turn y, 30` appended, undo: turned 60; 30 more at each undo or redo.
5. A passed camera command is replayed on the later scene: `zoom; hide everything, polymer; turn` frames the ligand alone; `zoom 1cbs; delete 1cbs; turn` is refused where a fresh mount is ok.
6. After a person turned, a load at the end keeps their camera as that load's; a later edit begins from it.
7. A person's turn during an update that leaves the camera is put back (14 of 23 moments).
8. Another file of the same name is the same aim: the camera stays at the old molecule's place.
9. Refusals: `/Users/a/m.pdb` is asked of the site; "9ZZZ is not at PDBe. Or there is no such entry". Exports: the feature entries give out internals (`TrajectoryPlayback`, `FramesModel`, `nextFrame`, the `…Commands` functions).

Holds: 24 overtaken and 24 disposed runs, a shortened text, reset, orient and ChimeraX's view between, a failed text, required peers.

## Third read: the camera as a value

In Chrome (WebGL, frames on and held), `a` = 1cbs, `b` = 2ocj; the author's eight cases hold in both. New:

1. **A failed or cancelled text moves the camera** (frames on, 6 of 6; with frames held the one text of two loads that was tried). `load a; zoom resi 5; turn y, 30`, a person turns, then the text with `load b; zoom resi 9999` at its end: at the answer the camera is theirs, at the next frame it goes to the whole molecule. The same with `load no.bcif` alone, for `run(view, 'hide everything; zoom resi 9999')`, and for a `run` that loads, cancelled 2 to 26 ms in. The rollback reaches the canvas after `release()`: 6 representations at the release, 3 at the next frame, whose commit resets. A failure that adds and hides nothing (`zoom resi 9999` alone) holds.
2. **An added function's move is lost at every second run.** `load a; goto; color red`, `goto` a `camera.set` to a fixed place: change the color and the camera is at the whole molecule, change it again and it is back. In `#call`, where the camera is there already (`was`), nothing moves, so no aim is made and the aims are "others".
3. **A function that frames a selection keeps the old place**: `select site, resi 5; fr site`, then `resi 100`. The key of a call has the selection's text, not its atoms.
4. **With no frames a function's gliding move is not shown** (`camera.set` with `durationMs: 800`, `camera.frame`'s default): the camera stays at the load's. `put` returns where the glide's end is the view, before it completes the glide.
5. **`run` with no camera line does not hold the canvas's resets** (`saysView`): a person looks away from the molecule, `run(view, 'as surface')`, `hide everything, polymer` or `load b`: the camera moves; `update` with the same lines leaves it. Right for the viewer perhaps, for a page to be decided.
6. **Disk paths**: `load FILE:///m.pdb` is asked of the site (the test is by case), and so is VMD's `mol new C:\d\m.pdb` (Tcl takes the backslashes: `C:dm.pdb`). The other way: `/media/…`, `/home/…`, `/tmp/…`, `/private/…` are refused though a server may have them (`/media/` is Django's usual folder). `/data/…` loads.
7. `select a1, resn REA; enable a1; select a1, resi 5`: the 22 atoms of the old `a1` stay drawn.

Holds: a person's turn before an update with a line added at the end, in the middle, before the load, or a camera line removed or changed; a turn during an update; 7 updates overlapping at four gaps, an update with two runs, two viewer runs at once; dispose at six moments; a page's own `manualReset`; undo after a run (the camera stays, as the spec says); margins, `orient`, `turn` then `zoom`, equal with a canvas and with none; in the viewer the last move glides and a person's turn ends it. No language has clip planes (refused). Named selections in the three languages, 21 texts. 840 random updates are the scene of a fresh page.

The mend in `runner.ts` is right: no listener left after a color, undo, redo, a run in a run, a failed, cancelled, overtaken or refused one, or dispose; without it one stays after each of the first four. `entry.done` cannot reject.

**The new tests on the old code** (a bundle of 10:46, the tests over a small stand-in for Vitest): `camera.test.ts` 9 of 22 fail there, `selected.test.ts` 3 of 8, `refusals.test.ts` 4 of 23. Passing on both, so no proof of their finding: "is not written while a text that leaves the camera runs" (7), "each move goes on from the one before", "an update goes where a fresh mount does" on a canvas. For 7 only `camera.browser.mjs` could show it; that file was not run on the old code. `run-freed.test.ts` itself was not run without the mend: the same count was made by a probe.

Not checked: a script that loads into the viewer's empty scene (my case broke), the look of the pixels, Safari and Firefox.

## Fourth read: the cures

Chrome with frames on and held, and Node with and without the stand-in canvas. **1, 2, 3 and 5 are done**, and 7's second part; no regression found.

- A failed run or update (11 texts), and a run cancelled at 0 to 72 ms, its end (frames on): the camera stays at the answer and 200 to 300 ms later, and the canvas's resets are given back. Cancelled after its end, a run is ok and stays.
- History: a failed or cancelled run makes no step; the undo and the redo after it are the person's own steps, and move no camera.
- In a page's own transaction a script that fails ends the whole of it, as any failed command does: no step, nothing left, whether the page goes on or throws; the same after a good script in it, and with a script run by an added function of a failing one (both use the mark `before`).
- `run` and `update` mixed at three gaps, a function in a failing text, a person's turn during a failing text (16 moments, frames on), a function called twice, one whose selection becomes other atoms: hold.
- The viewer's `run`: `as surface`, `load b`, `hide everything, polymer` still let the canvas reset, as before; a failed one now keeps the camera.
- A selection made before the last load: 10 pairs of texts, also with a person's selection over it, equal a fresh page. The code before gave 0 atoms for 4 in six of the 10.

Open, not new (the code before does it too) and not narrowed down: a person colors twice and undoes one, `script.run` of `select resi 20`, then an update with `delete all; zoom resi 9999` or `fetch 2ocj; color red; zoom resi 9999` at its end fails, and the 9 selected atoms are selected no more. Without the colors and the undo they stay. **Done**: the colors and the undo had no part in it; it was lost when the script's selection lay over a person's own.

Not checked: whether a person's focus stays after a failure (my probe did not set one); with frames held, a cancel of a loading run (its cases ran into my 40 s limit), and a person's turn during a failing text (the same).
