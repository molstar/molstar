# Switching representation, all of a list or some copies

Closed ([below](#close)): step 1 looked into, step 2 built, steps 3 and 4 follow-ups for later. The use (the author): a pack shown as spheres switched to surfaces and back, the whole list or only
some of its copies, and fast. Holding both at once is then the normal state, not the exception.

## Measured: the whole list, today

One run, WebGPU headless, low, tolerance 8; to the first settled draw, and the longest time the main thread is held.

| switch                         | `yeast_atoms_3x3x3` | `yeast_cell_atoms` |
| ------------------------------ | ------------------- | ------------------ |
| spheres to Gaussian, first     | 2.1 s, 0.4 s held   | 5.7 s, 0.9 s held  |
| Gaussian to spheres            | 2.3 s, 2.0 s held   | 5.2 s, 4.5 s held  |
| spheres to Gaussian, once more | 1.2 s, 0.3 s held   | 4.7 s, 1.0 s held  |
| Gaussian to molecular          | 1.1 s, 0.5 s held   | 4.4 s, 0.9 s held  |

Every switch drops all that the last representation made and makes the next from nothing; the cell uploads 670 to 830 MB
each time. What is the same for both, and made again: the copies' poses and colors (most of the cell's time on the CPU),
the targets' measures and the atoms (8 bytes each, the least of it). The spheres hold the thread throughout: they are
made in one go, without the surfaces' turns. Dropping the surfaces frees their pages one target at a time, about 0.2 s.

Built (step 2, the page responding; the author: only that): spheres made in turns as surfaces are (`TargetBatches.step`),
on a first load too, and the surfaces an update replaces returned a while after it, in turns, as frames between draw
them still (`createRetired`). On the cell, two runs before and four after:

| to spheres             | longest hold, before | after        | drawn, before | after        |
| ---------------------- | -------------------- | ------------ | ------------- | ------------ |
| first load             | 2.9 to 3.0 s         | 1.1 to 1.2 s | 3.4 s         | 3.4 to 3.5 s |
| switched from Gaussian | 4.2 s                | 1.1 to 1.2 s | 4.3 s         | 3.4 s        |

Held still, for surfaces too (0.8 to 1.0 s): the commit of the merged object in one go, its copies' data, colors and
culler; before it a target's colors (9.9 M copies of one, 0.4 s) and the merge (0.4 s).

In the viewer (WebGPU, a browser pane, its canvas ticked every 16 ms, the view turning), the cell to spheres: made in 1.0
to 1.2 s, about 20 frames drawn meanwhile, the longest hold 0.3 to 0.4 s; to Gaussian 2.8 to 3.1 s, about 60 frames, 0.3
s. So the holds above are mostly the headless run's. No frame drawn was empty, or had a hole in the middle of the list
(`yeast_atoms_3x3x3` five switches, the cell four), nor the first of a session's spheres.

Ticked by a timer, a switch of the cell to Gaussian can take 20 s: the spheres' frames are submitted faster than the GPU
draws them, it falls 1.3 s behind, and each of the switch's readbacks (about 14 one after another where the arena is made
anew) waits for the frames before it. At most two frames unfinished: 2.4 to 2.7 s. Browser frames bound it themselves
(headless Chromium, `requestAnimationFrame`): 0.13 s behind, 2.7 to 3.5 s, so nothing to fix. Measure switches with
browser frames.

What a switch of the cell from spheres to Gaussian waits for (headless Chromium, browser frames, two runs each): as is
2.4 to 2.5 s. Its 25 readbacks overlap and bound nothing. The arena's out-of-memory checks do: 16 one after another while
it grows step by step, 0.6 s in all; with the arena kept from a switch before, or the checks answered at once, 2.0 s. Built: the targets announce their surfaces (`expectVertexArenaSurfaces`), as the structure visuals do, and an arena
grown for a surface beside others counts the queued and announced ones too (it grew for one page at a time): 5 checks,
0.2 s, the switch 2.1 to 2.4 s (four runs; 2.1 to 2.3 s with the arena kept), the triangle buffer made once, of 69 MB, not
in steps to 94. The other 2.0 s is the
main thread, busy throughout: the copies' bounding spheres 0.8 s, their colors 0.4 s, the merge 0.2 s; both the first are
made anew although the copies and the theme are the spheres'.

## Some copies, today

A representation draws its whole list, so some copies need two lists of the split and a representation each: a copy moved
rebuilds both.

## Why the cell's zoom settles slowly with both shown

The card's memory. Spheres alone 5.3 GB of buffers, the Gaussian surface alone 4.5, both 9.9, more while levels are made
(11.1 of a 12 GB card at the peak): what does not fit is moved to and from the main memory, in the driver's `submit` or
the wait for the GPU, frames of 1 to 4 s. Alone each settles in 1 to 2 s.

| of both, zoomed in                        | MB    | used                                                          |
| ----------------------------------------- | ----- | ------------------------------------------------------------- |
| the copies' poses, one a representation   | 2,770 | the same twice: step 3                                        |
| the sphere raster's chunks                | 2,150 | 0.3 to 2.5 M of 67 M, up to 35 M in a frame none is hidden in |
| spheres' lists of drawn copies, 8 regions | 1,010 | a copy in one or two; the surfaces' are packed, 180 MB        |
| the copies' cells, one a representation   | 500   | the same twice                                                |

Built: the chunks with room for the first frame from the start and at most 128 MB spare (1,270 MB), where they were
doubled; the first frame had fewer than it needed, spheres lost. The zoom settled after 3.7 s, 5.3 before (medians of 7
and 5 runs, the card else free; one of the 7 took 13 s), and with 4 GB of the card taken by another program 6.3 s, 16
before (one and two runs).

Built: the spheres' lists packed as the surfaces' are, a copy past a region's room drawn coarser, never left out: 331 MB,
1,007 before, all buffers 3,699 and 4,374. The same build with and without: images of four views identical, a frame while
turning the same (medians of 40 in four views, 11.5 to 40 ms, within 1.4). The two coarsest regions (the impostors', the
raster's) keep room for every copy, 252 of the 331: a frame with nothing known hidden has all 31 M in one of them. The
finer ones held 11 % of a model's copies at most, most far less: none ran full, not with a room of one copy at least; a
test makes them.

Built: no copy lost where the raster's chunks run out, which lost spheres for the frames till the buffer had grown. Each
copy has room for its coarsest level's chunks kept, its own level's the rest; one that finds none is drawn at the
coarsest for that frame. A test of 9,025 copies short of room: 4,929 missing from the first frame before, none now. The
yeast cell: the chunks 1,402 MB, 1,267 before (the room kept: some targets' coarsest level is more than a chunk), a
frame while turning the same. Not covered: a first frame with more than about a quarter of the yeast cell's copies all drawn
at two levels at once (their least counts twice; small lists have more than twice the room), and chunks past the
device's largest buffer.

Left, for later: step 3.

Tried and shelved (the author: not worth the complexity): the copies' poses on the GPU once for a list, one buffer bound
by each representation from its own header. With both shown 9.0 GB of buffers became 7.6, and the zoom settled after 1.9
to 2.0 s, 2.9 to 3.4 before (three runs each, in turn). It took views of storage buffers, another order of the copies'
data and a store that tells lists apart and moves a representation out when it alone changes; a switch gained nothing,
the last representation being dropped before the next is made.

## Plan, each step measured and of use alone

1. **Both shown at once, sound**: the cause found, relieved, not gone. Below.
2. **The switch of a list lets the page respond**: built but for the commit (above). The last representation is drawn
   until the next is committed; the next's first frame draws nothing where its programs are not compiled yet in a headless run
   (the viewer holds frames for them, 200 ms at most).
3. **What both need, made once for a list**: poses, colors, measures and atoms held by the list's data and counted by the
   representations that use them, not made with each: 1.4 GB on the GPU for the cell too. The atoms by `threads/atoms.md`, step 4: worth it here.
4. **A representation a copy**: the representations of a list members of one store, and a small value a copy that says
   which draws it, read by the one cull. A switch of copies writes those values; nothing is merged or uploaded again.
   Only the targets not yet made as the new representation are made, the copies drawn as before until they are. It is
   `slice-10`'s "several visuals of a copy" ([draft](../../slice-10/drafts/copy-visuals.md)) with one visual of several
   chosen by copy, so to be designed with it.

## Open

- Whether a representation switched away from is kept (instant back, its memory held) or dropped after a while.
- How copies are chosen: by selection, by target, by distance (near as surfaces, far as spheres).

## Close

**The question's answer**: a whole list, yes: the page responds and no copy is missing meanwhile; its time is not
shorter but by the arena's. Some copies: not built (steps 3 and 4).

1. **Lanes**: CLOSE-SWITCH ([its brief](../briefs/close-switch.md)).
2. **Tests reached**: quick 3,171 (graphics, plugin), medium 89, WebGPU 348.
3. **The switches across their range**: eight between spheres and surfaces, on the store and off it, two lists in one
   update, one hidden meanwhile. Not: lists of structures or templates, a switch made during another's turns.
4. **Measures**: above; none since the fixes.
5. **A fresh review** ([its brief](../briefs/review-switch.md)): one finding high. Each fixed with a test failing without
   it, but where said:
   - On the page store the whole list was missing while its next representation was made (either way): the store's
     object was destroyed first. Another is made beside it, what it replaces retired.
   - What an update replaced was returned by a timer: two lists switched in one update, the first's ranges another's
     while drawn. Now once the canvas has committed the new objects (`Representation.takeObjects`).
   - The raster's chunks past the largest buffer shared by what is wanted: an object short of its least. The least first.
   - The least capped in copies, counted in chunks: too few at the start for large models without levels.
   - An arena refused growth for the queued surfaces' sake did not try for its own need.
   - Hidden in the middle of a switch, the drawn objects stayed till its end.
   - A test of the chunks' growth in which nothing grew.
   Found after it in Chrome, every frame of a switch read back (`MG_1184` in tiles, `yeast_atoms_3x3x3`): the list gone
   for up to 0.15 s after the hand-over, its first surfaces' programs compiling. Frames wait for them now, as for an
   update in place (`holdFramesUntilPrepared`). None of the frames of 11 switches is short of the list since; before
   the thread's close every frame of a switch to surfaces was, on this pack.
6. **Named gaps**, in the followups: copies left out where a store pool outgrows its room (made again in place), where
   the least chunks together exceed the largest buffer, and for a frame where copies at two levels exceed the kept room
   over both culls (from reading); a transform set meanwhile reaches what is drawn at the end.
7. **Records**: the findings row, the followups, the specs' bullets.

**After the close**: a store given more targets than its pool has room for is made beside the one drawn too, not in
place (`outgrowsPools`): every copy in each frame between (`webgpu-target-switch.test.ts`, none without it).
