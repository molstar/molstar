# Notes for slice-10's fold-back

Read at the fold-back, with the findings; asked for by the author. Not rules yet.

## How to measure a frame

What this slice's figures got wrong, each reported before it was found:

- **A hidden or background page**: throttled, its times of no use. The installed Chrome with background throttling off
  instead of the Browser pane.
- **A frame ticked by hand, alone**: its latency, not the rate; it jumped 19 to 31 ms within one run on the yeast cell.
  It did show a real defect the canvas's own loop hid less plainly (the stage rows, 351 ms), first dismissed as the
  script's: an odd figure is explained before it is dropped.
- **The canvas's own loop at the display's rate**: every case under one display frame reads 17.5 ms, a gap hidden.
- **The canvas's own loop without the display's rate**: counts the frames started, not finished; on a heavy scene the GPU
  finishes fewer. It read a change that only cut CPU work as slower (13 to 17.9 ms) with the finished frames the same,
  and gave the yeast cell's Banded 28.6 -> 10.2 where the finished frames say 49.7 -> 15.1.
- **The camera from each run's own bounds**: the two paths' bounds differ, so do the views; no picture to compare.
- **The seconds after a jump or a build**: levels still made, memory moved (112 ms, then 23).
- **Another loop drawing**: `canvas3d.pause()` leaves the plugin's animation loop running; a redraw asked for (the store's
  counts read back) was drawn by it inside the script's frame: 33 ms for 15.7, taken for a fault of the store.
- **The card out of memory**: buffers in system memory make passes slow at random (Overlay, 2.4 or 7.8 ms a pass).
- **One run**, or before always first and after always second.

What to do, proposed:

1. **Finished frames**: `plugin.animationLoop.stop()` and the canvas paused, the frames drawn counted (`didDraw`) against those
   asked for, a small move and a tick each frame, three submissions in flight
   (`queue.onSubmittedWorkDone()` awaited for the third last), 120 frames after 20 left out; the time over all by their
   number. Beside it the CPU part of a tick and the latency of a frame alone, medians: which of the CPU and GPU is the
   limit.
2. **The same view**: one camera written down for every build and path; the pictures compared before the times are.
3. **Settled**: levels made, then some seconds, before the first frame counted.
4. **A fresh page each case, two runs at least, the builds in turn** (A B A B), of the same kind of build (minified).
5. **Counts with the times**: draws direct, indirect and replayed, the GPU's memory held; other programs' share of the
   card noted.
6. **The cause before the claim**: one change undone at a time where a figure moves the unexpected way.
7. **The figure's method written beside it**: figures of two methods never in one comparison.

`isg_mature` close up has no gap by finished frames either, once nothing else draws ([testbed.md](../testbed.md), GATE 2).

To decide at the fold-back: a rule of the graphics instance, or a script kept in the repository (the measuring scripts
are in a scratch folder now, lost with it).
