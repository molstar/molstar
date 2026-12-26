# Review: the density's streaming beside the lane (2026-12-25)

Holds: undo, removal, hiding, a session or a story step during a read; boxes come in order; nothing leaks. Five faults with the builder, worst first:

1. Redo and story steps lose the right to read: the reads are outside a cell and are not recorded for its params. New.
2. A level changed while a box is read is written over. New.
3. An old failure is told for a good box from the cache. New.
4. Cancel does not stop a box change's read; a server that never answers blocks every later box.
5. A box that fails after one was drawn is only in the log.

The tests were written after the code; 8 of 30 fail on the code before. Not checked: a real canvas and server, EM entries, the classic UI running.

All five are cured the same day, each test red first, with `atTurn` new in core; the same reader looks again.

Second read: the five hold. Four more with the builder: `atTurn` writes old eye states back into the tree, an older focus wins over a newer, a moving camera with a slow server never
draws, a file's cell over a live stream's ref reads one region as the person (on master too).

The four are cured, each test red first; a last short read runs.

Third read: closed. The loads built beside it broke two of its cases (a loop on a failed box, Cancel answering too early): with that builder.
