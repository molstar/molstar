# Code review: a page's MolViewSpec document (2026-12-24)

By a fresh reader, on the uncommitted work. The base is right: refs by parent and key, own cells only, the new drawn before the old goes.
`mount` is not built on it until 1 to 5 are settled. Most share a cause: a page does not keep what its last document said.

| # | Failure |
|---|---|
| 1 | Two equal structures without a `ref`: an app's part under one lands on the other, or goes |
| 2 | After a refused undo the page is blank and no issue says so |
| 3 | Undo re-reads under the policy for opened files and is refused, for every load; it still answers ok |
| 4 | A stop does not end a read, for every load; the next document waits |
| 5 | The page's background stays after an undo |
| 6 | The document's focus is lost when the first download fails |
| 7 | `page: ''` replaces everything; options ignored in silence |

Also: any update overwrites what a person changed; `page` loosens the read policy, which it must not; an `.mvsx` page keeps nothing; no canvas yet
drops the background and the camera; the random-tree test cannot see a wrong identity.
The 600 ms frame of a surface: nothing here explains it; its measure takes a recolor's work with it, to be measured alone.

State: the design revised ([drafts/page-document.md](../drafts/page-document.md)) and read once more: the record and its rule stand. Added by that
reading: a read is granted by address, not only by who asked; the record holds what a cell hangs on too; what one removal took comes back together;
twins pair with the record, not the cells; the camera's part lives outside the tree; an invalid update never drops a good one; files are read before
the lane is taken. The option is named `document`, not `page`. Being built; then a fresh review.

## The second build, read by a fresh reviewer (2026-12-24)

The record and its rule stand. Run, on the built code; all in one fix lane, read again after it:

| # | Failure | By |
|---|---|---|
| 1 | A session from elsewhere makes the app read an address of the session's with the host's rights | what is not written here gives no trust |
| 2 | A refused link reads files and drops the app's waiting update | the guards first |
| 3, 4 | A newer update that is stopped takes the last good one with it; the one read last wins, not the one sent last | one queue a name, numbered at the call |
| 5 | A structure that failed as a session opened never comes back | dropped is not removed by a person |
| 6 | `camera: 'keep'` is handed to an update with another camera | the same camera only |
| 7 | A person's level, size and opacity go when the page says another color | params by branch, a digest each |
| 8, 9 | A record of the wrong shape breaks the name for good; read grants keyed by the shared Null object | checked; skipped |
| 10 | A drag says ok while an update wrote the value in between | sent again at the release |

Beside them: an unchanged document at next to no cost, the record by index, the random test's rule said without the code's own algorithm (4 quick seeds caught 1 of
11 deliberate breaks), and the reads that pass no signal (RCSB's report, `session/index.ts`, `load/pipeline.ts`).

Third build (2026-12-24): the ten are fixed; an unchanged document of 5,000 parts takes 2 ms at most. Being read again. For FOCUS: a focus that a failed step
moved is not given back (`features/focus/index.ts`, `holdFocus`: remember what `focusStillThere` cleared; own and keep, as the selection's hold has).

Fourth read (2026-12-24): the ten are gone. Left, in a fix lane, the first two before `mount`; one cause, a read of the canvas has no owner:

- A stranger's session makes the app read an address with the host's rights, through a background image in the canvas's record.
- The page's own background image is refused when the canvas comes later, or after an undo.
- An update that fails after its load overtakes the last good one; `again` without a quick test; a session of which nothing could be made opens "ok".

5,000 parts, median: unchanged 0.1 ms, one color 366, a part more 499; it follows the document's size.

Fixed 2026-12-25: every image of the canvas is read as who named it, kept with the value (`security/canvas-owner.ts`); both canvas hosts had read past the policy, and a
stranger's step had the same hole. The rights are being read once more. In TODO: the `applyDue` window, the speed by the document's size.

Fifth read (2026-12-25): `mount` may be built on it. Before the merge, being fixed: a step's transition frames are written with no owner; one face of a stranger's
skybox changed by the person makes all six the person's.

Sixth, short: both hold; left, with SPECS: a cancelled preview of the background counts as the person naming a stranger's image (compared with the look now, not the one the
gesture began from).
