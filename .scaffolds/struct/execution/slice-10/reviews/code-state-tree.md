# Code review: State tree in Scene (2026-12-24)

By a fresh reader, on the uncommitted work, in jsdom. Sound: nothing read while it is off and no edit is held, undo and a cleared session with it open,
two viewers, Scene alone, a viewer without Scene, old ids and kept layouts, a row's icon as a state, the density row with its Retry.

| # | Failure | State |
|---|---|---|
| 1 | Scene scrolls to an old row whenever its rows resume | fixed |
| 2 | A component past "Show all" is not found; the structure is picked | fixed |
| 3 | Scene picks a row the person did not pick | fixed |
| 4 | Back names a row that is gone | fixed |
| 5 | The focus is lost on Back in a shadow root | fixed |

Decided with it: a hidden tree does no work, an edit held or not; only the drafts are kept.

State: fixed, each with a test; a view's scroll now survives another tab (in ui). Read again: the five hold; a view opened at a section kept its old scroll (ui), fixed; the requests that ran again at each resume are one pattern now (`onAsked`). Closed.
