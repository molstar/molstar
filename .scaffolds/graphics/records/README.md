# Records

One record per graphics execution session, kept permanently (§permanent-record): what the author asked, what was
decided, what was delivered and how it was checked, what was learned, and what was left open. The designs say what is
true now; a record never replaces them.

```
.scaffolds/graphics/records/
  <work-id>/
    <yyyy-mm-dd>-<short-name>.md   # one file per execution session, named by the day it ended
```

Written at the end of a session (and at a compaction or handoff) from the work folder, from the method's
[template](../../_method/record.md); never edited afterwards. The work folder stays in `execution/` after its close.

| Work | Record |
|---|---|
| slice-1 | [2026-12-12-the-leak.md](slice-1/2026-12-12-the-leak.md) |
| slice-9 | [levels-of-detail.md](slice-9/levels-of-detail.md) |
| slice-10 | [visual-effects.md](slice-10/visual-effects.md) |
| slice-11 | [levels-of-color.md](slice-11/levels-of-color.md) |
| slice-12 | [ball-and-stick.md](slice-12/ball-and-stick.md) |
| slice-13 | [occlusion.md](slice-13/occlusion.md) |
| slice-14 | [structure-ball-and-stick.md](slice-14/structure-ball-and-stick.md) |
| slice-15 | [less-memory.md](slice-15/less-memory.md) |
| slice-17 | [illumination.md](slice-17/illumination.md) |
| slice-18 | [light-by-its-own-rays.md](slice-18/light-by-its-own-rays.md) |
| slice-19 | [emission-once.md](slice-19/emission-once.md) |
| slice-20 | [light-from-an-environment.md](slice-20/light-from-an-environment.md) |
| slice-21 | [preset.md](slice-21/preset.md) |
| slice-22 | [faster-cull.md](slice-22/faster-cull.md) |
| slice-23 | [cartoon-as-the-mesh.md](slice-23/cartoon-as-the-mesh.md) |
| slice-25 | [faster-opening.md](slice-25/faster-opening.md) |
| slice-26 | [close-to-spheres.md](slice-26/close-to-spheres.md) |
| slice-27 | [faster-tests.md](slice-27/faster-tests.md) |
| slice-28 | [shaders-sooner.md](slice-28/shaders-sooner.md) |
| slice-29 | [volumes-by-distance.md](slice-29/volumes-by-distance.md) |
| slice-30 | [structure-themes.md](slice-30/structure-themes.md), [after-the-close.md](slice-30/after-the-close.md) |

`slice-9` and `slice-10` were built as `slice-7` and `slice-8`, renumbered where `master` had works of those names: their
commits, branches and test names say the old ones (and `G12` to `G19` for `G36` to `G43`).
`slice-26` was built as `slice-24`, for the same reason: its commits say the old number.
