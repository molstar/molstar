# Change log entries

The change log of Mol\* v6: one entry file per branch while it is unreleased, folded into the release notes, the v6
lists and the root `CHANGELOG.md` when a version is released. Parallel branches never edit the same file, so entries
never conflict.

| Path                    | What                                                                                       |
| ----------------------- | ------------------------------------------------------------------------------------------ |
| `unreleased/<slug>.md`  | a branch's entry: what its change does for a user or an API consumer                       |
| `releases/<version>.md` | the curated notes of a release                                                             |
| `v6/changes.md`         | everything that changed from 5.x to v6, by area                                            |
| `v6/migration.md`       | what a 5.x consumer changes: every break of a public API, with its migration note          |
| `v5.md`                 | the 5.x history, as it was in the root `CHANGELOG.md`                                      |
| `../CHANGELOG.md`       | the published change log: a section per release, the short form of `releases/<version>.md` |

## Adding an entry

- A change with user-facing effects adds **one** file, `unreleased/<slug>.md`, with a slug that is unique and says what
  the change is (the branch name without its prefix works: `perf-marching-cubes.md`, `state-visibility-flags.md`). A
  follow-up commit on the same branch edits that file; it does not add another. A branch edits nothing else here and
  never the root `CHANGELOG.md`.
- One `## <Area>` heading per area the change touches, named as `v6/changes.md`'s areas: Workspace and tooling, Core,
  IO, Model, Graphics, Plugin, Plugin UI, MVS, Query language, Extensions, Apps, Servers and CLI, Struct\*, Seq\*, UI. A
  subject after a colon names the subsection it belongs to (`## Graphics: direct volumes`).
- Bullets in the style of `v6/changes.md`: what changed for a user or an API consumer, terse; the PR number `(#1234)` at
  the end once it is known. Performance entries give the measured gain and on what (`186k atoms: 12.9 s → 7.6 s`).
- `[Breaking]` first, for a break of a published API. A breaking bullet carries its migration note under a
  `### Migration` heading after the bullets: what a consumer changes, and why.
- `[5.x]` marks a fix the v5 branch should port (the bug exists in 5.x).
- Struct\*, Seq\* and `@molstar/ui` get entries as every package does, but no `[Breaking]` and no migration note until
  they are on npm: nobody has the API that changed.

```md
## Graphics: direct volumes

- [Breaking] `DirectVolume.Params` no longer has `jumpLength`: volumes skip transparent bricks instead
- [5.x] Fix the transfer function going nearly transparent right past a control point of opacity 1 (#2066)
- Direct volumes skip bricks of 8³ cells the transfer function makes transparent (256³ map: 8.5 → 1.0 ms) (#1234)

### Migration

`DirectVolume.Params` and the volume representation's `DirectVolumeParams` no longer have `jumpLength`; states and code
passing it have it ignored.
```

## Releasing

In a commit of its own on master, for version `<version>`:

1. Read every `unreleased/*.md`, in the order they landed (`git log --diff-filter=A --format=%h -- <file>`).
2. Write `releases/<version>.md`: the date, highlights by area, the main `[Breaking]` items pointing at
   `v6/migration.md`, and "Fixes also released in 5.x" (the `[5.x]` bullets).
3. Fold each entry's bullets into `v6/changes.md` under its area: into the subsection of the same subject, or a new one;
   merge and deduplicate. Fold each `### Migration` note into `v6/migration.md` under its area.
4. Add `## [<version>] - <date>` to the root `CHANGELOG.md` under an empty `## [Unreleased]`: the short form of the
   release notes (about 40–80 lines), linking them.
5. Delete the folded entry files; `unreleased/.gitkeep` stays.

Until then the released notes plus `unreleased/` are the change log: whoever answers "what changed" reads both.
