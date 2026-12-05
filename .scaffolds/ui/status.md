# @molstar/ui: status

`@molstar/ui` is the shared UI every v6 app composes: the DOM runtime, the shell, the stage, commands, status and
components, each specified in its `_spec/`. The designs for its next steps are agreed (`foundations`' gate 0b,
2026-12-05); the first slice, the layout, is planned.

## Built

| Area | What stands | Read |
|---|---|---|
| scaffold | the instance, its manifest, its checks | [principles/README.md](principles/README.md), [AGENTS.md](AGENTS.md) |
| sources | four sources, 31 needs restated and placed | [sources/README.md](sources/README.md) |
| designs | docking, shell, menus and selection, keys, components; their mocks in `Design/Mocks/` | [design/README.md](design/README.md) |
| the package | as on `master`, with the shell's type and marks of gate 0b | `packages/ui/src/*/_spec/README.md` |

## Open

- `slice-1` (the layout): its Gate 0 agreed as recommended; SPLIT first (`execution/slice-1/`).

`foundations` closed 2026-12-05 ([its record](records/foundations/2026-12-05-designs-agreed.md)).

## Next

Slice-1's lanes: the shell's split, the three bugs, the layout, folds and the drag, Move to and the resets. Then
slice-2 (the main area and the stage), slice-3 (menus, selection, keys), slice-4 (components).
