# @molstar/ui: status

`@molstar/ui` is the shared UI every v6 app composes: the DOM runtime, the shell, the stage, commands, status and
components, each specified in its `_spec/`. The designs for its next steps are agreed (`foundations`' gate 0b,
2026-12-05); the first slice, the layout, and the second, the main area and the stage, are built.

## Built

| Area | What stands | Read |
|---|---|---|
| scaffold | the instance, its manifest, its checks | [principles/README.md](principles/README.md), [AGENTS.md](AGENTS.md) |
| sources | four sources, 31 needs restated and placed | [sources/README.md](sources/README.md) |
| designs | docking, shell, menus and selection, keys, components; their mocks in `Design/Mocks/` | [design/README.md](design/README.md) |
| the package | the shell's layout: edge containers, chosen views and locks, folds, the drag (loaded on first use), Move to, undo, resets, named layouts, views the person cannot remove; the main area beside or under the parts and the free rectangle, placements, the toolbar line, one-line slots and corner stacks, bands at every edge, the keeper, ordered contributions, the crowded rule; Struct\*'s viewer on them | `packages/ui/src/*/_spec/README.md` |

## Open

- `slice-2` (the main area and the stage): built and its gates agreed; its FINALIZE waits on the fold-back's decision
  (`execution/slice-2/foldback.md`).

`foundations` closed 2026-12-05 ([its record](records/foundations/2026-12-05-designs-agreed.md)); `slice-1` closed
2026-12-06 ([its record](records/slice-1/2026-12-06-the-layout.md)).

## Next

Slice-2's close, then slice-3 (menus, selection, keys), slice-4 (components).
