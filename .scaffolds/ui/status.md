# @molstar/ui: status

`@molstar/ui` is the shared UI every v6 app composes: the DOM runtime, the shell, the stage, commands, status and
components, each specified in its `_spec/`. The designs for its next steps are agreed (`foundations`' gate 0b,
2026-12-05); the first slice, the layout, the second, the main area and the stage, the third, menus, selection and
keys, and the fourth, components, are built.

## Built

| Area | What stands | Read |
|---|---|---|
| scaffold | the instance, its manifest, its checks | [principles/README.md](principles/README.md), [AGENTS.md](AGENTS.md) |
| sources | four sources, 31 needs restated and placed | [sources/README.md](sources/README.md) |
| designs | docking, shell, menus and selection, keys, components; their mocks in `Design/Mocks/` | [design/README.md](design/README.md) |
| the package | the shell's layout: edge containers, chosen views and locks, folds, the drag (loaded on first use), Move to, undo, resets, named layouts, views the person cannot remove; the main area beside or under the parts and the free rectangle, placements, the toolbar line, one-line slots and corner stacks, bands at every edge, the keeper, ordered contributions, the crowded rule; a list's selection and a pick path, context menus by kind, the selection bar, find in the command
menu, the breadcrumb, key contexts and the Escape ladder, the shared field chords; one cut-text rule, a legend that shows, hides, selects and opens a menu on its entries, a grouped list with rows opened in place, timeline rows, a tree row's focus within its frame, a cascading eye, named form controls, `Meter`, a changed view's mark; Struct\*'s viewer on them | `packages/ui/src/*/_spec/README.md` |

## Open

- `slice-5`: its plan drafted from slice-4's carried items (`execution/slice-5/`).

`foundations` closed 2026-12-05 ([its record](records/foundations/2026-12-05-designs-agreed.md)); `slice-1` closed
2026-12-06 ([its record](records/slice-1/2026-12-06-the-layout.md)); `slice-2` closed 2026-12-06
([its record](records/slice-2/2026-12-06-the-main-area-and-the-stage.md)); `slice-3` closed 2026-12-06
([its record](records/slice-3/2026-12-06-menus-selection-and-keys.md)); `slice-4` closed 2026-12-07
([its record](records/slice-4/2026-12-07-components.md)).

## Next

slice-5's Gate 0, then its lanes.
