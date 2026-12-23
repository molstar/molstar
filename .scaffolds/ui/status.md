# @molstar/ui: status

`@molstar/ui` is the shared UI every v6 app composes: the DOM runtime, the shell, the stage, commands, status and
components, each specified in its `_spec/`. The designs for its next steps are agreed (`foundations`' gate 0b,
2026-12-05); the first slice, the layout, the second, the main area and the stage, the third, menus, selection and
keys, the fourth, components, the fifth, checks, words and adoption, the sixth, canaries and the open questions, and the
seventh, what a dense app composes, are built.

## Built

| Area | What stands | Read |
|---|---|---|
| scaffold | the instance, its manifest, its checks | [principles/README.md](principles/README.md), [AGENTS.md](AGENTS.md) |
| sources | four sources, 31 needs restated and placed | [sources/README.md](sources/README.md) |
| designs | docking, shell, menus and selection, keys, components, the domain words; their mocks in `Design/Mocks/` | [design/README.md](design/README.md) |
| the package | the shell's layout: edge containers, chosen views and locks, folds, the drag (loaded on first use), Move to, undo, resets, named layouts, views the person cannot remove; the main area beside or under the parts and the free rectangle, placements, the toolbar line, one-line slots and corner stacks, bands at every edge, the keeper, ordered contributions, the crowded rule; a list's selection and a pick path, context menus by kind, the selection bar, find in the command
menu, the breadcrumb, key contexts and the Escape ladder, the shared field chords; one cut-text rule, a legend that shows, hides, selects and opens a menu on its entries, timeline rows, a tree row's focus within its frame, a cascading eye, named form controls, `Meter`, a changed view's mark; names checked against their words, one selection grammar over every list, a group switched by its boolean, one menu level with menu aim by the four corners, a stage whose bottom row never lifts; an app's glyphs and label words registered by the app, no app word in the package; every shared check with its canary, one announcer, a list's range to its ends, one name for every eye; the toolbar line by item priority and its subject, the middle cut, over cards, kept replaces, a grid over the free rectangle, marks under the chrome, sizes by side, a view's handle and home, band caps and headers, contributions that come and go, tabs, a bounded table, a zoomable drawing, timeline marks and lanes on shared columns, a tree's move and paint, meters on shared columns, a submenu built when it opens; Struct\*'s viewer on them | `packages/ui/core/src/*/_spec/README.md` |

## Open

- `slice-8` built and merged, at its last gate (the author's end review) (`execution/slice-8/plan.md`): a task's words that shrink, the stage compact by the
  area beside a docked column, a tip's words spaced (from the graphics scaffold's needs); at its Gate 0.
- `slice-9` built and merged, at its last gate (`execution/slice-9/plan.md`): small gaps of shared parts (N32–N39), the
  stage's (N40–N45).
- `slice-10`, built on its lane (`execution/slice-10/plan.md`): small gaps of a canvas app's shell parts (N48–N57);
  N58 moved out (a design first).
- `slice-11`, on its lane (`execution/slice-11/plan.md`): a tool's drag with every sample (N59, built); a pane beside
  the content as tall as its content (N60) and a column's head that rests alone (N58), designed and mocked, at Gate 1.
- Carried: slice-7's carried items (a vector's axis names, an open band's cost a splitter frame) are in
  `execution/slice-7/fixes.md` (Carried).

`foundations` closed 2026-12-05 ([its record](records/foundations/2026-12-05-designs-agreed.md)); `slice-1` closed
2026-12-06 ([its record](records/slice-1/2026-12-06-the-layout.md)); `slice-2` closed 2026-12-06
([its record](records/slice-2/2026-12-06-the-main-area-and-the-stage.md)); `slice-3` closed 2026-12-06
([its record](records/slice-3/2026-12-06-menus-selection-and-keys.md)); `slice-4` closed 2026-12-07
([its record](records/slice-4/2026-12-07-components.md)); `slice-5` closed 2026-12-07
([its record](records/slice-5/2026-12-07-checks-words-and-adoption.md)); `slice-6` closed 2026-12-07
([its record](records/slice-6/2026-12-07-canaries-and-the-open-questions.md)); `slice-7` closed 2026-12-11
([its record](records/slice-7/2026-12-11-what-a-dense-app-composes.md)).

The library is independent since the workspace's `independent-ui` ([its record](../workspace/records/independent-ui/2026-12-23-an-independent-library.md)):
its parts are taken alone, by the rules of [design/independent.md](design/independent.md).

## Next

`slice-8`'s last gate: the author's end review (its look in the stories and the struct viewer).

`slice-9`'s last gate: the stage in the Struct\* app by eye; then its Finalize.
