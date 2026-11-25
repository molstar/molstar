# Brief: the code mocks (one lane)

Model: strong (design). Base: the working tree of `struct-viewer` after the drafts' Gate 0 amendments
([gate-0-amend.md](gate-0-amend.md)). Do not stage or commit.

## Why

The author: "should probably do the code mocks on the designs too?" Every draft that shapes an API carries a
`### Code mocks` block, written as markdown that nothing compiles. Before the drafts are promoted into `design/`, the
public API is written once as types and every block compiled against it, so a draft that disagrees with another (a
command's args, a model's shape, an event's payload, a `Target`) fails the type check now, not in slice 1. Gate 0 is
answered as recommended, configurable when in doubt ([../gate-0.md](../gate-0.md), its header).

## Read first

1. [../drafts/README.md](../drafts/README.md) (the names settled across the drafts) and every draft with a
   `### Code mocks` block or an API: plugin-context, composition, commands, events, selection, scene-model,
   interaction, themes, presets, session, formats, canvas, reporting, security, persistence, extensions, markdown, views
   (its "a 50-line custom panel"), packages.
2. [storybook.md](../drafts/storybook.md): the code mocks live in `src/_stories/design/code/`, compiled with the
   package, shown on the Design pages as highlighted code.
3. The real types the API builds on, imported, never redeclared: `@molstar/core` (`reactive`: `State`, `ReadonlyState`,
   `derive`, and a state's `subscribe`, which replays its current value: `watch` is `@molstar/ui/dom`'s, bound to a
   view's scope, not core's; the `repr` and state-tree types where a draft names them) and `@molstar/ui` (`CommandManager`
   and its command types, `ParamDefinition` and the params form, `StatusModel`, shell `ShellViewDef`). The storybook
   package depends on both; add no dependency.

## Where and what

`packages/struct/storybook/src/_stories/design/code/`:

1. **`api/`**: the public API of `@molstar/struct-plugin` and `@molstar/struct-viewer` as TypeScript declarations
   (interfaces, type aliases, `declare function`/`declare const`), one file per area (plugin and spec, models, commands
   and `plugin.api`, events, target and selection, scene, themes and presets, session and snapshots, formats and
   loading, canvas and views, reporting and tasks, security and assets, persistence, extensions and places, the viewer
   spec), an `index.ts` re-exporting them. Every name, field and command id from the drafts (commands.md's list is
   the command table: a typed map from id to args and result). Configuration items (`config.*`, `viewerSpec.*`) typed
   with their defaults in a doc comment. A header comment per file names the drafts it follows (by file name only:
   the code never cites a `.scaffolds/` path).
2. **`examples/`**: one file per draft's `### Code mocks` block (and the custom-panel example of views.md), the
   block's code as written, made to compile against `api/` (an `async function example…()` wrapper is fine; DOM
   elements typed as `HTMLElement`). Where a block and the API disagree, fix the side the drafts' decided text supports
   and list it; where the drafts contradict each other, pick by Gate 0's answers and list it.
3. **A Design page**: `Struct*/Viewer/Design/Code` (an MDX page or a story) showing each example with its file, via
   `?raw` imports, highlighted, with one line on what it shows. Follow the existing design pages in
   `src/_stories/design/` for the look.

No runtime: nothing is implemented; `declare` only. No package imports these files.

## Checks (your proof)

```sh
npx tsc -p packages/struct/storybook/tsconfig.json     # 0 errors
npx biome check packages/struct/storybook/src/_stories/design
```

The page renders in Storybook (http://localhost:6007, already running; never 6006; one tab of your own, closed after).

## Report

The files; per draft, what its block needed to compile (the disagreements found, and which side you fixed in the code
mock); the list of **draft amendments** the orchestrator must make so the drafts say what the code mocks say (draft,
section, the change); names you had to invent because no draft names them (each one; keep these few).
