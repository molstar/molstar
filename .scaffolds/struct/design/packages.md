# Packages: a headless plugin, a default UI, a default composition, and what `@molstar/ui` gains

## Intent

Struct\* is split so that the headless plugin can be used, tested and composed without any UI, the default UI is a
thin layer over it, and the default app is only a composition. Shared UI that is not about structures goes into
`@molstar/ui`, where Seq\* and later Struct\* modules use it too (the author: "We should also figure out if we should
extend packages/ui/core with some new modules that will be useful for the struct viewer").

## Precedents

- Seq\*: taken, `seqx-core` (headless) and `seqx-viewer` (the views) with a storybook package and examples beside them;
  extensions as packages of their own; mocks in the storybook package. Departs: Struct\*'s headless part is a plugin
  over an engine, not a language core.
- The Mol\* plugin engine's packages (`@molstar/engine`, its React UI, `@molstar/engine-headless`): taken, the engine
  package and the headless renderer; not taken, the React UI package.

## Decision

### The packages

| Package | Path | What | Published |
|---|---|---|---|
| `@molstar/struct-plugin` | `packages/struct/plugin` | `StructPlugin`, its models, commands, the session and its v5 translator, loading (structures, volumes, MolViewSpec, SeqViewSpec), the Seq\* structure link's plugin side, `StructFeature` and `StructExtension` | yes |
| `@molstar/struct-viewer` | `packages/struct/viewer` | `createStructViewer`, `StructViewerSpec`, the views (shell, stage, panels, cards, dialogs), the Seq\* band, styles | yes |
| `@molstar/struct-storybook` | `packages/struct/storybook` | the design pages, the mocks (`Struct*/Viewer/Design/Mocks`), stories of the real viewer and of the extensions' UIs, fixtures | private |
| `@molstar/struct-viewer-app` | `apps/struct-viewer` | the default composition: `DefaultStructPluginSpec()` plus the default viewer spec, URL parameters, the page | private (app) |

The app's package name follows the repository's app convention (`kind: app` in the inventory); the folder is
`apps/struct-viewer` as the author named it.

### Layers and imports

```
apps/struct-viewer ──► struct-viewer ──► struct-plugin ──► plugin (core), mvs (runtime), seqx-core, model, graphics, io, core
                          │                    │
                          ├──► ui (views)       ├──► ui (headless models only)
                          └──► seqx-viewer      └──► seqx-viewer (headless modules only)
extensions/<x>/src/struct-plugin.ts ──► struct-plugin
extensions/<x>/src/struct-viewer.tsx ──► struct-viewer (+ struct-plugin)
```

- **`@molstar/struct-plugin`** imports `@molstar/core`, `io`, `model`, `graphics`, `@molstar/engine` (core, never its
  React UI), `@molstar/mvs`, `@molstar/seqx-core`, and `@molstar/ui`'s headless models only: `commands` (the manager,
  registry, keymap, invocation), `history`, `log`, `status`, `forms` (`ParamsFormModel`). Why: the plugin's commands,
  undo, log and status are those models; a custom UI then binds the same objects the default one does. It imports no
  `.tsx`, no `@molstar/ui/dom`, no `@molstar/ui/shell` or `stage` (the UI's). From `@molstar/seqx-viewer` it imports
  only its headless modules, through subpath exports seqx-viewer adds for them (never a path into its `src`, the root
  rule): the spec model (the history participant), the ports, the structure link (`StructureSide`) and
  `createSeqViewer` with no target (headless); never its views. Why: those live in seqx-viewer today (review 1); they
  move into seqx-core with Seq\*'s next slice, and the plugin's imports follow.
- **`@molstar/struct-viewer`** imports `@molstar/struct-plugin`, `@molstar/ui` (any module), `@molstar/seqx-viewer`,
  and nothing of `@molstar/engine` directly (the engine is the plugin's: `plugin-context.md`, Guardrail 1).
  `@molstar/graphics` only for what the canvas host needs (the canvas element's attach), through the plugin's canvas
  port where possible.
- **Extensions**: an extension that has a Struct\* part gets two entry points, `src/struct-plugin.ts` (a
  `StructExtension`: commands, the engine hook, registrations; headless) and `src/struct-viewer.tsx` (its views:
  panels, rows, cards, export sections). The second may import the first, never the reverse. An extension with no UI
  has only the first. The extensions' entry points for the viewers this replaces are removed when those viewers are.
- **Lazy extensions**: the default composition loads an extension's viewer entry by dynamic import when its UI first
  shows (`composition.md`); the plugin entry is loaded with the spec.

### Enforcing the layers

Biome `noRestrictedImports` overrides (architecture, not style):

| Files | Forbidden |
|---|---|
| `packages/struct/plugin/**` | `@molstar/ui/dom*`, `@molstar/ui/shell*`, `@molstar/ui/stage*`, `@molstar/ui/components/*`, `@molstar/ui/react*`, `@molstar/ui/elements/*`, `**/*.tsx`, `@molstar/seqx-viewer` except its headless subpath exports, `@molstar/plugin-ui-v5*`, `@molstar/struct-viewer*`, `rxjs` (except the one engine bridge file, `src/engine/bridge.ts`: plugin-context.md, Guardrail 4) |
| `packages/struct/viewer/**` | `@molstar/engine/*`, `@molstar/plugin-ui-v5*`, `rxjs` |
| `apps/struct-viewer/**` | `@molstar/engine/*`, `rxjs` |
| `packages/extensions/*/src/struct-plugin*.ts` | `@molstar/struct-viewer*`, `@molstar/ui/dom*`, `**/*.tsx` |

`check:workspace` keeps the dependency direction; `inventory.json` gets the four packages; the root `tsconfig.json`
references them; each published package's `package.json` has `"./<dir>/_test/*": null` for its test folders.

### What `@molstar/ui` gains

Each is generic (no structure in it) and a public API change, with its own spec section and stories under the UI
group. "Built" was in `packages/ui/core/src` before Struct\*; "built in slice-0" names the lane and the merge that landed it
(slice-0's fix lane changed built parts only: the dismiss layer, the tooltip); `slice-<n> (LANE)` is the slice and the
lane of the slicing plan that lands it, the lane that first draws it; **no** is not added, with what is used instead.

| Addition | Who needs it | Decision |
|---|---|---|
| `CommandManager.run(id, args, options: CommandRunOptions)` (`signal`, `dryRun`), concurrency by effect (`view`, `transient`, `read` beside a commit; commits queue) | [commands.md](commands.md), [plugin-context.md](plugin-context.md); `Viewer/Command menu` (the mock retired), `Export`, `Home` | built in slice-0 (UI-NOW, `7466a572d`); `dryRun` serves the export card's check |
| `CommandManager.group(label, fn({ signal, run }), hooks?, options?)`: runs through its bound `run` pass its lane inline; a group given a running lane run's signal joins it; the checkpoint as hooks (`begin`, `commit`, `rollback`); one outcome; any other nested lane run refused (`blocked`) | [commands.md](commands.md), [plugin-context.md](plugin-context.md); presets and loaders that compose commands | slice-1, its first lane (GATE 1); done when ui's `commands/_spec` 4.6–4.7 is updated (its "until a design says…" line replaced) |
| `CommandResult.changed`; `CommandRunOptions` `origin`, `gesture`, `onProgress`, passed to a command as `run`'s fourth argument | commands.md (Results and errors, Running from a host), security.md (`safe`), reporting.md (progress) | slice-1, the same lane (GATE 1); done when ui's `commands/_spec` 4.6–4.7 is updated |
| `when` and `check` may return `{ message, code, data? }`, carried as the outcome's `detail` on `blocked` and `invalid` | commands.md (Results and errors: `struct.command.needs-missing`, `struct.target.ambiguous`, `struct.command.confirm-required`) | slice-1, the same lane (GATE 1); done when ui's `commands/_spec` 4.6–4.7 is updated |
| params form: every `ParamDefinition` type, nested (`components/params/params-form.tsx`; the menu's Options fold draws it) | commands, views | built |
| params form: an editor registry (type, format, provider) read by every form | commands, extensions | built (FORMS; the inspector, SCENE, binds it) |
| a safe inline-HTML parser (an allowlist of inline tags to DOM nodes, beside `Markdown`): label lines in `html` | interaction | built in slice-0 (UI-NOW, `7466a572d`; `inlineHtml`); the hover label binds it in slice-1 (SEL) |
| params form: a row for a param no editor claims ("Open where it lives", EC-248) | `Viewer/Scene` (the mock retired), `StateTree` | built (FORMS) |
| params form: "N changed" and `Expandable` `meta` | visual-language B3; `Viewer/Settings` (the mock retired), `Selection` | built (FORMS) |
| params form: a per-row changed mark and Use default | F-LOOK-2; `Viewer/Settings` (the mock retired), `Scene` | built (FORMS) |
| params form: a field error (`aria-invalid`, a line under the field) | visual-language B9; `Viewer/Home` (the mock retired) | built in slice-0 (UI-NOW, `7466a572d`) |
| params form: disabled, a whole form or a field, with its reason | `Viewer/StateTree`, `Export` | built (FORMS) |
| params form: paging past two levels | EC-251; `Viewer/Scene` (the mock retired) | built (FORMS) |
| params form: a select's choices with their own `when` (applies to some, absent for none) | themes; `Viewer/Command menu` (the mock retired), `Scene` | built (FORMS) |
| `components/tree` (folds as one block, one chevron, 12 px a level, keys, virtual) | views; the scene panel, the state tree | built; reorder stays `reorderRows` |
| `ViewRow` `size`, `content`, `plain`, actions on hover, `rowState`, row states | visual-language B6 | built |
| `ColorTile`, a Uniform swatch opening the picker | `Viewer/Volume`, `Selection` | built |
| `Swatches`, `Caption`, `Segmented` `lg`, units, toolbar badge, view kind, `Expandable` footer, `.msui-block`, the narrow form | visual-language, Proposed additions | built |
| `ViewToolbar` with a growing multi-line field | `Extensions/Command language` | built |
| status actions and auto-dismiss with its countdown (`StatusModel.post`, `StatusLine`): the toast host | every finished action and failure ([reporting.md](reporting.md)) | built |
| a checklist row (`ViewRow` `role="checkbox"`) | `Viewer/Sequence` | built |
| status tasks with parent and children (the tasks view) | reporting; `Viewer/History` (the mock retired) | built (HIST-LOG) |
| `LogEntry` `code`, `context`, `action`, `count` | reporting; `Viewer/History` (the mock retired) | built (HIST-LOG) |
| `HistoryView`: go to a step by command, a step's target, the large-scene notice | `Viewer/History` (the mock retired) | built (HIST-LOG) |
| `dom/drop-target` per element (the shell's whole-area drop exists) | `Viewer/Home` (the mock retired) | built (HOME) |
| storage adapter: a namespaced store over IndexedDB with a `localStorage` mirror for the first paint, tolerating throwing ([persistence.md](persistence.md)) | the app's `browserStorage()`, never the plugin's default (memory) | built (SETTINGS) |
| shell: a card's own width | views (export 640); `Viewer/Viewer` (the mock retired), `StagePane` | built (SHELL) |
| shell: Back in a card's title bar | views, extensions; `Viewer/Viewer` (the mock retired), `StagePane` | built in slice-0 (UI-NOW, `7466a572d`; `view.back`) |
| shell: a compact height rule, a side sheet, `sheet.height` | views, F-SHELL-9, EC-353; `Viewer/Viewer` (the mock retired) | slice-4 (HOSTS) |
| shell: a focused view claims Escape before the card closes | `Viewer/Places` | built (SHELL) |
| shell: a reactive view title (a snapshot's name, a summary) | `Viewer/Snapshots`, `Selection` | built in slice-0 (UI-NOW, `7466a572d`) |
| shell: a floating window's corner placement, kept per pane | `Viewer/Viewer` (the mock retired), `StagePane` | built (SHELL) |
| stage: bottom-row slots shared by the selection and trajectory bars | `Viewer/Viewer` (the mock retired) | built (SHELL) |
| command menu: a row's thumbnail and description | presets, views; `Viewer/Looks` | built (MENU) |
| command menu: a second control in a format, a long explanation, `not-found` vs `invalid`, a failed run's hint and `field` | commands; `Viewer/Command menu` (the mock retired) | built (MENU) |
| command menu: the group minimum and the placement (`viewerSpec.menu.groupMin`, `placement`) | commands | built (MENU) |
| context menu: a title row; per-item picture and description | ux-principles (atom menu); `Viewer/Selection` (the mock retired), `Scene` | built in slice-2 (SELECTION: `title`, `picture`; a description is `disabled`'s reason only) |
| `Choices` columns by width | `Viewer/Command menu` (the mock retired) | built (MENU) |
| `ActionFooter`: a disabled reason, a tooltip, no apply action | `Viewer/Selection` (the mock retired), `Home`, `Settings` | built in slice-0 (UI-NOW, `7466a572d`) |
| `SettingsView` meta and footer slots | `Viewer/Settings` (the mock retired) | built (SETTINGS) |
| Markdown: link states (inert, as text), focus and tap, an image's height bound | markdown; `Viewer/Snapshots` (the mock retired) | built in slice-2 (SNAPSHOTS: `MarkdownLinkState`, `hoverOnly`, `maxImageHeight`) |
| `StepCard` slots (transition scrubber, audio bar) | views; `Viewer/Snapshots` (the mock retired) | built in slice-2 (SNAPSHOTS: `step`, `footer`, `title: false`; the scrubber is the playback bar's, in `step`) |
| `TimelineRow` actions slot | `Viewer/Sequence` | built (SEQ-BAND) |
| a styled number field with its unit outside the form | `Viewer/Volume` | built (FORMS) |
| several keys per command; bindings as a table by mode; Help's keys by area and scope, search | commands, Keys; `Viewer/Help` | built (HELP) |
| `TextInput` key port; a completion listbox that keeps the field's focus; a mono label, a marked part of a label | `Extensions/Command language` | slice-3 (CMDL) |
| a plot's axes and a ticked scale | `Extensions/Model Archive` | **no**: in the extension until a second plot needs them |
| a view head slot above the scroll | `Viewer/Help` | **no**: `ViewToolbar` in a fill view |
| `components/grouped-list` | the selection panel, the snapshot list | **no**: rows and `reorderRows`; no mock needed it |
| `components/tabs` | stage panes | **no**: `Segmented` in a pane's body from two plots; the shell's groups tab |
| `components/preview-card` | the export card | **no**: the card composes `SectionList`, `Segmented`, `ParamsForm`, `ActionFooter`; promoted when a second card needs the frame (§promote-on-reuse) |
| `stage`: the crop box; a `StagePlaceholder` export | the image export | **no**: in the viewer until a second user |

What stays in Struct\* (viewer-specific): the scene, selection, measurement, volume and trajectory panels; the
export card and its image preview; the theme and representation pickers (they read the plugin's registries); the
hover label's lines from loci; the snapshot deck's adapter; the Seq\* band and its link; the bridges from the plugin to
status, log and toasts.

### The params form: one control per parameter type

What the form draws for each `ParamDefinition` type, and where the control lives. "ui" is `@molstar/ui`
(generic, built on its components; the form draws every type, nested, today: `components/params/params-form.tsx`); "viewer" is `@molstar/struct-viewer`'s editor registered by type, format or
provider ([commands.md](commands.md), Parameter UI everywhere). A type no editor claims shows its value read-only with
"Open where it lives" when a command or node edits it elsewhere, never "unsupported" (EC-248).

| Param type | Control | Where |
|---|---|---|
| `boolean`, `text`, `select`, `number` (with or without a range: a slider) | a field, a toggle, a select, a slider | ui (built) |
| `multi-select` | a checklist, `Choices` with several on | ui (built) |
| `color` | a swatch opening `ColorPicker` | ui (built) |
| `color-list` | interpolate or set, a strip of stops, a list of presets painted as strips, add and remove a stop | ui (built) |
| `interval` | a two-handle range with both values editable | ui (built) |
| `vec3`, `mat4` | three fields in a row; a matrix as a folded 4×4 grid (rare: advanced only) | ui (built) |
| `line-graph` | the transfer function editor (points on a histogram) | ui (built) |
| `group` | a fold with a head summarizing what differs from the defaults (`presets` as a menu in the head); `isFlat` inline | ui (built) |
| `mapped` | a select of the name, then the chosen name's params below; switching keeps what carries over (EC-38, EC-249) | ui (built) |
| `conditioned` | the condition as a segmented control, the conditioned param below | ui (built) |
| `object-list` | rows with a one-line summary, add, remove, reorder, a row expanding to its form | ui (built) |
| `converted` | the converted param's control, values converted both ways | ui (built) |
| `url`, `file`, `file-list` | a field and a picker that is also a drop target | ui (built; the per-element drop target with Home's slice) |
| `script` | a query field with its language, checked as typed | viewer (the `target` editor: Struct\*'s query languages) |
| `value-ref`, `data-ref` | a pick of the scene's nodes of the right kind | viewer (the `node` editor) |
| `value`, hidden params | not drawn | ui |

The form is a headless model (`ParamsFormModel`, with nested paths, folds and validity) and a view; what it gains is
the editor registry and the rows of the additions table; its
tests run in Node (the model) and in the browser's event order (the view, as the manifest's testing line says). Its performance representative: a representation's full form (cartoon with the
chain-id theme, about 60 params at three levels) renders in one frame and an edit re-renders the changed field only.

### What `@molstar/core/repr` gains, if slice-1's schema needs it

From `session.md`; slice-1 checks each against the session language and adds what it needs:

- **A language built at run time**: the session language's kinds come from the composition's registry (transformers
  and extensions), so the language description is assembled when the plugin is created, not written once. Needs
  `repr/schema` to accept a description built in code (it may already); checked in slice-1.
- **Ids unique across a level**: cells are addressed by ref across the whole data level, not only among siblings; a
  validation option for "unique within this subtree".

### What `@molstar/core` gains

From `security.md`, so Seq\* and Struct\* share one policy: `policyAssets`, `AssetPolicy`, `ArchiveLimits` and the zip reader's bounds,
from Seq\* to `@molstar/core/util/assets-policy` and `@molstar/core/data/archive`; Seq\* imports them from there. Built in
slice-0 (CORE-POLICY, `3000012dc`).

### Folder layout of `@molstar/struct-plugin`

```
packages/struct/plugin/
  _spec/README.md            the plugin's spec: the object, ownership, engine, lifetime, ports, errors, settle, commands
  src/
    plugin.ts                createStructPlugin, StructPlugin
    spec.ts                  StructPluginSpec, StructFeature, StructExtension, DefaultStructPluginSpec, MinimalStructPluginSpec
    engine/                  the engine spec, the bridge (`bridge.ts`, the only rxjs), adapters
    models/                  scene, selection, focus, hover, camera, snapshots, session, history, log, tasks, settings, ...
    commands/                one file per area: structure, selection, focus, measure, volume, export, session, ...
    session/                 the language, save, open, the v5 translator
    load/                    formats dispatch, MolViewSpec, SeqViewSpec, drop, URL
    features/                one folder per StructFeature that is more than commands
    _test/
```

`@molstar/struct-viewer` mirrors it: `views/` per panel, `shell/` (the composition of `@molstar/ui`'s shell),
`stage/`, `cards/`, `sequence/` (the band), `styles/`.

## Configuration

None: packages and layers are not configurable.

## Rejected alternatives

- **One package with a headless entry** (`@molstar/struct-viewer/plugin`): the lint cannot keep a headless entry
  DOM-free as cleanly as a package boundary can, and a custom UI would install the default views.
- **The plugin importing no `@molstar/ui` at all** (its own command and history types): two command models, one in the
  plugin and one in the UI, with an adapter between; the UI's models are already DOM-free and tested in Node.
- **Extensions as separate Struct\* packages** (`@molstar/struct-ext-<x>`): the extension's engine code, its formats
  and its UI belong together; two entry points in one package keep them so.
- **The plugin importing seqx-viewer's modules by path**: the root rule forbids reaching into a package's `src`;
  subpath exports until the move.
- **The app named `@molstar/struct-viewer`**: taken by the library; the app is `@molstar/struct-viewer-app`.

## Consequences

- New hot files in slice-1: `biome.json`, `scripts/workspace/inventory.json`, the root `tsconfig.json`,
  `storybook/packages.ts`, `pnpm-lock.yaml`.
- `@molstar/ui` additions are lanes of their own, each with its spec section and stories under the UI group.
- The `designs-in-specs` map gets `plugin` and `viewer` keys (already there) and `ui` keys for the additions.

## Tensions

- **The seqx-viewer subpath exports**: the plugin's headless imports from a viewer package are a stopgap; carried until
  Seq\*'s next slice moves them into seqx-core.

## Self-check

- Claim: the split lets a host use the plugin with no UI and replace the default UI whole.
- Negated: a custom UI needs something only the default viewer has. Guarded by the rule that every viewer action is a
  plugin command and every viewer state a plugin model; a story with a minimal custom UI (a few buttons over
  `plugin.models` and `plugin.commands`) tests it.

## In the specs

| Decision | Where |
|---|---|
| The packages and their layers | plugin/architecture › Packages |
| The plugin imports only `@molstar/ui`'s headless models | plugin/architecture › Packages |
| The viewer imports no engine | viewer › Packages |
| Extensions' two entry points | plugin/security › Extensions |
| `@molstar/ui` additions | design-only: each lands with its own spec section in `@molstar/ui` |
| `repr` additions | design-only: each lands in `@molstar/core/repr`'s spec when agreed |
