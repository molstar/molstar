# Drafts: the review as a whole

The twenty-four drafts of `foundations`, promoted at Gate 0 (2026-11-25) into [`design/`](../../../design/README.md),
where they are now edited; these files are kept as the work's record. Read in
this order. Gate 0 is answered ([../gate-0.md](../gate-0.md): as recommended, configurable when in doubt) and each
draft says what is decided.

| Draft | Covers |
|---|---|
| [features.md](features.md) | 302 rows in 39 areas (`F-<AREA>-<n>`): what the viewer does, its plugin part and its UI part |
| [edge-cases.md](edge-cases.md) | 266 cases (`EC-<n>`), each citing the features it covers |
| [ux-principles.md](ux-principles.md) | Part A, interaction: the principles, the core tasks counted, the interaction matrix (one gesture, one meaning), row clicks, the atom menu, the rules for custom command UI and the scene panel's rows |
| [visual-language.md](visual-language.md) | Part B, the visual language on `@molstar/ui`'s foundations: labels, spacing, hierarchy, emphasis, controls, rows, surfaces, words; worked examples (the inspector, a scene row, the selection summary, the export card); the Visual checks and the lint-able subset; proposed foundations additions |
| [views.md](views.md) | the shell (docked panels, cards in the panel's place, the stage pane) and every view: what it shows, what it binds, Defaults with sketches, its mock; parts a custom UI mounts alone; a 50-line custom panel |
| [canvas.md](canvas.md) | per view: the look (session) vs the device (preference), the camera's rules, animations as providers, one image path (tiled) |
| [themes.md](themes.md) | color and size themes as providers (no size layers in v6), painted previews, the data palette in the session, style layers as nodes |
| [interaction.md](interaction.md) | one hover target from every surface, granularity per gesture, label lines from extensions, highlight channels, touch |
| [plugin-context.md](plugin-context.md) | `StructPlugin` over the wrapped Mol\* plugin engine: ownership table, views, ports, lifetime, errors, guards, replacement list |
| [scene-model.md](scene-model.md) | the scene as data derived from the session, a kind registry, components as targets, switches that keep the look, custom properties on demand |
| [selection.md](selection.md) | one serializable `Target`, the live selection (view) and named selections (committed), focus (transient), numbering, query languages |
| [events.md](events.md) | `plugin.events` beside the models: an event for every interaction, a state where it has a current value; observe-only with bindings; the engine moved off rxjs |
| [commands.md](commands.md) | the command surface: ids, effects, results, targets, keys, the full list; parameter UI everywhere (one form, one editor registry) |
| [composition.md](composition.md) | the plugin spec and the viewer spec: features, extensions, lazy stubs, ports and options, default, minimal, custom UI, the app |
| [presets.md](presets.md) | a preset as pure data out (facts and params to nodes), applied as one patch with a mode; the registry, the auto rule, wrapped engine presets, saved presets |
| [session.md](session.md) | the session as one `repr` tree, snapshots as steps, assets, the v5 translator, MolViewSpec |
| [formats.md](formats.md) | one load pipeline, the format registry, MolViewSpec and SeqViewSpec, drop, URL parameters |
| [extensions.md](extensions.md) | the two entries, one place list (each with its view type and lifecycle: stage pane, canvas overlay, tool mode, atom menu rows, …), one section per extension |
| [security.md](security.md) | every read judged by its origin through a policy on the assets port, defaults by host, bounds, safe links, plain text |
| [markdown.md](markdown.md) | descriptions in the engine's Markdown dialect: every link through a link table to a safe command (origin `link`), hover highlights on a `link` channel, images and audio through the policy, extension links and inline renderers |
| [persistence.md](persistence.md) | what is kept through the storage port: stores, keys, versions, budgets, failures; preferences never in a session |
| [reporting.md](reporting.md) | tasks and cancellation, the result class and the specific code, one log with issues and toasts as its views |
| [packages.md](packages.md) | the packages and their imports, the `@molstar/ui` additions, the `@molstar/core` and `repr` additions |
| [../reviews/README.md](../reviews/README.md) | review 1: four independent reviews, consolidated; its decisions (A1 to A5) are applied to these drafts |
| [storybook.md](storybook.md) | the `Struct*` group: Design (pages, Mocks), Components, Features, Viewer, Examples, Extensions |

## Names settled across the drafts

`@molstar/struct-plugin`, `@molstar/struct-viewer`, `@molstar/struct-storybook`, the app `apps/struct-viewer`
(`@molstar/struct-viewer-app`); `createStructPlugin(spec, options?)` (`StructPluginOptions`: Node-safe ports; the
viewer's `domPorts()`), `StructPluginSpec`, `StructFeature`, `StructExtension` (`engine`, `engineHook`),
`StructViewerExtension` (`places`, `editors`, `forms`), `StructCommand` (composition.md); `plugin.commands` (`@molstar/ui`'s
`CommandManager`, with `run`), `plugin.api.<area>.<fn>` (typed results), `plugin.models.<name>` (one table in
plugin-context.md), `plugin.targets` (the target reader), `plugin.events`, `plugin.settle(options)`, `plugin.attachCanvas(host) → StructView`
(`plugin.views`, one in v6); `createStructViewer(plugin, element, viewerSpec?)`; command ids `<area>.<verb>[-<noun>]`
from commands.md's list only (loads `data.load-*`, extensions by their id); configuration `config.<area>.<item>`,
`viewerSpec.<area>.<item>`, `options.<port>`; the undo table in plugin-context.md.

## Review 1's decisions (the author, 2026-11-24: "Yes, as recommended")

- **A1**: the engine's state tree is the truth for `data`; the session tree is its serialized form; the plugin's own
  levels are `repr`-native (session.md, plugin-context.md).
- **A2**: the engine moves off rxjs after the replaced viewer is deleted, in its own lane; one bridge file until then
  (events.md).
- **A3**: wrapped presets apply for real without a hover preview; a canvas before the first load until the engine
  change; one 3D highlight mark in v6; the read policy wraps the asset manager's `resolve`; tiled export and
  `CommandManager.run` with concurrency as changes (presets.md, canvas.md, interaction.md, security.md, packages.md).
- **A4**: panels dock; cards in the panel's place; the stage pane beside the canvas (views.md, extensions.md).
- **A5**: a selection history with Restore, a click slop, modifier selection in Interact mode, an atom menu; the camera
  never reset by a stray gesture, with Back (ux-principles.md, selection.md, interaction.md).

**After the mocks' first play** (the author, 2026-11-24, `sources/author`, "Mocks, batch 1"): the stage pane opens in the
panel's place or floating, never a third column (views, extensions, F-SHELL-17, EC-359); export is Image | Animation on
top with the frame shared and drawn on the canvas, session saving a file action (views, extensions, canvas, F-EXPORT-*,
F-EXT-VIDEO-1); the Selection panel is the selection plus its actions (views, selection, F-SEL-11); a visual language
section and its checks (ux-principles, 12; the mock rules in `../briefs/mocks-rules.md`); batch 2 lists the state
tree and the rest (views, storybook).

**UX principles before more mocks** (the author, 2026-11-24, `sources/author`, "UX principles first"): the UX
principles are split into Part A, interaction ([ux-principles.md](ux-principles.md)), and Part B, the visual language
([visual-language.md](visual-language.md)); both are to be reviewed before the mocks are reworked or batch 2 starts.
The mock rules (`../briefs/mocks-rules.md`) now point at Part B and carry its lint-able subset.

**The visual language's second review** (the author, 2026-11-24, `sources/author`, "Visual language, review"): bigger
type-strip icons (visual-language B5, B8; `Segmented` `lg` proposed in `@molstar/ui`); squircle swatches with a
concentric ring, tiles two units apart (B2, B4); a fold's header stays put (B2; fixed in `@molstar/ui`); the narrow
width redone, with what `@molstar/ui` still lacks (B10); the inspector as a quick section over the regular form, a
select per choice with its params button, the component as the title (B1, B3; views, Scene, `viewerSpec.inspector.*`);
the canvas toolbar as one compact pill (B7; views, Stage chrome); the export card's Image | Animation tabs over a
preview of the frame with Auto-crop, superseding the frame drawn only on the canvas (views, Export; canvas;
features; extensions).

## Gate 0

The questions the drafts carried (the shape-setting ones, the public API and engine changes, scope, the smaller ones)
and those the mocks raised are in [../gate-0.md](../gate-0.md), each with its recommendation. The author, 2026-11-25:
"ok, go as recommended and we amend as needed once this actually runs. when in doubt, generally go with "configurable"
route." The drafts were amended to say what is decided (`../briefs/gate-0-amend.md`): a pick among reasonable options
is the default of a Configuration row.
