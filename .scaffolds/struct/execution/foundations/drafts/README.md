# Drafts: the review as a whole

The twenty-four drafts of `foundations`, provisional, reviewed together before any is promoted into `design/`. Read in
this order; each draft's own Gate questions section has the detail and the recommendation.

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
plugin-context.md), `plugin.events`, `plugin.settle(options)`, `plugin.attachCanvas(host) → StructView`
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

## The questions, by weight

**Shape-setting** (they change several drafts):

1. One command definition per operation, no separate operation layer; `plugin.api` generated from it, typed results
   (commands).
2. Two click modes on the canvas (Interact: a click focuses, modifiers select; Select) or one (a click selects, a
   double click focuses) (ux-principles).
3. One serializable `Target` everywhere; `Loci` only from a `loci` entry and inside the hover path (selection).
4. A component is a target (a query, an address list), a bundle only past a limit (scene-model).
5. Named selections are committed and replace "groups"; focus transient, with "Keep this view" (selection, views).
6. Events and states by one rule: an event for every interaction, a state where it has a current value; observe-only,
   behavior through bindings (events).
7. Every read carries an origin and is judged by a policy-checking asset manager (security).
8. The canvas's look is the session's, its device settings are preferences (canvas).
9. Style layers as plugin-owned `struct:layer` nodes over targets, compiled into the engine's cells (themes).
10. A preset is pure data out, applied as one transaction; engine presets wrapped until ported (presets).
11. One label-line registry, shared with Seq\*'s hover card (interaction).
12. A failure carries a result class (control flow) and a specific `struct.*` code (reporting).
13. The library keeps nothing by default; the app opts into IndexedDB (persistence).
14. **The undo table**: commits and opening or clearing a session undone; the camera, the live selection, focus and the
    snapshot list not, each with its own short history (plugin-context).
15. Shift+click extends, Cmd/Ctrl+click toggles, on every surface and in both modes (ux-principles).

**Public API and engine changes** (each the author's OK):

16. **The complete params form** in `@molstar/ui` (every `ParamDefinition` type, nested) with **one editor registry**
    used by every surface; the largest addition, needed by the inspector (packages, commands, views).
17. `@molstar/ui`'s `CommandManager`: `run(id, args, { signal, dryRun })` and concurrent `view` and `read` runs beside
    a commit (packages, commands).
18. The other `@molstar/ui` additions: tree, grouped list, toast host, tasks view, drop target, a storage adapter;
    tabs and the preview card later (packages).
19. **Engine changes**: attaching a canvas after a load (existing representations added), a clock for the animation
    loop, tiled export in the image pass, settle counters (plugin-context, canvas).
20. Seq\*'s asset policy and archive limits promoted to `@molstar/core` (security, packages).
21. The plugin importing seqx-viewer's headless modules by path (the spec model, the ports, `StructureSide`)
    (packages, formats).
22. The `repr` additions if slice 1 needs them: a language built at run time, ids unique across a level (packages,
    session).
23. Seq\*'s `queries` principles module moved into the shared package (selection).
24. Parts of the default UI mountable alone as `@molstar/struct-viewer` exports (views).

**Scope**:

25. Extensions in the first version: all planned ones, with those that have no UI today in a late slice of their own;
    volume tools, orbitals and the ligand editor deferred (features, extensions).
26. How much of v5 translates: the data tree, assets, camera, scene, snapshots with transitions, selections as late
    queries; focus, behaviors beyond their settings and unknown extension ids dropped with an issue (session).
27. Export as MolViewSpec later; loading first (session).
28. The kept record of runs (F-HIST-6): defer with the agent tools? (features)
29. The share link (F-SESS-10) in the first version, as an entry and a view only: recommended yes (features).
30. Size layers deferred until the engine has one (F-REPR-12) (themes).

**Smaller**, in each draft's Gate questions: session file extensions; the history's byte bound and
`settle(options)`; non-flat params in the Options fold; Scene and Selection in one panel; opt-in features in the app;
the Seq\* structure adapter's place; the Storybook's order; auto-framing; animation in the session; the palette's
default; previews headless; granularity per gesture; touch hold; the click slop; the selection and camera history
sizes; the default query language (PyMOL in the default composition); the app's host policy; default bounds; sessions
kept in the browser; recents; tabs sharing a key; numbering; visibility undoable; properties on demand; measurements
by bundle; the stage pane's default side.
