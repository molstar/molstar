# Drafts: the review as a whole

The twenty-two drafts of `foundations`, provisional, reviewed together before any is promoted into `design/`. Read in
this order; each draft's own Gate questions section has the detail and the recommendation.

| Draft | Covers |
|---|---|
| [features.md](features.md) | 285 rows in 39 areas (`F-<AREA>-<n>`): what the viewer does, its plugin part and its UI part |
| [edge-cases.md](edge-cases.md) | 238 cases (`EC-<n>`), each citing the features it covers |
| [ux-principles.md](ux-principles.md) | the principles, the interaction matrix, the rules for custom command UI and the scene panel's rows |
| [views.md](views.md) | the shell and every view: what it shows, what it binds, Defaults with sketches, its mock |
| [canvas.md](canvas.md) | per view: the look (session) vs the device (preference), the camera's rules, animations as providers, one image path (tiled) |
| [themes.md](themes.md) | color and size themes as providers, painted previews, the data palette in the session, style layers as nodes |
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
| [extensions.md](extensions.md) | the two entries, the places (with editors and label lines), one section per extension |
| [security.md](security.md) | every read judged by its origin through a policy on the assets port, defaults by host, bounds, safe links, plain text |
| [persistence.md](persistence.md) | what is kept through the storage port: stores, keys, versions, budgets, failures; preferences never in a session |
| [reporting.md](reporting.md) | tasks and cancellation, the result class and the specific code, one log with issues and toasts as its views |
| [packages.md](packages.md) | the packages and their imports, the `@molstar/ui` additions, the `@molstar/core` and `repr` additions |
| [storybook.md](storybook.md) | the `Struct*` group: Design (pages, Mocks), Components, Features, Viewer, Examples, Extensions |

## Names settled across the drafts

`@molstar/struct-plugin`, `@molstar/struct-viewer`, `@molstar/struct-storybook`, the app `apps/struct-viewer`
(`@molstar/struct-viewer-app`); `createStructPlugin(spec)`, `StructPluginSpec { features, extensions?, config? }`,
`StructFeature`, `StructExtension` (`engine`: declarative registry entries; `engineHook?(ctx)`: the imperative rest);
`plugin.commands`, `plugin.api.<area>.<fn>`, `plugin.models.<name>`, `plugin.settle()`, `plugin.attachCanvas(host) → StructView` (`plugin.views`, one in v6);
`createStructViewer(plugin, element, viewerSpec?)`; command ids `<area>.<verb>[-<noun>]`, loads `data.load-*`.

## The questions, by weight

**Shape-setting** (they change several drafts):

1. The session tree is the truth, commits are `repr` patches bridged into the engine's state tree; serializing at save
   is the fallback (session).
2. One command definition per operation, no separate operation layer; `plugin.api` generated from it (commands).
3. Two click modes on the canvas (Interact: a click focuses; Select) or one (a click selects, a double click focuses)
   (ux-principles).
4. Panels dock beside the canvas; floating glass panels over it are rejected (ux-principles, views).
5. One serializable `Target` everywhere; `Loci` only from a `loci` entry and inside the hover path (selection).
6. A component is a target (a query, an address list), a bundle only past a limit (scene-model).
7. The live selection is view state (never undone); named selections are committed and replace "groups"; focus is
   transient with a short history (selection).
8. Events and states by one rule: an event for every interaction, a state where it has a current value; observe-only,
   behavior through bindings (events).
9. Every read carries an origin and is judged by a policy on the assets port (security).
10. The canvas's look is the session's, its device settings are preferences (canvas).
11. Style layers as `struct:layer` nodes over targets, compiled into the engine's cells (themes).
12. A preset is pure data out, applied as one patch; engine presets wrapped until ported (presets).
13. One label-line registry, shared with Seq\*'s hover card (interaction).
14. A failure carries a result class (control flow) and a specific `struct.*` code (reporting).
15. The library keeps nothing by default; the app opts into IndexedDB (persistence).

**Public API and engine changes** (each the author's OK):

16. **The complete params form** in `@molstar/ui` (every `ParamDefinition` type, nested) with **one editor registry**
    (by command, provider, field format, param type) used by every surface; the largest addition, needed by the
    inspector in slice 1 (packages, commands, views).
17. The other `@molstar/ui` additions: tree, grouped list, toast host, tasks view, drop target,
    `CommandManager.run`, non-flat params in the command menu, a storage adapter; tabs and the preview card later
    (packages).
18. Seq\*'s asset policy and archive limits promoted to `@molstar/core` (security, packages).
19. Tiled image export added to the engine's image pass (canvas).
20. `@molstar/plugin` and `@molstar/graphics` moved from rxjs to `@molstar/core/reactive` (events).
21. The `repr` additions if slice 1 needs them: a language built at run time, ids unique across a level (packages,
    session).
22. `@molstar/ui`'s `commands` index re-exports a view: the plugin imports the models by path, or the index is split
    (packages).
23. Seq\*'s `queries` principles module moved into the shared package (selection).

**Scope**:

24. Extensions in the first version: all planned ones, with those that have no UI today in a late slice of their own;
    volume tools, orbitals and the ligand editor deferred (features, extensions).
25. How much of v5 translates: the data tree, assets, camera, scene, snapshots with transitions, selections as late
    queries; focus, behaviors beyond their settings and unknown extension ids dropped with an issue (session).
26. Export as MolViewSpec later; loading first (session).
27. The kept record of runs (F-HIST-6): defer with the agent tools? (features)

**Smaller**, in each draft's Gate questions: session file extensions; the history limit and `settle(options)`;
non-flat params in the Options fold; Scene and Selection in one panel; opt-in features in the app; the Seq\* structure
adapter's place; the Storybook's order; auto-framing; animation in the session; the palette's default; previews
headless; granularity per gesture; touch hold; the app's host policy; default bounds; sessions kept in the browser;
recents; tabs sharing a key; numbering; visibility undoable; properties on demand; measurements by bundle.
