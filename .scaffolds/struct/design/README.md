# Designs

One file per topic. A design says what is true and why: intent, precedents, tensions, the decision, rejected
alternatives, consequences (§design-first), from the method's [template](../../_method/design.md). No status field:
what is here is agreed; drafts live in `execution/<work-id>/drafts/` until the author agrees them. A design that adds
something drawn has a **Defaults** section with its mock (`Struct*/Viewer/Design/Mocks/`, §interactive-mocks), or its
view's `Viewer/*` story once the view lands and the mock is retired.

**Invariant**: features, behaviors and edge cases are written as what the viewer does, never as what an earlier viewer
did; earlier viewers are not named here.

**Headless first, composable always**: every design says which of its parts are the plugin's (headless models,
managers, commands) and which are the default UI's (views over them), and how a spec leaves the part out.

| Design | Covers |
|---|---|
| [features.md](features.md) | 313 rows in 39 areas (`F-<AREA>-<n>`): what the viewer does, its plugin part and its UI part |
| [edge-cases.md](edge-cases.md) | 300 cases (`EC-<n>`), each citing the features it covers |
| [ux-principles.md](ux-principles.md) | Part A, interaction: the principles, the core tasks counted, the interaction matrix (one gesture, one meaning), row clicks, the atom menu, the rules for custom command UI and the scene panel's rows |
| [visual-language.md](visual-language.md) | Part B, the visual language on `@molstar/ui`'s foundations: labels, spacing, hierarchy, emphasis, controls, rows, surfaces, words; worked examples (the inspector, a scene row, the selection summary, the Export tab); the Visual checks and the lint-able subset; proposed foundations additions |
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
| [storybook.md](storybook.md) | the `Struct*` group: Design (pages, Mocks), Components, Features, Viewer, Examples, Extensions |
