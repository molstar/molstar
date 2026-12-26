# Review: struct slice-12 (parts, embedding)

**Verdict: build with changes.** Redesign D5; make D2 plain data; settle D1's ids and contracts before promising any.

Paths: `V/` = `packages/struct/viewer/src/`, `P/` = `packages/struct/plugin/src/`. Nothing was run. **[I]** = inferred.

## Findings

**1. D5: Scene and an inspector cannot be two mounts.** The picked row is not the plugin's: `SceneView` makes its own `SceneTreeModel` (`V/views/scene/scene-view.tsx:428`), and `V/views/scene/scene-picked.ts` says "nothing is the plugin's". The inspector takes that tree for its eye, busy state, volume section and other rows (`scene-inspector-view.tsx:75-87, 241, 328-345`). So the audit's "picks agree without wiring" (4.3) is false: an inspector alone has nothing to show.
The draft's `StructUiHost` (plugin, parts, run, status, theme) lacks what Scene and Export read:

- section state: ui's `SectionList`, `export-panel.tsx:134, 206`
- `editors`: `scene-inspector-view.tsx:328`
- `spec.busy`, `spec.export`: `scene-view.tsx:436`, `export-panel.tsx:391`
- `ctx.focus`, `ctx.subject`: `scene-view.tsx:441`, `export-panel.tsx:402`

Change: one UI host per plugin, several mounts.
```ts
const ui = createStructUi(plugin, spec?);   // places, editors, status, sections, theme, the Scene model; no layout
ui.mount('core.tab.scene', left); ui.mount('core.tab.export', right); ui.dispose();
```
`createStructViewer` is this plus shell and stage; places are composed once. Lost: the one-line form for a single view.
Build Export first: it opens no other view. Scene is the hardest case.

**2. `host.open?.(id)` is a second navigation system, and too small.** `composition.md` (The viewer spec) says navigation is commands, "so a host's own rail does the same". Views pass more than an id: section, context, or a menu group with values (`scene-inspector-view.tsx:290`, `scene-tree.ts:764, 770`, `scene-view.tsx:344`). In Scene alone, Preset, Styles, Clip this…, Slab, Move…, Open Home and "edit where it lives" all lead out.
Change: drop `host.open`. A control asks whether its `view.*` command is there **and its target view exists**; a host may mount its own `view.open`. Precedent: `theme-help.tsx:81`.

**3. Leaving out a view leaves dead controls, and the planned test passes.** Without `core.tab.selection`, the bar's Color and Show as, the menu's Measure… and Clip…, and Scene's Clip and Move still target it (`selection-bar.ts:183-185, 228-252`, `scene-tree.ts:764, 770`). The run fails with `struct.viewer.unknown-view` (`commands.ts:119`), a result, not a throw. Scene's Clip has already added the cut.
`hosts-prompt` is worse. With `unknownHosts: 'ask'` (the app's policy, when hosts are listed) an open waits on `HostsPromptModel.ask`; with no prompt drawn, only an abort or disposal ends it.
Change: finding 2's rule. The test asserts that no visible control targets a missing view and that no open hangs. `hosts-prompt` may be replaced, not left out.

**4. D1's grain: right level, wrong list.**
- `nothing-picked` is deleted by slice-10 (D6; its checklist: "no inspector's half while nothing is picked"). It cannot be a 6.x id.
- `core.home.download` is a second identity: wells are the plugin's `loadActions`, matched by command (`home-model.ts`, `home-forms.ts:246`). Settings areas come from the composed features. Neither set is in `DefaultParts()`. Use the owner's id.
- `core.inspector.{header,actions}` are the frame's in slice-10 D2, outside the `SectionList`. `quick` and `form` exist only in `NodeView`; Focus, Density, groups and other rows have other bodies. One id cannot say which.
- Built-in sections share one model per view (`SelectionPanelModel`, `ExportImageModel`) and have footers, counts and live titles; `SectionPart` has none of these. **[I]** Leaving out and ordering is cheap; replacing needs a contract per section.

Change: promise ids for actions and frame pieces. Sections: leave out and order only. Inspector: `core.inspector.form` with a `when` by kind. Add a table: id, context, left out?, replaced?

**5. `core.node.rename` does not cover rename.** F2 (`scene-view.tsx`, `keys`) and the header's pencil (`scene-inspector-view.tsx`, `NodeView`) are separate code, so an override leaves both live. Change: both ask `tree.actions(row)`; add it to slice-10's ACTIONS.

**6. The http rule is incomplete.**
- `base: location.href` is not enough. The policy confines relative reads to the base's folder (`P/security/policy.ts`, `corePolicy`: `confine: true`), so on `/app/viewer/`, `/1cbs.bcif` is refused "outside the base folder".
- `<struct-viewer url>` loads as origin `url` (`V/element.ts:306`), which "person and host" leaves out, though EMBED-1 names that case.
- A story on the dev server resolves its files to absolute `http:` URLs (mvs `conversion.ts:317`, `resolveUri`), read as `file`: refused. **[I]** The story opens without its structures.

Change: a location on the page's own origin is judged as the relative one it equals: any path for `person` and `host`, the page's folder for `url`, `file` and `link`. The spec already allows relative reads to every origin; untrusted ones gain only the absolute spelling. Read `document.baseURI` at each read, not at creation. Amend `security.md`.

**7. D2: plain data does it.** The plugin's `overrides` is already a closed typed map where a wrong id does not compile (`P/spec.ts:409`). Do the same here:
```ts
viewerSpec: { overrides: { 'core.tab.export': null, 'core.toolbar.camera': { label: 'Fit' } }, add: [MyTab] }
```
A missing field takes the default's, which also fixes EMBED-6. `replace(id, view)` is `patch(id, { view })`. The builder cannot place an added tab, so `tabs` must be spread anyway. The draft's types also miss their aim: `DefaultParts()` returns `PlaceContribution[]` (`id: string`), so no union derives from it, and one widened by `string` accepts `core.tab.exprot`. Use a hand-written `interface StructParts { 'core.tab.scene': RailTabPart; … }` that extensions augment.

**8. Closing `./*` breaks more than D6's entries cover.** Importers outside the package:
- `/places` (`chunkView`): seven extensions
- `/views/export/browser-ports`: video-export
- `/host-params`: the app
- `/parts/*`: Storybook
- `/panes`, `views/scene/scene-other`, `views/selection/selection-tab`, `views/export/export-view`: tests of anvil, assembly-symmetry, model-archive and the app

Name `/places` and `/host-params`, move `browserPorts` to a named entry, add `/testing`. `@molstar/struct-plugin` has the same `./*` and dozens of subpaths in use, `engine/*` among them; the plan is silent on it.

**9. D4 pulls the viewer.** `loads` is `StructHostLoad`, run by `host.ts`, which imports `createStructViewer` statically. Move loads to their own module. `MinimalStructPluginSpec` has no MVS, volume or hover feature, so `mvs` and `emdb` loads fail and click labels are empty: narrow the type, or pick the spec by the loads. Say that creation is async, and what `dispose` does before it ends.

## Three integrations on paper

1. **React, canvas and Scene**: promise or object? (9); Preset does nothing (2); a failed run has no status line; no root styles, theme or undo key are promised outside the viewer.
2. **Row, block, mark replaced**: F2 still renames (5); a menu row needs a `command`, so a host must write a plugin extension (`MenuRowPart` has no `run`, `ToolbarPart` has); which inspector is `quick`? (4)
3. **Less three tabs, plus mine**: dead controls (3); my tab's position needs `tabs` (7).

## Before the first publish

- The narrowed view context is breaking, but it is MOUNT's, last in stage 2; the plan says "all in SPEC and PARTS". Move the type to SPEC.
- Menu ids with an owner break nothing: none is addressable.
- Remove what would ship deprecated: `CardPart.persistent` and `widthPx` (`V/spec.ts`).

## Gate 0

1 (http): disagree as worded; finding 6's rule. 2 (grain): agree in principle, not with the list. 3 (`./*`): agree, the plugin's too. 4, 5, 6: agree.

## Plan

- Stage 1 closes `./*` while `/canvas` comes in stage 2: between them the light canvas has no named path. Move CANVAS to stage 1, after slice-11's SHELL-FIRST.
- DOCS (stage 1) builds `struct-parts`, but replacing a row, block or mark needs PARTS (stage 2): Gate 1 cannot pass as written.
