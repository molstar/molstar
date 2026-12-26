# Parts all the way down: what the viewer draws is a list a host edits

<!-- A draft of 2026-12-24, not agreed: Gate 0 of slice-12. Evidence: ../../slice-10/audit/embed.md. Revised the same day
     after a review (../reviews/parts.md): D2 plain data, D5 one host with several mounts, a shorter list of ids in D1. -->

## Intent

An integrator leaves out, changes, replaces or adds any piece they can point at, and takes any one view alone, with no knowledge of how the viewer is made.

## Precedents

- The viewer's own places list: taken, whole: ids, overrides, order, `'...'`. It stops at tabs and toolbar buttons.
- `mountSequenceBand(plugin, element)`: taken, the shape of a view alone.
- ui's stage, which takes its empty mark and hover label from its caller: taken; the viewer hides that today.

## Decision

**D1. The one list goes on downward.** Built-ins become entries like an extension's:

- actions: `core.node.{focus,select,rename,remove,…}`, `core.atom.*`, `core.canvas.*`; one override changes every place that offers it (slice-10,
  one list of actions a row), the F2 key and the header's pencil too
- one new place, `frame`, for the pieces there is one of: `empty-mark`, `hover-label`, `status`, `selection-bar`, `playback`, `legends`,
  `hosts-prompt`, `scale`. Replaced or left out, never added; `hosts-prompt` replaced only, as an open waits on its answer
- sections: left out and ordered; replaced only where a contract is written for that one. Home's wells and Settings' areas keep their owners' ids
- an inspector: `core.inspector.form`, with the kind it is for

| | context it gets | left out | replaced | added |
|---|---|---|---|---|
| action | the row, the atom or the canvas | yes | yes | yes |
| frame piece | its own model | yes, but `hosts-prompt` | yes | no |
| section | its view's model | yes | by a written contract | yes, as now |

The places and the ids stay a closed set in the types: no selectors, so the default UI can still be laid out and tested.

**D2. Plain data, typed**, as the plugin's spec has it:

```ts
viewerSpec: {
  overrides: { 'core.tab.export': null, 'core.toolbar.camera': { label: 'Fit' }, 'core.frame.empty-mark': { view: MyLogo } },
  add: [MyTab], // `after` or `before` an id says where
}
```

A field left out takes the default's. The ids are the keys of `interface StructParts`, written by hand, which an extension augments: a wrong one does not compile.

**D3. What is wrong is refused at creation, by name**: an unknown id with the nearest one, a field no part has, a part without a label or a view, a container without a size.

**D4. A canvas in one call**: `createStructCanvas(element, { loads?, onClick?, spec? })` gives `{ plugin, loaded, dispose }`: ports, a positioned container, the minimal spec. Entry `@molstar/struct-viewer/canvas`.

**D5. Views without the viewer: one host of the UI, several mounts.**

```ts
const ui = createStructUi(plugin, spec?); // places, editors, status, sections, theme, Scene's model; no layout
ui.mount('core.tab.scene', left);
ui.mount('core.tab.export', right);
ui.dispose();
```

Why one host: the picked row is Scene's model, and an inspector mounted by itself has nothing to show. The viewer is this with the shell and the stage.

**A control that leads elsewhere asks whether its `view.*` command and its target are there**, and is not shown when not. Navigation stays the commands';
a host mounts its own `view.open` to take part. The same rule makes a viewer less a tab whole: today the controls that lead to it stay, dead.

**D6. Four entries a newcomer sees**: `/host` (whole), `/element` (HTML), `/canvas`, the plugin's root (one's own UI). Then `/react`.

## Defaults

The default viewer looks as it does: D1 moves pieces into the list and changes none.

**Mock**: none; the examples are the proof.

## Configuration

| Item | Default | Why | Alternatives |
|---|---|---|---|
| parts | the built-in list | one list | edited by D2 |

## Rejected alternatives

- **`editViewerSpec()`, a builder**: says nothing plain data does not, and cannot place a tab.
- **`mountStructView(plugin, element, id)`**: two of them share no picked row.
- **`host.open(id)`**: a second navigation, and too small for a section or a menu's group.
- **Replace by a CSS selector or a render prop a component**: untyped, and breaks with each release.
- **A second set of small components for embedders**: two of each to keep true.

## Consequences

`viewer/_spec/frame.md` (Composition, Places) and `panels.md` (Hosts). Breaking, before the first publish: typed `overrides`, menu ids with their owner, the `./*` export closed, a view's context without the shell.

## Tensions

- Every id is a promise for 6.x, against freedom to move things: settled by stopping at sections, actions and the frame's pieces.

## In the specs

| Decision | Where |
|---|---|
| D1 to D3, D5 | viewer › Composition, Places |
| D4, D6 | viewer › Hosts |
