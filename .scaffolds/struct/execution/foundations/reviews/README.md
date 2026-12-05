# Review 1: the drafts as a whole (2026-11-24)

Four independent reviewers read the 22 drafts at `bb794791a` cold, each through one lens; their full findings are
beside this file: [code-claims.md](code-claims.md) (the drafts' claims against the code), [consistency.md](consistency.md)
(the set as one design), [ux.md](ux.md) (the person using it, the edge cases), [principles.md](principles.md) (the
principles, tests, performance, slice order). About 150 findings; this page consolidates them.

## The verdict

The direction holds (headless plugin, commands, one form and editor registry, presets as data, events beside states,
the plural view API), but the set is not ready to promote. One decision is answered both ways across the drafts and
the code says the chosen answer does not work on the wrapped engine as written (A1); the rxjs move is mis-scoped (A2);
several designs assume engine capabilities that do not exist (A3). The rest is consistency and UX work an agent can do
once A1 to A5 are decided.

## A. Decisions for the author

**A1. Where committed data lives** (all four reviews; blocks). plugin-context.md has the engine's state tree as the
data's owner; session.md and scene-model.md have the session tree as the truth with commits bridged to the engine. The
code: the engine writes the data tree outside any command (the focus representation, volume streaming, the structure
managers); `core/state`'s builder has no positional insert, reorder or rename; engine refs (`UUID.create22`) can start
with `-`, which `repr` ids reject; read-back on settle makes the engine a second truth and diffs the whole tree.
*Recommendation*: for v6, **the engine's state tree is the truth for the `data` level** (consistent with wrapping the
engine whole); the session tree is its serialized form, written at save and read at open (session.md's own fallback),
with refs mapped to `repr` ids at the edge. The plugin's own levels (selections, view, snapshots, looks the plugin
owns) are `repr`-native from the start. Revisit "session tree as truth" with the replacement list. A short spike before
slice 1 lists the transformers whose params are not plain JSON (principles review, slice 0).

**A2. The rxjs move's scope** (code claims, principles; blocks). 33 packages depend on `@molstar/plugin`; the React
plugin UI and the viewer being replaced consume its streams typed as rxjs's `Observable`, which ours is not assignable
to, so "the plugin UI last or never" is impossible; the counts in events.md were off (plugin core 11 files, graphics
20); none of the "missing operators" is used (the gap is `asyncScheduler`); the pointer source is core's input
observer. *Options*: (a) move the engine now and adapt every consumer in the same lane (large, touches code that will
be deleted); (b) **move after the replaced viewer and its packages are deleted**, keeping the one bridge file until
then; (c) move the engine but keep its public stream types rxjs-compatible through the interop. *Recommendation*: (b),
with the bridge as the only rxjs in Struct\*, its own lane and gate when it runs.

**A3. Engine capabilities the designs assume** (code claims; each an engine change or a redesign):
- *Presets on a scratch branch*: no branching exists; engine presets commit step by step and touch the focus behavior.
  → wrapped presets apply for real (one undo step through a checkpoint), no hover preview for wrapped presets; pure
  presets (the ported catalog) preview.
- *Attach the canvas after load, detach*: the engine sets its canvas once and never adds representations built before.
  → engine change (small: add existing representations on attach) or the plugin creates the canvas before the first
  load; recommend the engine change.
- *Five highlight channels with their own colors*: 3D has one highlight mark and one color. → v6: hover and the rest
  share the mark, channels are a plugin concept for the panels and the sequence; per-channel colors in 3D later.
- *Every read through the policy*: engine transforms call `AssetManager.resolve` (no origin), many reads bypass the
  manager (`ajaxGet`, `fetchData`). → the policy wraps the manager's `resolve` (a policy-checking manager) with the
  origin carried by the load command's scope; bypassing reads listed and moved onto the manager as found.
- *Tiled export*: the image pass renders whole. → engine change in the export slice (already a gate question).
- *`CommandManager` runs one command at a time and has no `run`*: a click or a camera command would wait for a load.
  → `@molstar/ui` change: concurrent runs for `view` and `read` effects, `run(id, args)` (already proposed).

**A4. Floating or docked** (UX, consistency; blocks): features F-SHELL-1/3 and extensions' cards float in glass over the
canvas; ux-principles and views dock. *Recommendation*: docked panels (the decision in ux-principles), cards open in
the panel's place, plus one new place: a **stage pane** beside the canvas for plots (PAE, Ramachandran, RMSD).

**A5. The selection is easy to lose** (UX; blocks): a stray click on empty space or Escape clears it, never undoable.
*Recommendation*: keep the live selection out of undo, but add a bounded **selection history** ("Previous selection",
a "Selection cleared · Restore" toast) and a drag threshold before a press counts as a click; Interact mode selects
with Shift/Cmd+click; an atom context menu in both modes.

## B. Fixes an agent can make once A is decided

- **Headless defaults** (principles; blocks): the plugin's port defaults name DOM things (the DOM host clock, an anchor
  download, browser storage, the DOM canvas host, key scoping). → the plugin's defaults are Node-safe (manual clock,
  bytes returned, memory storage, no canvas); DOM defaults live in `@molstar/struct-viewer` and the app.
- **One command vocabulary** (consistency, UX): `select.*`/`selection.*`, `measure.*`/`measurement.*`, `load.*`/
  `data.load-*`, `membrane.*`/`anvil.*`; about 25 commands used by drafts missing from commands.md's list.
- **One set of public types**: `plugin.commands` (a `CommandManager` or a wrapper), `StructExtension` and the viewer
  extension (three shapes each), `StructFeature`'s and `StructCommand`'s fields, `models.scene` (three shapes), about
  12 undefined models.
- **One configuration convention**: `config.<area>.<item>` for the plugin, `viewerSpec.<area>.<item>` for the UI;
  duplicates merged (`history.limit` in three tables, query languages, held bytes, `showAfterMs`); conflicts settled
  (the default query language; 8,192 px vs tiling; the storage default).
- **Undo scope stated once**: the snapshot list's edits, `settings.set`, `session.open`/`clear`; the history budget.
- **Session parts with no owner**: kept and saved back (session.md, composition.md) vs dropped (extensions.md, EC-140,
  EC-160) → kept.
- **Focus not saved** vs EC-186 and the "show surroundings" default → "Keep this view" makes it a component.
- **Gestures**: Shift+click adds or extends; a row click means one thing per row kind, stated in one table.
- **Performance budgets with numbers, lanes and fixtures** (principles): startup, memory, bundle size, hover (lazy
  target and label so the zero-allocation guard can pass), scene derivation, form rendering, session open, preset build;
  budgets not set from the measurement that triggers the fallback.
- **Tests**: a shared `testStructPlugin()` composition, the app's `compose.ts` tested; headless twins not building a
  full plugin each in the quick lane.
- **Bulk data out of the tree**: raw data, per-atom columns and large bundles as hashed assets.
- **Commands as transactions**: a commit command produces a patch (or a checkpointed engine transaction), with a dry
  run for previews; previews and drags as overlays, not engine edits, with a cost bound.
- **Missing edge cases** (UX): alternate locations, no polymer, all NMR models at once, the sequence band at
  mesoscale, offline and slow networks, very large maps, landscape phones, touch selection without modifiers,
  non-atom picks, no graphics context at start.
- **Core tasks shorter** (UX): Color, Show as, Hide on the selection bar and row menus; a Measure tool; mod+S, mod+O;
  a share link; print size and a legend in the image export; a larger preview.
- **Extension places**: the stage pane (A4), a canvas overlay for legends, a tool mode that claims clicks, atom context
  menu rows; one place list; a place's view type and lifecycle stated.
- **A custom UI is easy**: one way to read state, one target shape in the mocks, a reactive model of a structure's
  chains and ligands, default parts mountable alone (the theme picker, the inspector form), typed results.
- **Small**: the engine-wrap decision was missing from sources/author (added); packages.md's stale tension (the
  `@molstar/ui` commands index is DOM-free already); reporting.md cites a URL redaction security.md lacks; "Edits
  applied" lines left in drafts; seven open choices with no gate question, some asked twice.

## C. Proposed order (principles review, adjusted for A1 and A2)

- **Slice 0, a spike (days, no UI)**: the engine wrapped headless, the save/open translation of the data tree to a
  `repr` tree and back (non-JSON params listed), a bare engine's startup and memory measured as the baseline.
- **Slice 1, draw a structure headless first**: the packages and their lint; a DOM-free plugin with
  `testStructPlugin()` and the minimal spec; `CommandManager.run` and concurrency; the error catalog and a command
  conformance suite; the scene model derived per changed node; `attachCanvas` (with the engine change); a minimal viewer
  and a custom-UI story; the app's `compose.ts` with a smoke test; startup, memory and bundle bounds recorded.
- **Slice 2, the viewer's spine**: Target and selection, focus, highlight and labels; the scene panel; history, toasts
  and tasks; the complete params form and the inspector; the preset registry with `auto`; the default spec.
- **Later, its own lane**: the engine off rxjs, after the replaced viewer is deleted.
