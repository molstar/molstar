/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The typed API's probes (plugin › Commands › Typed): checked by `tsc -b` (the package's `files`), never run. Each
// `@ts-expect-error` line must not compile: a probe whose line compiles fails the type check, so a typed path that
// stopped narrowing is caught. Every lane that adds typed commands or API paths adds its probes here.

import { createStructMenu } from '../commands/menu.js';
import type { StructCommand } from '../commands/types.js';
import type { StructPlugin } from '../plugin.js';
import type { LazyStructExtension, StructExtension, StructOverrides } from '../spec.js';

export async function probes(plugin: StructPlugin) {
  // Results are typed by id.
  const undone = await plugin.commands.run('history.undo');
  if (undone.ok) {
    const step: number | undefined = undone.value?.step;
    // @ts-expect-error: `history.undo` returns `{ step }`, nothing else
    undone.value?.label;
    void step;
  }

  // Required args are required; their types are checked; an unknown key is refused.
  // @ts-expect-error: `history.go` needs its `step`
  await plugin.commands.run('history.go');
  // @ts-expect-error: `step` is a number
  await plugin.commands.run('history.go', { step: 'last' });
  // @ts-expect-error: no `stp` in `history.go`'s args
  await plugin.commands.run('history.go', { stp: 1 });
  // A command without required args takes none.
  await plugin.commands.run('history.redo');

  // A dry run's value is the dry run's, not the result's.
  const dry = await plugin.commands.run('history.undo', {}, { dryRun: true });
  if (dry.ok) {
    void dry.value?.added;
    // @ts-expect-error: a dry run answers a `SceneDiff`, not the run's result
    void dry.value?.step;
  }

  // An extension's id runs untyped.
  const ext = await plugin.commands.run('anvil.add-membrane', { any: 'thing' });
  if (ext.ok) void (ext.value as { anything?: unknown })?.anything;

  // `plugin.api` is generated from the table: areas, camel-cased verbs, the same args and results.
  const moved = await plugin.api.history.go({ step: 1 });
  if (moved.ok) void moved.value?.step;
  await plugin.api.history.undo();
  // @ts-expect-error: `api.history.go` needs its args
  await plugin.api.history.go();
  // @ts-expect-error: `step` is a number
  await plugin.api.history.go({ step: '1' });
  // @ts-expect-error: no such area
  void plugin.api.nothing;
  // @ts-expect-error: no such helper in the area
  void plugin.api.history.forget;

  // Origins are Struct*'s.
  await plugin.commands.run('history.undo', {}, { origin: 'link' });
  // @ts-expect-error: not an origin
  await plugin.commands.run('history.undo', {}, { origin: 'somewhere' });

  // The scene's commands (plugin › Scene): their args and results typed.
  // @ts-expect-error: `scene.set-visibility` needs `visible`
  await plugin.commands.run('scene.set-visibility', { node: 'x' });
  // @ts-expect-error: `component.add` needs its target
  await plugin.api.component.add({ label: 'x' });
  await plugin.api.component.add({ target: 'ligand', checkExisting: true });
  // @ts-expect-error: v5's `checkExisting` is a boolean
  await plugin.api.component.add({ target: 'ligand', checkExisting: 'yes' });
  // @ts-expect-error: a model is an index
  await plugin.api.structure.setModel({ structure: 's', model: '1' });
  // @ts-expect-error: a projection is perspective or orthographic
  await plugin.api.camera.setProjection({ projection: 'fisheye' });
  // v5's Reset Axes
  await plugin.api.camera.resetAxes({ durationMs: 0 });
  // @ts-expect-error: reset axes takes no target
  await plugin.api.camera.resetAxes({ target: 'ligand' });
  // @ts-expect-error: `representation.update` needs its path
  await plugin.api.representation.update({ ref: 'r', value: 1 });
  const added = await plugin.api.component.add({ target: 'ligand' });
  if (added.ok) void added.value?.ref;
  const described = await plugin.commands.run('scene.describe');
  if (described.ok) void described.value?.length;
  // The models are typed: the scene's nodes.
  void plugin.models.scene.roots.value[0]?.kind;

  // The looks' commands (plugin › Presets, plugin › Themes): their args and results typed.
  // @ts-expect-error: `structure.apply-preset` needs its preset
  await plugin.api.structure.applyPreset({ mode: 'replace' });
  // @ts-expect-error: a mode is keep-mine, replace or add
  await plugin.api.structure.applyPreset({ preset: 'auto', mode: 'merge' });
  const applied = await plugin.api.structure.applyPreset({ preset: 'auto' });
  if (applied.ok) void applied.value?.nodes.length;
  // @ts-expect-error: a style layer kind is color, transparency, emissive, substance, clipping or wiggle (no size)
  await plugin.api.representation.addLayer({ target: 'ligand', kind: 'size', value: 1 });
  // @ts-expect-error: `representation.color` needs its color
  await plugin.api.representation.color({ target: 'ligand' });
  const colored = await plugin.api.representation.color({ target: 'ligand', color: '#ff8800' });
  if (colored.ok) void colored.value?.ref;
  // the look's menu (plugin › Presets › Menu): quick styles, wiggle, every theme, the scope and the preview
  // @ts-expect-error: a quick style is default, illustrative or stylized
  await plugin.api.structure.applyStyle({ style: 'cartoon' });
  // @ts-expect-error: `camera.spin` takes on or off, not a speed
  await plugin.api.camera.spin({ on: 0.1 });
  // @ts-expect-error: `look.set`'s reset names the look's keys
  await plugin.api.look.set({ values: {}, reset: ['visualQuality'] });
  // @ts-expect-error: a wiggle mode is dynamics, uncertainty or clear
  await plugin.api.representation.wiggle({ mode: 'tumble' });
  await plugin.api.representation.wiggle({ mode: 'uncertainty', scale: 0.5 });
  // the effects (plugin › Effects): a time in 0..1, each strength by its kind, the box's params
  await plugin.api.structure.explode({ t: 0.5 });
  // @ts-expect-error: the time is a number
  await plugin.api.structure.unwind({ t: 'half' });
  await plugin.api.structure.themeStrength({ overpaint: 0.5, wiggle: 0 });
  // @ts-expect-error: no 'size' strength
  await plugin.api.structure.themeStrength({ size: 0.5 });
  await plugin.api.structure.boundingBox({ radius: 0.1, color: '#00ff00' });
  // the state animations (plugin › Canvas › Animation): a name from the four, the axis a principal axis or a vector
  await plugin.api.animation.play({ animation: 'spin', axis: 'b', loop: false, durationMs: 1000 });
  await plugin.api.animation.play({ animation: 'spin', axis: [0, 1, 0], origin: [0, 0, 0] });
  // @ts-expect-error: no animation 'tumble'
  await plugin.api.animation.play({ animation: 'tumble' });
  // @ts-expect-error: a principal axis is a, b or c
  await plugin.api.animation.play({ animation: 'spin', axis: 'd' });
  await plugin.api.animation.stop();
  void plugin.models.animation.playing.value;
  // a step's picture (a PNG data URL) and v5's play on load
  await plugin.api.snapshot.setImage({ key: 'a', image: 'data:image/png;base64,AAAA' });
  // @ts-expect-error: the picture is text
  await plugin.api.snapshot.setImage({ key: 'a', image: 1 });
  // the camera's ease into a step, with v5's easing
  await plugin.api.snapshot.setCameraTransition({ key: 'a', ms: 500, easing: 'cubic-in-out' });
  // @ts-expect-error: an easing is the engine's kind
  await plugin.api.snapshot.setCameraTransition({ key: 'a', ms: 500, easing: 'bouncy' });
  await plugin.api.session.save({ playOnLoad: true });
  // v5's Everything in the sequence band
  await plugin.api.sequence.setEverything({ on: true });
  // @ts-expect-error: on is a boolean
  await plugin.api.sequence.setEverything({ on: 'yes' });
  // the band's kinds: ligands, ions, water, sugars
  await plugin.api.sequence.setKinds({ kinds: ['ligands', 'water'] });
  await plugin.api.sequence.setKinds({ structure: 'x', kinds: [] });
  // @ts-expect-error: a kind is one of the four
  await plugin.api.sequence.setKinds({ kinds: ['proteins'] });
  // @ts-expect-error: kinds are a list
  await plugin.api.sequence.setKinds({ kinds: 'ligands' });
  void plugin.models.sequence.band('x').kinds;
  // v5's AddTrajectory: a model and coordinates of the tree, by ref
  await plugin.api.data.addTrajectory({ model: 'm', coordinates: 'c', label: 'Again' });
  // @ts-expect-error: coordinates are needed
  await plugin.api.data.addTrajectory({ model: 'm' });
  const themes = await plugin.api.look.loadThemes();
  if (themes.ok) void themes.value?.themes.toFixed(0);
  void plugin.models.lookMenu.preview.value?.components[0].types;
  // a representation's legend on the canvas (plugin › Themes › Legends): by ref, shown or toggled
  const legend = await plugin.api.representation.setLegend({ ref: 'r', show: false });
  if (legend.ok) void legend.value?.show.valueOf();
  // @ts-expect-error: `representation.set-legend` names its representation by `ref`
  await plugin.api.representation.setLegend({ target: 'polymer' });
  void plugin.models.lookMenu.hiddenLegends.value.has('r');
  // @ts-expect-error: the plugin holds no menu scope: the menu's values carry the target
  plugin.models.lookMenu.scope.set('@s');
  // @ts-expect-error: `look.set` takes values by the look's names
  await plugin.api.look.set({ values: { visualQuality: 'high' } });
  const look = await plugin.api.look.get();
  if (look.ok) void look.value?.quality;
  // @ts-expect-error: `preset.save-current` needs a title
  await plugin.api.preset.saveCurrent({ target: 'all' });
  // The models are typed: presets, themes, looks.
  void plugin.models.presets.catalog.value[0]?.wrapped;
  void plugin.models.looks.palette.value;
  // Targets, the selection, focus, measurements (plugin › Targets, plugin › Selection).
  const read = plugin.targets.read('A:12-40');
  void read.select;
  // @ts-expect-error: a target's `select` is an address form, not text
  void plugin.targets.normalize({ select: 'ligand' });
  // @ts-expect-error: `selection.set` needs its target
  await plugin.commands.run('selection.set', { op: 'add' });
  // @ts-expect-error: no such selection operation
  await plugin.commands.run('selection.set', { target: 'ligand', op: 'xor' });
  // @ts-expect-error: a picking level is a granularity
  await plugin.api.selection.setGranularity({ level: 'atom' });
  // @ts-expect-error: the click mode is interact or select
  await plugin.api.selection.setMode({ mode: 'pick' });
  // @ts-expect-error: `selection.save-named` needs a name
  await plugin.api.selection.saveNamed({ target: 'ligand' });
  const picked = await plugin.api.selection.set({ target: 'ligand' });
  if (picked.ok) void picked.value?.count;
  void plugin.models.selection.summary.value.count.atoms;
  // A selection of any kind (plugin › Selection › A selection of any kind): a node's part, one level kept per kind.
  await plugin.api.selection.toggle({ part: { node: 'map', cells: [[0, 3], 9], instances: [0] } });
  await plugin.api.selection.set({ part: { node: 'box' }, level: 'whole-shape' });
  // @ts-expect-error: a target and a part at once
  await plugin.api.selection.add({ target: 'ligand', part: { node: 'map' } });
  // @ts-expect-error: a part names its node
  await plugin.api.selection.extend({ part: { cells: [1] } });
  await plugin.api.selection.setGranularity({ kind: 'volume', level: 'whole-volume' });
  // @ts-expect-error: no such kind
  await plugin.api.selection.setGranularity({ kind: 'mesh', level: 'group' });
  void plugin.models.selection.summary.value.others;
  void plugin.models.selection.levels.value.particles;
  // @ts-expect-error: `focus.set` needs its target
  await plugin.api.focus.set({ frame: true });
  // @ts-expect-error: a measurement's point is a target
  await plugin.api.measurement.addDistance({ a: 1 });
  const measured = await plugin.api.measurement.add({ kind: 'angle', targets: ['A:1.CA', 'A:2.CA', 'A:3.CA'] });
  if (measured.ok) void measured.value?.ref;
  // @ts-expect-error: no such measurement kind
  await plugin.api.measurement.add({ kind: 'area' });
  // @ts-expect-error: `measurement.start` needs its kind
  await plugin.api.measurement.start({ from: 'A:1.CA' });
  // @ts-expect-error: `measurement.pick` needs its target
  await plugin.api.measurement.pick({});
  await plugin.api.measurement.tool();
  await plugin.api.measurement.cancel();
  const listed = await plugin.api.measurement.list();
  const first = listed.ok ? listed.value?.[0] : undefined;
  if (first) {
    void (first.value satisfies string | undefined);
    void (first.points[0]?.name satisfies string | undefined);
    await plugin.api.measurement.setOptions({ ref: first.ref, values: { customText: 'Salt bridge', textSize: 1 } });
  }
  await plugin.api.measurement.setOptions({ values: { distanceUnitLabel: 'nm' } });
  // @ts-expect-error: a measurement's own options are its kind's, not the manager's
  await plugin.api.measurement.setOptions({ ref: 'm', values: { distanceUnitLabel: 'nm' } });
  void plugin.models.measureTool.value?.picks.length;
  await plugin.api.representation.color({ target: 'ligand', color: 'red', types: ['ball-and-stick'] });
  // @ts-expect-error: a layer's types are a list of type names
  await plugin.api.representation.addLayer({ target: 'ligand', kind: 'transparency', value: 0.5, types: 'cartoon' });
  await plugin.api.representation.set({ target: 'ligand', type: 'ball-and-stick', label: 'Ligand' });
  await plugin.api.representation.set({ target: 'ligand', type: 'spacefill', replace: true });
  // @ts-expect-error: the component's label is text
  await plugin.api.representation.set({ target: 'ligand', type: 'spacefill', label: 1 });
  // Tools (plugin › Tools › Tool mode): the one on claims the canvas's clicks.
  await plugin.api.tool.set({ tool: 'measure', args: { kind: 'angle' } });
  // none named: the last tool with its last args (the M key)
  await plugin.api.tool.set({});
  // @ts-expect-error: a tool is named by its id
  await plugin.api.tool.set({ tool: 1 });
  // @ts-expect-error: `tool.pick` needs its target
  await plugin.api.tool.pick({});
  await plugin.api.tool.clear();
  await plugin.api.tool.escape();
  void plugin.models.tool.value?.hint;
  await plugin.api.representation.hide({ target: 'selection' });
  // @ts-expect-error: `representation.show` needs its target
  await plugin.api.representation.show({});
  // @ts-expect-error: a target is a target, not a number
  await plugin.api.representation.hide({ target: 3 });
  const under = await plugin.api.scene.pick({ point: [10, 20], granularity: 'element' });
  if (under.ok) void under.value?.label;
  // @ts-expect-error: a point is two numbers
  await plugin.api.scene.pick({ point: [10] });
  // @ts-expect-error: no such picking level
  await plugin.api.scene.pick({ point: [10, 20], granularity: 'atom' });
  // a node's own params for a view's form (`scene.read-node`); the picked row is the view's
  const nodeParams = await plugin.api.scene.readNode({ node: 'ref' });
  if (nodeParams.ok) void nodeParams.value?.definition;
  // @ts-expect-error: `scene.read-node` needs its node
  await plugin.api.scene.readNode({});
  // @ts-expect-error: a node is a ref
  await plugin.api.scene.readNode({ node: 3 });
  // @ts-expect-error: the picked row is no plugin model
  void plugin.models.inspected;
  const front = await plugin.api.camera.saveView({ name: 'Front' });
  if (front.ok && front.value) await plugin.api.camera.set({ camera: front.value.camera });
  // @ts-expect-error: `camera.save-view` needs a name
  await plugin.api.camera.saveView({ view: 'main' });
  void plugin.models.savedViews.value[0]?.camera.position;
  await plugin.api.sequence.setChains({ chains: ['A', 'B'], apart: true });
  // @ts-expect-error: chains are ids or 'all'
  await plugin.api.sequence.setChains({ chains: 'polymers' });
  // @ts-expect-error: no such style
  await plugin.api.sequence.setStyle({ style: 'hidden' });
  // @ts-expect-error: `sequence.add-track` needs its track
  await plugin.api.sequence.addTrack({ structure: 'x' });
  await plugin.api.sequence.setTracks({ tracks: ['ruler', 'letters'] });
  // @ts-expect-error: `sequence.set-tracks` takes a list of tracks
  await plugin.api.sequence.setTracks({ tracks: 'ruler' });
  await plugin.api.sequence.setColors({ theme: 'hydrophobicity' });
  await plugin.api.sequence.setLegend({ visible: false });
  await plugin.api.sequence.setLens({ positions: 'auto', place: 'under' });
  // @ts-expect-error: a lens's place is the pointer or under the tracks
  await plugin.api.sequence.setLens({ place: 'left' });
  void plugin.models.sequence.lens.value.positions;
  await plugin.api.sequence.follow({ on: true });
  void plugin.models.sequence.band('x').tracks;
  const kept = await plugin.api.focus.keep();
  if (kept.ok) void kept.value?.ref;
  void plugin.models.focus.history.value.length;
  const entries = await plugin.api.focus.entries();
  if (entries.ok) void entries.value?.[0]?.entries[0]?.target.select;
  await plugin.api.focus.set({ target: 'ligand', add: true });
  // Escape's last rung takes no args; it answers nothing
  const escaped = await plugin.api.focus.escape();
  // @ts-expect-error: `focus.escape` has no value
  if (escaped.ok) void escaped.value.ref;

  // A group's scope runs typed too.
  await plugin.commands.group('Two', async ({ run }) => {
    // @ts-expect-error: `history.go` needs its `step` inside a group too
    await run('history.go');
    return 1;
  });

  // The session and the story (plugin › Session): their args and results typed.
  const saved = await plugin.commands.run('session.save', { form: 'archive' });
  if (saved.ok) void saved.value?.bytes.byteLength;
  // @ts-expect-error: a form is an archive or a tree
  await plugin.api.session.save({ form: 'zip' });
  // @ts-expect-error: no such level
  await plugin.api.session.save({ include: ['everything'] });
  const opened = await plugin.api.session.open({ data: '{}' });
  if (opened.ok) void opened.value?.placeholders;
  // @ts-expect-error: a file is a name and its bytes
  await plugin.api.session.open({ file: 'a.molsx' });
  // @ts-expect-error: `snapshot.apply` needs its key
  await plugin.commands.run('snapshot.apply');
  // @ts-expect-error: a step moves to an index
  await plugin.api.snapshot.move({ key: 'a', to: 'first' });
  const step = await plugin.api.snapshot.add({ title: 'Site', include: ['data', 'camera'] });
  if (step.ok) void step.value?.key.length;
  // @ts-expect-error: `snapshot.set-key` needs `to`
  await plugin.api.snapshot.setKey({ key: 'a' });
  void plugin.models.snapshots.steps.value[0]?.include;
  // A transition plays from a time (ms); its time, length and loop are read only.
  await plugin.commands.run('snapshot.play-transition', { from: 1200 });
  // @ts-expect-error: `from` is a number of ms
  await plugin.commands.run('snapshot.play-transition', { from: 'middle' });
  const t: number = plugin.models.snapshots.transitionTime.value + plugin.models.snapshots.transitionDuration.value;
  void t;
  // @ts-expect-error: the loop is the story's, read only
  plugin.models.snapshots.transitionLoop.set(true);
  // Audio (plugin › Models › Audio): one player, its model's state a closed set.
  await plugin.api.audio.play({ src: 'narration.mp3' });
  // @ts-expect-error: `audio.play` needs its src
  await plugin.commands.run('audio.play', {});
  await plugin.api.audio.toggle({});
  // @ts-expect-error: a src is a location
  await plugin.api.audio.toggle({ src: 1 });
  await plugin.api.audio.seek({ time: 1.5 });
  await plugin.api.audio.close();
  const audioState: 'idle' | 'loading' | 'playing' | 'paused' | 'failed' = plugin.models.audio.state.value;
  void audioState;
  void (plugin.models.audio.time.value + plugin.models.audio.duration.value);
  await plugin.behaviors.setEnabled('audio.behavior.stop-on-step', true);
  // Settings reaches every behavior generically: its category, its params' definitions, on/off
  void plugin.behaviors.list()[0]?.category.length;
  void plugin.behaviors.params('focus.behavior.surroundings');
  const defs = await plugin.api.behavior.params({ id: 'focus.behavior.surroundings' });
  if (defs.ok) void defs.value;
  await plugin.behaviors.setEnabled('focus.behavior.surroundings', false);
  plugin.events.snapshot.subscribe((e) => void e.key.length);
  // @ts-expect-error: a step shown is `applied`
  plugin.on('snapshot', (e) => e.kind === 'removed');
  void plugin.models.session.placeholders.value.length;

  // Behaviors are typed by id: their params, and only the ids the table has (plugin › Behaviors).
  await plugin.behaviors.update('scene.behavior.properties-on-load', { properties: ['p'] });
  // @ts-expect-error: `properties` is a list of ids
  await plugin.behaviors.update('scene.behavior.properties-on-load', { properties: 1 });
  // @ts-expect-error: no behavior 'scene.behavior.properties-on-laod'
  await plugin.behaviors.setEnabled('scene.behavior.properties-on-laod', true);
  void plugin.models.behaviors.value[0]?.state;

  // A structure's custom properties (v5's Source panel): a read, its rows typed.
  const props = await plugin.commands.run('structure.list-properties', { structure: 'ref' });
  if (props.ok) void props.value?.[0]?.issue?.message;
  await plugin.commands.run('structure.compute-properties', {
    structure: 'ref',
    properties: ['p'],
    params: { p: { level: 2 } },
  });
  const rebuilt = await plugin.commands.run('structure.apply-hierarchy', { structure: 'ref', preset: 'all-models' });
  if (rebuilt.ok) void rebuilt.value?.structures[0];
  // @ts-expect-error: `structure.apply-hierarchy` needs its preset
  await plugin.commands.run('structure.apply-hierarchy', { structure: 'ref' });
  // @ts-expect-error: `structure.list-properties` needs its structure
  await plugin.commands.run('structure.list-properties', {});

  // Loads (plugin › Loading): typed args, one result shape, exactly one source (EC-244).
  const loaded = await plugin.api.data.loadEntry({ ids: '1cbs', preset: 'auto' });
  if (loaded.ok) void loaded.value?.structures[0];
  // @ts-expect-error: a load's result has no `nodes`
  if (loaded.ok) void loaded.value?.nodes;
  // @ts-expect-error: `data.load-entry` needs its ids
  await plugin.commands.run('data.load-entry', { source: 'pdb' });
  // v5's params (plugin › Loading › Params): the server's variant or encoding, `asTrajectory`, the structure type
  await plugin.api.data.loadEntry({ ids: '1tqn', provider: 'pdbe', variant: 'archival', asTrajectory: true });
  await plugin.api.data.loadEntry({ ids: '8zzc', source: 'pdb-ihm', encoding: 'cif', type: { name: 'model' } });
  // @ts-expect-error: a structure type is one of v5's
  await plugin.api.data.loadEntry({ ids: '1tqn', type: { name: 'crystal' } });
  // @ts-expect-error: `asTrajectory` is a boolean
  await plugin.api.data.loadEntry({ ids: '1tqn', asTrajectory: 'yes' });
  await plugin.api.data.loadTrajectory({ model: { url: 'a.bcif', binary: true }, coordinates: { url: 'a.dcd' } });
  // @ts-expect-error: a file's binary is its own
  await plugin.api.data.loadTrajectory({ model: { file: new File([], 'a'), binary: true }, coordinates: { url: 'a' } });
  // @ts-expect-error: `data.load-url` takes a URL, not data
  await plugin.api.data.loadUrl({ data: 'data_1CBS' });
  // @ts-expect-error: `data.load-data` needs its format
  await plugin.api.data.loadData({ data: 'data_1CBS' });
  // @ts-expect-error: `data.download` takes a URL, not data
  await plugin.api.data.download({ data: 'data_1CBS' });
  // @ts-expect-error: `decompress` is auto or none
  await plugin.api.data.download({ url: 'a.cif', decompress: 'gzip' });
  const downloaded = await plugin.api.data.download({ url: 'a.cif', asResponse: false, isBinary: true });
  if (downloaded.ok) void downloaded.value?.ref;
  // @ts-expect-error: `models` is frames or structures
  await plugin.api.data.loadFiles({ files: [], models: 'all' });
  const dispatched = await plugin.api.data.loadFiles({ files: [{ name: 'a.cif', bytes: new Uint8Array() }] });
  if (dispatched.ok) void dispatched.value?.opened[0]?.as;
  await plugin.api.data.loadTrajectory({ model: { url: 'a.pdb' }, coordinates: { file: new File([], 'a.dcd') } });
  await plugin.api.data.loadTrajectory({
    model: { url: 'a.pdb' },
    // @ts-expect-error: one source: a URL or a file, never both
    coordinates: { url: 'a.dcd', file: new File([], 'a.dcd') },
  });
  // @ts-expect-error: a trajectory needs its coordinates
  await plugin.api.data.loadTrajectory({ model: { url: 'a.pdb' } });
  void plugin.models.formats.value[0]?.state;
  void plugin.models.loadActions.value[0]?.command;
  // Frames: viewing commands, typed.
  const frame = await plugin.api.trajectory.get();
  if (frame.ok) void frame.value?.frames;
  // @ts-expect-error: `trajectory.set-frame` needs its frame
  await plugin.api.trajectory.setFrame({ structure: 'x' });
  // @ts-expect-error: a playback mode is loop, palindrome or once
  await plugin.api.trajectory.setOptions({ mode: 'bounce' });
  await plugin.api.trajectory.setOptions({ direction: 'backward', timing: 'computed', targetFps: 60 });
  // @ts-expect-error: v5's timings are fixed, computed or sequential
  await plugin.api.trajectory.setOptions({ timing: 'fast' });
  // The `loaded` behaviors' params.
  await plugin.behaviors.update('camera.behavior.frame-on-load', { when: 'every-load' });
  // @ts-expect-error: frame-on-load's `when` is first-load or every-load
  await plugin.behaviors.update('camera.behavior.frame-on-load', { when: 'never' });

  // The engine is never on the public type.
  // @ts-expect-error: the engine is private
  void plugin.engine;
}

// A command declares its effect.
// @ts-expect-error: `effect` is required
export const noEffect: StructCommand = { id: 'x.y', title: 'Y', category: 'X', run: async () => ({}) };

// A command's typed args reach its `run`.
export const typed: StructCommand<{ step: number }, { step: number }> = {
  id: 'x.z',
  title: 'Z',
  category: 'X',
  effect: 'commit',
  // @ts-expect-error: `step` is a number, not a string
  run: async ({ step }: { step: string }) => ({ data: { step: Number(step) } }),
};

// Overrides are a closed set: the behaviors' ids (typed params), the built-in features', the commands' (B-2).
export const overrides: StructOverrides = {
  'scene.behavior.properties-on-load': { enabled: true, params: { properties: ['p'] } },
  'focus.behavior.on-switch': null,
  focus: { title: 'Focus' },
  'focus.command.focus.keep': null,
};
export const unknownOverride: StructOverrides = {
  // @ts-expect-error: an unknown id does not compile
  'scene.behavior.properties-on-laod': null,
};
export const wrongParam: StructOverrides = {
  // @ts-expect-error: a behavior's params are typed
  'scene.behavior.properties-on-load': { params: { properties: 'p' } },
};

// The canvas, the camera and the image path (plugin › Canvas).
export async function canvasProbes(plugin: StructPlugin) {
  await plugin.commands.run('canvas.set', { look: { background: { color: '#101418' }, outline: { on: true } } });
  // @ts-expect-error: `canvas.set` needs its look
  await plugin.commands.run('canvas.set', { view: 'main' });
  // @ts-expect-error: a look's item is typed (a boolean)
  await plugin.api.canvas.set({ look: { outline: { on: 'yes' } } });
  // @ts-expect-error: no such section in the look
  await plugin.api.canvas.set({ look: { backdrop: { color: 1 } } });
  await plugin.api.canvas.setShownBackground({ color: null });
  await plugin.api.canvas.setShownLook({ background: '#17191d', effects: { illumination: true, shadow: null } });
  // @ts-expect-error: no such effect
  await plugin.api.canvas.setShownLook({ effects: { sparkle: true } });

  // The Export view's files (`export-files`): a models file's bytes, the upload's URL.
  const cif = await plugin.commands.run('export.models', { format: 'bcif', selection: true });
  if (cif.ok) void (cif.value?.bytes satisfies Uint8Array | undefined);
  // @ts-expect-error: mmCIF or BinaryCIF only
  await plugin.commands.run('export.models', { format: 'pdb' });
  const up = await plugin.commands.run('session.upload', { name: 'A view' });
  if (up.ok) void (up.value?.url satisfies string | undefined);

  // A dry run of `export.image` answers its plan, not a `SceneDiff`.
  const plan = await plugin.commands.run('export.image', { size: '8k' }, { dryRun: true });
  if (plan.ok) {
    const tiles: number | undefined = plan.value?.tiles;
    void tiles;
    // @ts-expect-error: an export's dry run is no `SceneDiff`
    void plan.value?.added;
  }
  // @ts-expect-error: `export.image` needs its size
  await plugin.commands.run('export.image', {});
  // @ts-expect-error: no such size
  await plugin.commands.run('export.image', { size: '16k' });
  // @ts-expect-error: a print size's unit is px, mm or in
  await plugin.api.export.image({ size: { width: 10, height: 10, unit: 'cm' } });

  // A view's camera, look and images.
  const view = plugin.views.value[0];
  const png = await view?.image({ size: { width: 10000, height: 6000 }, crop: 'auto', transparent: true });
  void png;
  void view?.camera.value.fov;
  void view?.canvas.value.background.color;
  // @ts-expect-error: a format is png, jpeg, webp or rgba
  await view?.image({ format: 'gif' });
  // @ts-expect-error: the camera's easing is the config's, not an arg
  await plugin.commands.run('camera.frame', { easing: 'linear' });
}

// `plugin.events` and `plugin.on` are typed by kind and read-only; the bindings and the hover commands are typed.
export async function eventProbes(plugin: StructPlugin) {
  plugin.events.hover.subscribe((e) => void e.target?.structures);
  plugin.on('click', (e) => void (e.count === 2 && e.command), { surface: 'canvas', modifiers: { shift: true } });
  // @ts-expect-error: no event kind 'hovr'
  plugin.on('hovr', () => {});
  // @ts-expect-error: a click event has no `phase` (a drag's)
  plugin.on('click', (e) => void e.phase);
  // @ts-expect-error: the filter's surface is a string
  plugin.on('hover', () => {}, { surface: 1 });
  // @ts-expect-error: a stream is read-only: no `next`
  plugin.events.click.next(undefined as never);
  // @ts-expect-error: `plugin.events` is read-only
  plugin.events.hover = plugin.events.click;
  void plugin.events.ext.anvil.done.subscribe(() => {});

  await plugin.behaviors.update('core.behavior.pointer-bindings', { table: { 'canvas.click@select': null } });
  // @ts-expect-error: a binding is a command id or null
  await plugin.behaviors.update('core.behavior.pointer-bindings', { table: { 'canvas.click': 1 } });

  await plugin.commands.run('hover.set', { target: null, surface: 'sequence' });
  // @ts-expect-error: `hover.set` needs its target (or null)
  await plugin.commands.run('hover.set', { surface: 'sequence' });
  // @ts-expect-error: a mark's tone is primary or secondary
  await plugin.commands.run('highlight.mark', { owner: 'pae', target: 'A:1', tone: 'tertiary' });
  // @ts-expect-error: a mark's name is text
  await plugin.commands.run('highlight.mark', { owner: 'pae', target: 'A:1', name: 5 });
  // @ts-expect-error: `highlight.set` names its channel
  await plugin.commands.run('highlight.set', { target: 'A:1' });

  const h = plugin.models.hover.current.value;
  void h?.lines[0]?.format;
  // @ts-expect-error: the hover state is read-only
  if (h) h.label = '';

  // Volumes: a load's sources and level, the representations' types, streaming's views.
  await plugin.api.data.loadVolume({ source: 'pdb-xray', id: '1tqn', type: 'fofc' });
  await plugin.api.data.loadVolume({ source: 'emd-ds', id: 'emd-8004', provider: 'rcsb', detail: 4 });
  // @ts-expect-error: the detail is a number
  await plugin.api.data.loadVolume({ source: 'xray', id: '1tqn', detail: 'high' });
  const vol = await plugin.api.data.loadVolume({ source: 'xray', id: '1cbs', isoLevel: { value: 1.5, unit: 'sigma' } });
  if (vol.ok) void vol.value?.made;
  // @ts-expect-error: an iso level is in sigma or absolute
  await plugin.api.data.loadVolume({ url: 'a.ccp4', isoLevel: { value: 1, unit: 'rms' } });
  const added = await plugin.api.volume.addRepresentation({ volume: 'v', type: 'slice' });
  if (added.ok) void added.value?.ref;
  // @ts-expect-error: no volume representation 'cartoon'
  await plugin.api.volume.addRepresentation({ volume: 'v', type: 'cartoon' });
  // @ts-expect-error: `volume.set-isovalue` needs its unit
  await plugin.api.volume.setIsovalue({ ref: 'v', value: 1 });
  // @ts-expect-error: a streaming view is auto, selection, camera-target or cell
  await plugin.api.volume.setStreaming({ structure: 's', view: 'everywhere' });
  // @ts-expect-error: Boxify takes the structure
  await plugin.api.volume.boxifyStreaming({ volume: 'v' });
  void plugin.models.volumes.value[0]?.stats.sigma;
  void plugin.models.volumes.value[0]?.levels[0]?.level?.sigma;
  await plugin.api.volume.setRepresentation({ ref: 'r', path: 'type.params.alpha', value: 0.5 });
  // @ts-expect-error: a path is text
  await plugin.api.volume.setRepresentation({ ref: 'r', path: 1, value: 0.5 });
  await plugin.api.volume.setStreaming({
    structure: 's',
    channels: { em: { on: true, color: 0xff0000, wireframe: true } },
  });
  // @ts-expect-error: a channel's color is a number
  await plugin.api.volume.setStreaming({ structure: 's', channels: { em: { on: true, color: 'red' } } });
  const streaming = await plugin.api.volume.getStreaming({ structure: 's' });
  if (streaming.ok) void streaming.value?.channels[0]?.level;
  // Particles: the representations' types, frames, the list's facts.
  // @ts-expect-error: no particle representation 'isosurface'
  await plugin.api.particles.addRepresentation({ list: 'l', type: 'isosurface' });
  // @ts-expect-error: `particles.set-frame` needs its frame
  await plugin.api.particles.setFrame({ ref: 'l' });
  const lists = await plugin.api.particles.list();
  if (lists.ok) void lists.value?.[0]?.frames;
  void plugin.models.particles.value[0]?.frames?.playing;
  // The tiles behavior, by its id.
  await plugin.behaviors.setEnabled('particles.behavior.tiles-follow-camera', false);
  // @ts-expect-error: `particles.focus` takes one particle's index, not a list's ref
  await plugin.api.particles.focus({ ref: 'l', particle: 'p1' });
  // Targets: by id or name, from a PDB entry, a URL or a file, or back to the format's own.
  await plugin.api.particles.setTargets({
    ref: 'l',
    targets: [
      { target: 0, source: { pdb: '4V4Q' } },
      { target: 'ribosome', source: { file: { name: 'r.pdb', bytes: new Uint8Array() } } },
      { target: 2, source: null },
    ],
  });
  // @ts-expect-error: a target's source is a PDB id, a URL or a file, never a bare string
  await plugin.api.particles.setTargets({ ref: 'l', targets: [{ target: 0, source: '4V4Q' }] });
  void plugin.models.particles.value[0]?.targets[0]?.source.kind;
  void plugin.models.particles.value[0]?.representationInfo[0]?.colorTheme.label;
  const forms = await plugin.api.particles.readList({ ref: 'l' });
  if (forms.ok) void forms.value?.playback.secondsPerPass;
  // one param by its path (an inspector's form)
  await plugin.api.particles.setRepresentation({ ref: 'r', path: 'type.params.alpha', value: 0.5 });

  // A generated id runs untyped (plugin › Commands › Generated): any args, an `unknown` value.
  const chain = await plugin.commands.run('selection.set.chain.A', { anything: true });
  // @ts-expect-error: a generated command's value is unknown, never a typed result
  if (chain.ok) void chain.value.count;
  // A typed id beside it stays typed.
  // @ts-expect-error: `selection.set` needs its target
  await plugin.commands.run('selection.set', {});

  // The menu's forms keep their type (plugin › Commands › Menu).
  const menu = createStructMenu<{ render(): void }>(plugin, { forms: { 'selection.set': { render() {} } } });
  menu.formOf('selection.set')?.render();
  // @ts-expect-error: a form is the type the host gave
  createStructMenu<{ render(): void }>(plugin, { forms: { 'selection.set': 'a view' } });
  // @ts-expect-error: `groupMin` is a number
  createStructMenu(plugin, { groupMin: 'three' });

  // The keys (plugin › Keys): the table by command id, a key, a list or null.
  await plugin.behaviors.update('core.behavior.keys', {
    table: { 'camera.reset': ['r', 'shift+r'], 'help.show': null },
  });
  // @ts-expect-error: a key is text, a list of texts or null
  await plugin.behaviors.update('core.behavior.keys', { table: { 'camera.reset': 1 } });
  const runs: string | undefined = plugin.models.keys.commandFor('mod+z', 'global');
  void runs;
  // @ts-expect-error: the keymap is read-only
  plugin.models.keys.keymap.value.bindings.push({ command: 'x', keys: [], scope: 'global', layer: 'table' });

  // Tasks (plugin › Reporting › Tasks): `runTask` resolves with the work's value.
  const n: number = await plugin.runTask('Count', async (ctx) => {
    ctx.progress('indeterminate');
    return 1;
  });
  void n;
  // @ts-expect-error: the value is the work's (a number), not a string
  const text: string = await plugin.runTask('Count', async () => 1);
  void text;
  // @ts-expect-error: progress is { current, max } or 'indeterminate'
  await plugin.runTask('Bad', async (ctx) => ctx.progress({ done: 1 }));
  // @ts-expect-error: the tasks are read-only: no `set`
  plugin.models.tasks.byId.set('x', undefined);
  // @ts-expect-error: the runner's writer is not on the model
  plugin.models.tasks.begin;
  // @ts-expect-error: nor the engine's
  plugin.models.tasks.engine([]);

  // Extensions (plugin › Extensions): the hook sees the engine, the registrar and the models; a stub declares its
  // session kinds and v5 ids as strings; a mount resolves with its removal; the list is read-only.
  const ext: StructExtension = {
    id: 'probe-ext',
    title: 'Probe',
    engineHook({ engine, registrar, models }) {
      void engine.dataFormats;
      void models.history;
      registrar.add(() => {});
      // @ts-expect-error: the registrar takes registry entries, not strings
      registrar.registryEntry('formats');
      return () => {};
    },
    models(ctx) {
      // @ts-expect-error: an extension's own context has no engine (its hook has)
      void ctx.engine;
      return {};
    },
  };
  const stub: LazyStructExtension = {
    id: 'probe-lazy',
    title: 'Probe',
    stub: { session: { kinds: ['probe-lazy:node'], v5: ['probe-lazy.v5'] } },
    load: async () => ext,
  };
  // @ts-expect-error: a stub's session kinds are their names, not kinds with params
  const badStub: LazyStructExtension = { ...stub, stub: { session: { kinds: [{ kind: 'x' }] } } };
  void badStub;
  const remove: () => Promise<void> = await plugin.extensions.mount(stub);
  await remove();
  const loaded = await plugin.extensions.load('probe-lazy');
  // @ts-expect-error: a failed load has its code and message; a loaded one none
  if (loaded.ok) void loaded.message;
  // @ts-expect-error: the list is read-only
  plugin.extensions.list.set([]);

  // the sequence feature (plugin › Sequence)
  const svs = await plugin.commands.run('data.load-svs', { data: '{}' });
  if (svs.ok) void svs.value?.structures;
  // @ts-expect-error: exactly one source: not a URL and data
  await plugin.commands.run('data.load-svs', { url: 'a.svsj', data: '{}' });
  // @ts-expect-error: no `spec` source
  await plugin.commands.run('data.load-svs', { spec: {} });
  await plugin.commands.run('sequence.show', { structure: null });
  // @ts-expect-error: `sequence.show` names its structure (or null)
  await plugin.commands.run('sequence.show', {});
  // @ts-expect-error: a structure is a ref
  await plugin.commands.run('sequence.show', { structure: 1 });
  await plugin.behaviors.update('sequence.behavior.follow', { focus: false });
  // @ts-expect-error: `focus` is a boolean
  await plugin.behaviors.update('sequence.behavior.follow', { focus: 'yes' });
  const shown: string | undefined = plugin.models.sequence.structure.value;
  void shown;
  // @ts-expect-error: the model is read-only: no `set`
  plugin.models.sequence.structure.set('x');
  // @ts-expect-error: the source is a structure, a SeqViewSpec or none
  const wrong: 'mvs' | undefined = plugin.models.sequence.source.value;
  void wrong;
  // the tools (plugin › Tools): shapes, clipping
  // @ts-expect-error: `shape.transform` needs its matrix
  await plugin.api.shape.transform({ ref: 'a' });
  // @ts-expect-error: a matrix is a Mat4, not text
  await plugin.api.shape.transform({ ref: 'a', matrix: 'identity' });
  // @ts-expect-error: `shape.set-visibility` needs `visible`
  await plugin.api.shape.setVisibility({ ref: 'a' });
  const cut = await plugin.api.clipping.add({ target: 'ligand', params: { shape: 'sphere', size: 8 } });
  if (cut.ok) void cut.value?.ref.length;
  // @ts-expect-error: a cut's shape is one of the engine's
  await plugin.api.clipping.add({ params: { shape: 'torus' } });
  await plugin.api.clipping.add({ target: 'ligand', place: 'around', keepWhole: true });
  // @ts-expect-error: a kept part's place is a slab or around
  await plugin.api.clipping.add({ place: 'wedge' });
  // @ts-expect-error: `clipping.update` names its cut
  await plugin.api.clipping.update({ params: { invert: true } });
  // @ts-expect-error: `clipping.keep-whole` says on or off
  await plugin.api.clipping.keepWhole({ ref: 'clip-a' });
  const cuts = await plugin.api.clipping.list();
  if (cuts.ok) void cuts.value?.[0].representations;
  await plugin.api.clipping.update({ ref: 'clip-a', params: { normal: [0, 0, 1], twist: 10, scale: [4, 6, 8] } });
  // @ts-expect-error: `clipping.apply` says on or off
  await plugin.api.clipping.apply({ ref: 'clip-a', representations: ['r'] });
  const set = await plugin.api.clipping.settings({ variant: 'instance', ghost: true });
  if (set.ok) void set.value?.ghostOpacity.toFixed();
  // @ts-expect-error: the variant is pixel or instance
  await plugin.api.clipping.settings({ variant: 'voxel' });
  void plugin.models.clipping.fadeNormal.value;
  const can = await plugin.api.clipping.representations({ target: 'ligand' });
  if (can.ok) void can.value?.[0].type.length;
  await plugin.api.clipping.showCut({ ref: 'clip-a', on: true, options: { wallOpacity: 0.3 } });
  // @ts-expect-error: a drawing's option is the clip volumes shape's
  await plugin.api.clipping.showCut({ ref: 'clip-a', on: true, options: { glow: 1 } });
  // @ts-expect-error: `move.start` names its node
  await plugin.api.move.start();
  const handles = plugin.models.move.active.value;
  if (handles) void handles.transform.length;
  // @ts-expect-error: the model is read-only: no `set` on its state
  plugin.models.move.active.set(undefined);
  await plugin.api.move.set({ ref: 's', position: [1, 2, 3], rotation: { axis: [0, 0, 1], angle: 90 } });
  await plugin.api.move.nudge({ ref: 's', by: [1, 0, 0], turn: { axis: [0, 1, 0], angle: 15 } });
  const placed = await plugin.api.move.pose({ ref: 's' });
  if (placed.ok) void placed.value?.rotation.angle.toFixed(1);
  // @ts-expect-error: `move.set` names its node
  await plugin.api.move.set({ position: [0, 0, 0] });
  // superposition (plugin › Tools › Superposition)
  const sup = await plugin.api.superposition.byChains({ reference: 'a', targets: { b: 'ligand' } });
  if (sup.ok) void sup.value?.results[0].rmsd.toFixed(2);
  if (sup.ok) void [sup.value?.results[0].pruned?.paired, sup.value?.results[0].chains?.own];
  await plugin.api.superposition.byChains({ fit: 'pruned' });
  // @ts-expect-error: `fit` is `all` or `pruned`
  await plugin.api.superposition.byChains({ fit: 'best' });
  // @ts-expect-error: `traceOnly` is a boolean
  await plugin.api.superposition.byTmAlign({ traceOnly: 'yes' });
  await plugin.api.superposition.byAtoms({
    reference: 'a',
    atoms: { a: ['A:1.CA', 'A:2.CA'], b: ['A:5.CA', 'A:6.CA'] },
  });
  // @ts-expect-error: `atoms` are each structure's list of targets, not one target
  await plugin.api.superposition.byAtoms({ atoms: { a: 'A:1.CA' } });
  const fit = await plugin.api.superposition.measure({ by: 'tm-align', reference: 'a', structures: ['b'] });
  if (fit.ok) void fit.value?.results[0].matrix[12].toFixed(1);
  // @ts-expect-error: there is no such method
  await plugin.api.superposition.measure({ by: 'cealign' });
  const listed = await plugin.api.superposition.list();
  if (listed.ok) void listed.value?.[0].rmsd;
  // the state tree (plugin › Tools › State tree)
  // @ts-expect-error: `state.update` needs its params
  await plugin.api.state.update({ ref: 'a' });
  // @ts-expect-error: `force` is a boolean
  await plugin.api.state.update({ ref: 'a', params: {}, force: 1 });
  const node = await plugin.api.state.apply({ parent: 'root', transformer: 'ms-plugin.group' });
  if (node.ok) void node.value?.ref.length;
  // @ts-expect-error: `state.set-visibility` takes a selector, not a ref list
  await plugin.api.state.setVisibility({ selector: ['a'], visible: true });
  void plugin.models.stateTree.select('structure > representation:hidden')[0]?.depth;
  // @ts-expect-error: the model is read-only: no `nodes` to assign
  plugin.models.stateTree.nodes = [];
  // @ts-expect-error: `state.set-collapsed` needs whether it folds
  await plugin.api.state.setCollapsed({ ref: 'a' });
  const under = await plugin.api.state.applicable({ parent: 'root' });
  if (under.ok) void under.value?.actions[0]?.name.length;
  const form = await plugin.api.state.readParams({ ref: 'a', action: 'Download Structure' });
  if (form.ok) void form.value?.definition;
  // @ts-expect-error: a transformer is named by its id, a text
  await plugin.api.state.readParams({ ref: 'a', transformer: 1 });
}
