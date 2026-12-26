/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What commands are given, by example (plugin › Reporting › Describing), for `describe({ can })`: what an argument may be
// where its param says only "a value". An argument with nothing here fails a test (`_test/examples.test.ts`). The whole
// runs are `runs.ts`'s.

/** What an argument of a format may be, a line. */
export const FormatWords: Readonly<Record<string, string>> = {
  target:
    "target: 'ligand', 'A:45-60', { chain: 'A', residue: 45 }, a word of `places` or a list of those; in one structure of several '1CBS: ligand' or '#1: ligand' (a name that two have is both), in two ['1CBS: A:45', '1CRN: A:10']",
  structure:
    "structure: its name in any case, '1CBS' (one that two have is refused), its number, '#1', or its ref: `scene.describe` prints all three, a load answers the ref in `value.made`",
  node: "node: a ref, in brackets in `scene.describe`'s text and in the `value` of what added it; a structure also by '1CBS' or '#1'",
};

const Color = "'red', '#ff0000' or 0xff0000";
const Transform = '16 numbers, a column after another: [1,0,0,0, 0,1,0,0, 0,0,1,0, 10,0,0,1] moves it 10 Å along x';
const ReprParams =
  "the representation's own, by name: { alpha: 0.5 } is half opaque; `scene.read-node` { node } has those of one that is there";
const FileWords = "a File, or { name: 'x.cif', bytes: a Uint8Array }";
const Theirs = "{ '1CBS': { chain: 'A' }, '#2': { chain: 'B' } }, what of each";
const Read = 'what reads the format takes; mostly none';
const Preset = "'default', or { id: 'default', params: { … } }";

/** What is added to `target`, where a text is read as PyMOL's. */
export const PyMOLWords = "; and in PyMOL's words 'not chain A', 'byres (ligand around 5)', 'resi 45-60 and name CA'";

/** What an argument that takes any value may be, by its command and name, else by its name. */
export const ValueWords: Readonly<Record<string, string>> = {
  color: Color,
  matrix: Transform,
  structures: "['1CBS', '#2'], as `structure` names one; left out: every one",
  targets: Theirs,
  atoms: "{ '1CBS': ['A:10.CA', 'A:11.CA'], '1CRN': ['A:1.CA', 'A:2.CA'] }, as many of each, in pairs",
  file: FileWords,
  files: `[${FileWords}]`,
  data: 'the text of a file, or a Uint8Array',
  include: "some of ['data', 'scene', 'behaviors', 'ui']",
  part: 'what a click on a volume, a shape or a particle told: { node, kind, level }',
  types: "['cartoon'], only on these representations",
  preset: Preset,
  'behavior.register.behavior': '{ id, label, params: {}, triggers: [], register(ctx) }, code of your own',
  'behavior.register.params': 'the params of that behavior',
  'behavior.update.params': 'what `behaviors` lists for its id, those that change',
  'settings.set.values': '{ id: value }, ids as `settings.get` lists them',
  'scene.pick.point': '[x, y], pixels from the top left of the picture',
  'scene.pick.ray': '{ origin: [0, 0, 100], direction: [0, 0, -1] }, Å',
  'structure.set-assembly.params': 'none for an id of its file',
  'structure.set-symmetry.params':
    "{ radius: 5 } for 'symmetry-mates', { ijkMin: [-1, -1, -1], ijkMax: [1, 1, 1] } for 'symmetry'",
  'structure.set-bonds.params': "that provider's own; mostly none",
  'structure.update-unit-cell.value': "the param's at `path`: 0xff0000 for 'cellColor'",
  'structure.compute-properties.properties': "ids as `structure.list-properties` lists them: ['secondary-structure']",
  'structure.compute-properties.params': "{ id: params }, a property's own",
  'structure.apply-hierarchy.params': "that preset's own; mostly none",
  'structure.apply-preset.params': "that preset's own; mostly none",
  'representation.set.params': ReprParams,
  'representation.update.value': "the param's at `path`: 0.5 for 'type.params.alpha'",
  'representation.color-by.params': "that theme's own: { palette: … }; mostly none",
  'representation.set-palette.palette':
    "'default', 'standard' (each theme's own), 'colorblind', or ['#ff0000', '#00ff00'], colors in turn",
  'representation.add-layer.value':
    "by its kind: for 'color' 'red', for 'transparency' 0.5, for 'emissive' 0.5, for 'substance' { metalness: 0, roughness: 0.5 }; 'clear' takes it away",
  'representation.add-layer.role': "'hide': it stands for hidden",
  'representation.update-layer.value': 'as in `representation.add-layer`',
  'look.set.values': '{ material: { metalness: 0, roughness: 1, bumpiness: 0 }, ignoreLight: true }',
  'look.set.reset': "['material'], these of each representation's own go too",
  'canvas.set.look': '{ background: { color: 0x000000 } }, what changes; `canvas.get` has all of it',
  'canvas.set-shown-background.color': `${Color}; null: the look's own again`,
  'canvas.set-shown-look.background': `${Color}; null: the look's own again`,
  'canvas.set-shown-look.effects':
    '{ shadow: true }, of illumination, occlusion, shadow, outline, depthOfField, bloom, glowLight, toneMapping; null: the look’s own again',
  'camera.set.camera': '{ position: [0, 0, 100], target: [0, 0, 0], up: [0, 1, 0] }, what changes, Å',
  'export.image.size':
    "'viewport', 'full-hd' or { width: 1600, height: 900 }, pixels; { width: 80, height: 60, unit: 'mm', dpi: 300 } for print",
  'export.image.crop':
    "'none', 'auto' (what is drawn) or { x: 0.25, y: 0.25, width: 0.5, height: 0.5 }, of the picture",
  'export.image.overlays': '{ axes: true, scale: true, legend: true }',
  'export.image.illumination': '{ extraIterations: 1 }, where the light is path-traced',
  'tool.set.args': "{ kind: 'angle' }, what the tool takes",
  'measurement.set-options.values':
    "{ textColor: 0xff0000, distanceUnitLabel: 'Å' }, what changes; with `ref` what that one has: { textColor: 0xff0000, textSize: 1 }",
  'measurement.add.targets': "['A:10.CA', 'A:20.CA'], as many as its kind has ends",
  'snapshot.set-duration.ms': '2000, how long the step stays; null: the default',
  'snapshot.set-transition.transition': 'as `snapshot.list` has one; null: none',
  'snapshot.edit-transition.durations': '[1000, 500], ms a frame',
  'snapshot.follow-link.commands': 'what a link of the story carried',
  'data.load-url.params': Read,
  'data.load-data.params': Read,
  'data.load-files.params': Read,
  'data.run-action.params': "that action's own",
  'data.load-mvs.data': 'the text of a MolViewSpec file, or its state as an object',
  'data.load-mvs.firstSnapshot': "'intro', its key, or 0, its place",
  'data.load-volume.binary': "true, false or 'auto'",
  'data.load-volume.isoLevel': "{ value: 1.5, unit: 'sigma' }, or 'absolute' for the map's own numbers",
  'volume.add-representation.params': `${ReprParams}; { isoValue: { kind: 'relative', relativeValue: 1.5 } } is its level`,
  'volume.set-representation.params': `${ReprParams}; for its level \`volume.set-isovalue\``,
  'volume.set-representation.value': "the param's at `path`: 0.5 for 'type.params.alpha'",
  'volume.set-streaming.box': '{ min: [0, 0, 0], max: [20, 20, 20] }, corners, Å',
  'volume.set-streaming.channels': "{ '2fo-fc': { on: true, level: 1.5, color: 0x3362b2, opacity: 0.4 } }",
  'volume.color-from.source': 'the ref of the volume whose values color it; null: none',
  'structure.bounding-box.color': Color,
  'animation.play.axis': "'a', 'b' or 'c', the structure's own, or [0, 1, 0]",
  'animation.play.origin': '[0, 0, 0], Å',
  'particles.add-representation.params': ReprParams,
  'particles.set-representation.params': ReprParams,
  'particles.set-representation.value': "the param's at `path`",
  'particles.set-targets.targets': "[{ target: 0, source: { pdb: '1cbs' } }], what stands for a particle",
  'particles.set-source.params': "that source's own",
  'sequence.set-chains.chains': "'all' or ['A', 'B']",
  'sequence.set-kinds.kinds': "some of ['ligands', 'ions', 'water', 'sugars']",
  'sequence.set-tracks.tracks': "['ruler', 'letters'], in this order",
  'sequence.set-colors.params': "that scheme's own; mostly none",
  'sequence.set-lens.positions': "'auto' or 31, from 5 to 201",
  'shape.update.params': "that shape's own: { alpha: 0.5 }",
  'clipping.add.types': "['cartoon'], only these representations",
  'clipping.add.params':
    '{ position: [0, 0, 0], normal: [0, 0, 1], size: 20, invert: false }, what is not left to it, Å',
  'clipping.add.drawn': '{ from: [0, 0], to: [100, 50] }, a line over the picture, pixels',
  'clipping.update.params': '{ position: [0, 0, 5] }, as in `clipping.add`',
  'clipping.apply.representations': 'their refs, as `clipping.representations` lists them',
  'clipping.show-cut.options': '{ alpha: 0.5 }, how the cut is drawn',
  'move.set.position': '[10, 0, 0], where its middle goes, Å',
  'move.set.rotation': '{ axis: [0, 1, 0], angle: 90 }, degrees',
  'move.nudge.by': '[10, 0, 0], how far, Å',
  'move.nudge.turn': '{ axis: [0, 1, 0], angle: 90 }, degrees',
  'state.update.params': "that node's own, all of them, or the one at `path`; `state.read-params` has them",
  'state.apply.params': "that transformer's own",
  'state.run-action.params': "that action's own",
};

/** What people call it: the other words a command, a representation or a theme is found by, a word each. */
export const FoundBy: Readonly<Record<string, readonly string[]>> = {
  'structure.remove': ['delete', 'close', 'unload', 'file', 'molecule', 'protein'],
  'component.remove': ['delete'],
  'representation.remove': ['delete'],
  'measurement.add-label': ['label'],
  'measurement.remove': ['delete', 'label', 'distance', 'angle'],
  'volume.remove': ['delete', 'close', 'map'],
  'shape.remove': ['delete', 'close'],
  'representation.hide': ['isolate', 'only', 'alone', 'without', 'rid', 'delete', 'remove', 'hydrogen', 'water'],
  'representation.show': ['unhide'],
  'representation.set': ['stick', 'sphere', 'surface', 'opacity', 'transparent'],
  'representation.color': ['paint'],
  'camera.frame': ['zoom', 'center'],
  'focus.set': ['zoom', 'center', 'pocket', 'site', 'contact', 'interaction', 'hbond'],
  'camera.spin': ['rotate', 'turn'],
  'camera.orient': ['rotate', 'turn'],
  'move.nudge': ['rotate', 'turn', 'aside'],
  'export.image': ['screenshot', 'picture', 'png', 'print', 'share'],
  'data.load-entry': ['fetch', 'open'],
  'data.load-url': ['fetch', 'open'],
  'data.load-volume': ['map'],
  'volume.set-isovalue': ['level', 'contour'],
  'snapshot.play': ['movie', 'story'],
  cartoon: ['ribbon'],
  'ball-and-stick': ['stick'],
  line: ['stick', 'wire', 'wireframe'],
  spacefill: ['sphere', 'cpk'],
  interactions: ['contact', 'hbond'],
  uncertainty: ['bfactor', 'temperature'],
  'residue-name': ['base', 'nucleotide'],
};
