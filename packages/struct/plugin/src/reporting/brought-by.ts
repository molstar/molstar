/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Which part brings a command, a format or a color theme (plugin › Reporting › Codes), for the words of a run that named one the
// composition lacks. A chunk of its own, fetched when such a run fails. The rows are the composed specs' own: the
// plugin's test composes every feature, the app's every extension, and each says the rows to write when they differ.

export interface BroughtBy {
  /** The part's id in a composition. */
  readonly part: string;
  /** The name it is exported by; none: it comes with `DefaultStructPluginSpec` only. */
  readonly name?: string;
  /** Where it is exported (none: `@molstar/struct-plugin/default`, a built-in feature). */
  readonly from?: string;
  /** Command ids, a space between; `x.*`: the ids it makes under a prefix. */
  readonly commands?: string;
  /** Format ids, a space between. */
  readonly formats?: string;
  /** Color themes' names, a space between: an extension's. */
  readonly themes?: string;
}

import { importWords } from './import-words.js';

const DefaultEntry = '@molstar/struct-plugin/default';

export const BuiltInRows: readonly BroughtBy[] = [
  {
    part: 'selection',
    name: 'Selection',
    commands:
      'selection.add selection.all selection.apply-named selection.around selection.clear selection.expand selection.extend selection.invert selection.move-addition selection.previous selection.remove selection.remove-addition selection.remove-named selection.restore selection.save-named selection.set selection.set-granularity selection.set-mode selection.set.chain* selection.set.element* selection.set.entity* selection.set.keyword* selection.set.residue* selection.toggle',
  },
  {
    part: 'focus',
    name: 'Focus',
    commands:
      'focus.again focus.clear focus.entries focus.escape focus.history focus.keep focus.leave focus.set focus.toggle',
  },
  {
    part: 'tools',
    name: 'Tools',
    commands: 'tool.clear tool.escape tool.pick tool.set',
  },
  {
    part: 'measurement',
    name: 'Measurement',
    commands:
      'measurement.add measurement.add-angle measurement.add-dihedral measurement.add-distance measurement.add-label measurement.add-orientation measurement.add-plane measurement.cancel measurement.list measurement.pick measurement.remove measurement.set-options measurement.set-visibility measurement.start measurement.tool',
  },
  {
    part: 'snapshots',
    name: 'Snapshots',
    commands:
      'snapshot.add snapshot.add-frame snapshot.apply snapshot.clear snapshot.edit-transition snapshot.follow-link snapshot.frame-back snapshot.frame-forward snapshot.move snapshot.next snapshot.play snapshot.play-transition snapshot.previous snapshot.remove snapshot.rename snapshot.restore-removed snapshot.retake snapshot.seek snapshot.set-camera-transition snapshot.set-description snapshot.set-duration snapshot.set-image snapshot.set-key snapshot.set-transition snapshot.stop snapshot.toggle-play',
  },
  {
    part: 'export-files',
    name: 'ExportFiles',
    commands: 'export.models session.upload',
  },
  {
    part: 'audio',
    name: 'Audio',
    commands: 'audio.close audio.open audio.pause audio.play audio.seek audio.stop audio.toggle',
  },
  {
    part: 'look-menu',
    name: 'LookMenu',
    commands:
      'camera.spin look.load-themes representation.set-legend representation.wiggle structure.apply-preset* structure.apply-style*',
  },
  {
    part: 'trajectory',
    name: 'Trajectory',
    commands:
      'trajectory.get trajectory.play trajectory.set-frame trajectory.set-options trajectory.set-periodic trajectory.stop',
    formats:
      'cifCore dcd lammps_data lammps_traj_data lammpstrj mol mol2 nctraj pdbqt pqr prmtop psf sdf top trr xsc xtc xyz',
  },
  {
    part: 'mvs',
    name: 'Mvs',
    commands: 'data.load-mvs',
    formats: 'mvsj mvsx',
  },
  {
    part: 'volume',
    name: 'Volume',
    commands:
      'data.load-volume volume.add-representation volume.boxify-streaming volume.color-from volume.get-streaming volume.list volume.remove volume.set-isovalue volume.set-representation volume.set-streaming volume.set-visibility volume.transform',
    formats: 'ccp4 cube dscif dsn6 dx',
  },
  {
    part: 'effects',
    commands: 'structure.bounding-box structure.explode structure.theme-strength structure.unwind',
  },
  {
    part: 'animation',
    name: 'Animation',
    commands: 'animation.play animation.stop',
  },
  {
    part: 'particles',
    name: 'Particles',
    commands:
      'particles.add-representation particles.focus particles.list particles.play particles.read-list particles.remove particles.reset-transform particles.set-frame particles.set-options particles.set-representation particles.set-source particles.set-targets particles.set-tiles particles.set-unit-cell particles.set-visibility particles.stop particles.stream-tiles particles.transform',
    formats:
      'artiatomi_em_particles cryoet_ndjson_particles dynamo_tbl_particles mmcif_particles particle_pack relion_star_particles simularium_particles',
  },
  {
    part: 'sequence',
    name: 'Sequence',
    commands:
      'data.load-svs sequence.add-track sequence.edit sequence.fit sequence.follow sequence.remove-track sequence.set-chains sequence.set-colors sequence.set-everything sequence.set-kinds sequence.set-legend sequence.set-lens sequence.set-numbering sequence.set-style sequence.set-tracks sequence.show',
    formats: 'seqx svsj',
  },
  {
    part: 'hover',
    name: 'Hover',
    commands: 'highlight.clear highlight.mark highlight.set highlight.unmark hover.clear hover.set hover.shift',
  },
  {
    part: 'shape',
    name: 'Shape',
    commands: 'shape.remove shape.reset-transform shape.set-visibility shape.transform shape.update',
  },
  {
    part: 'clipping',
    name: 'Clipping',
    commands:
      'clipping.add clipping.apply clipping.cancel-drag clipping.clear clipping.get-settings clipping.handles clipping.keep-whole clipping.list clipping.release clipping.remove clipping.representations clipping.settings clipping.show-cut clipping.update',
  },
  {
    part: 'move',
    name: 'Move',
    commands: 'move.cancel-drag move.closest move.end move.list move.nudge move.pose move.reset move.set move.start',
  },
  {
    part: 'superposition',
    name: 'Superposition',
    commands:
      'superposition.by-atoms superposition.by-chains superposition.by-database superposition.by-ligands superposition.by-tm-align superposition.list superposition.measure superposition.remove',
  },
  {
    part: 'state-tree',
    name: 'StateTree',
    commands:
      'state.applicable state.apply state.get state.read-params state.remove state.run-action state.set-collapsed state.set-visibility state.update',
  },
];

export const ExtensionRows: readonly BroughtBy[] = [
  {
    part: 'geo-export',
    name: 'GeometryExport',
    from: '@molstar/geo-export-extension/struct',
    commands: 'export.geometry',
  },
  {
    part: 'assembly-symmetry',
    name: 'AssemblySymmetry',
    from: '@molstar/assembly-symmetry-extension/struct-plugin',
    commands:
      'assembly-symmetry.fetch assembly-symmetry.hide assembly-symmetry.remove assembly-symmetry.set assembly-symmetry.set-axes assembly-symmetry.show',
  },
  {
    part: 'command-language',
    name: 'CommandLanguage',
    from: '@molstar/command-language-extension/struct-plugin',
    commands: 'script.names script.open script.run',
    formats: 'chimerax-script pymol-script vmd-script',
  },
  {
    part: 'model-archive',
    name: 'ModelArchive',
    from: '@molstar/model-archive-extension/struct-plugin',
    commands: 'pae.fetch pae.set-strips pae.show',
    themes: 'plddt-confidence qmean-score',
  },
  {
    part: 'video-export',
    name: 'VideoExport',
    from: '@molstar/video-export-extension/struct-plugin',
    commands: 'video.encoders video.export',
  },
  {
    part: 'app-builder',
    name: 'AppExport',
    from: '@molstar/app-builder-extension/struct-plugin',
    commands: 'export.app',
  },
  {
    part: 'debug-helpers',
    name: 'DebugHelpers',
    from: '@molstar/debug-helpers-extension/struct-plugin',
    commands: 'debug-helpers.set',
  },
  {
    part: 'pdbe',
    name: 'PDBe',
    from: '@molstar/pdbe-extension/struct-plugin',
    commands: 'pdbe.domains pdbe.preferred-assembly',
    themes: 'pdbe-structure-quality-report',
  },
  {
    part: 'rcsb',
    name: 'Rcsb',
    from: '@molstar/rcsb-extension/struct-plugin',
    commands: 'rcsb.select-clashes rcsb.show-clashes',
    themes: 'rcsb-density-fit rcsb-geometry-quality rcsb-random-coil-index',
  },
  {
    part: 'wwpdb',
    name: 'Wwpdb',
    from: '@molstar/wwpdb-extension/struct-plugin',
    commands: 'wwpdb.chemical-component-hierarchy wwpdb.clear-connections wwpdb.connections wwpdb.inspect-connection',
  },
  {
    part: 'zenodo',
    name: 'Zenodo',
    from: '@molstar/zenodo-extension/struct-plugin',
    commands: 'zenodo.list zenodo.load',
  },
  {
    part: 'g3d',
    name: 'G3d',
    from: '@molstar/g3d-extension/struct-plugin',
    formats: 'g3d',
  },
  {
    part: 'anvil',
    name: 'Anvil',
    from: '@molstar/anvil-extension/struct-plugin',
    commands:
      'anvil.compute anvil.fit anvil.hide anvil.info anvil.look anvil.remove anvil.select-embedded anvil.set anvil.show',
  },
  {
    part: 'dnatco',
    name: 'Dnatco',
    from: '@molstar/dnatco-extension/struct-plugin',
    commands: 'dnatco.hide dnatco.show',
    themes: 'confal-pyramids ntc-tube',
  },
  {
    part: 'sb-ncbr',
    name: 'SbNcbr',
    from: '@molstar/sb-ncbr-extension/struct-plugin',
    commands: 'sb-ncbr.charge-sets sb-ncbr.load-tunnels sb-ncbr.set-charge-set',
    themes: 'sb-ncbr-partial-charges',
  },
  {
    part: 'kinemage',
    name: 'Kinemage',
    from: '@molstar/kinemage-extension/struct-plugin',
    commands:
      'kinemage.go-to-view kinemage.list kinemage.next-frame kinemage.previous-frame kinemage.set-frame kinemage.set-group kinemage.set-master',
    formats: 'KIN',
  },
];

function bringer(kind: 'commands' | 'formats' | 'themes', id: string): BroughtBy | undefined {
  const names = (row: BroughtBy) => row[kind]?.split(' ') ?? [];
  const rows = [...BuiltInRows, ...ExtensionRows];
  return (
    rows.find((r) => names(r).includes(id)) ??
    rows.find((r) => names(r).some((n) => n.endsWith('*') && id.startsWith(n.slice(0, -1))))
  );
}

const words = (row: BroughtBy) =>
  row.from
    ? `the extension ${row.name} (${importWords(row.name!, row.from)})`
    : row.name
      ? `the feature ${row.name} (${importWords(row.name, DefaultEntry)})`
      : `DefaultStructPluginSpec (${importWords('DefaultStructPluginSpec', DefaultEntry)})`;

/** The words for a command id nothing is registered under; none where no part brings it, or the one that does is here. */
export function missingCommand(id: string, composed: (part: string) => boolean): string | undefined {
  const row = bringer('commands', id);
  if (!row || composed(row.part)) return undefined;
  return row.name
    ? `No command "${id}" here: ${row.from ? 'the extension' : 'the feature'} ${row.name} brings it (${importWords(row.name, row.from ?? DefaultEntry)})${row.from ? '' : ', or use DefaultStructPluginSpec'}.`
    : `No command "${id}" here: ${words(row)} has it.`;
}

const comesWith = (kind: 'formats' | 'themes') => (id: string) => {
  const row = bringer(kind, id);
  return row && `${id} comes with ${words(row)}.`;
};
/** "sdf comes with the feature Trajectory (…)." for a format id (or a file's extension) no reader here has. */
export const missingFormat = comesWith('formats');
/** The same for the name of a color theme that is not here. */
export const missingTheme = comesWith('themes');
