/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// wwPDB's Struct* plugin part (the package's `_spec`, Plugin part; plugin › Extensions › Lazy): v5's chemical component
// presets (the representation preset a pure choice; the hierarchy one a load's, its command the part's) and a stub that
// declares the connections' commands (v5's `wwPDBStructConn` functions); their engine part is a chunk loaded at the
// first use.

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { LazyStructExtension } from '@molstar/struct-plugin';
import {
  CommonPresetParams,
  CommonPresetParts,
  component,
  repr,
  type StructPreset,
  type StructureFacts,
} from '@molstar/struct-plugin/features/look/presets';
import { WwpdbCommandIds as Ids, WwpdbId } from './struct/types.js';

export {
  type ChemicalComponentHierarchyArgs,
  type Connection,
  type ConnectionPartner,
  type ConnectionsArgs,
  type InspectConnectionArgs,
  WwpdbCommandIds,
  WwpdbId,
} from './struct/types.js';

/** v5's `ChemicalComponentPreset`'s params: the common ones, aromatic bonds, the coordinates, hidden. */
const ChemicalComponentParams = {
  ...CommonPresetParams,
  aromaticBonds: PD.Boolean(true, { description: 'Display aromatic bonds with dashes' }),
  coordinateType: PD.Select('ideal', PD.arrayToOptions(['ideal', 'model'] as const)),
  isHidden: PD.Boolean(false),
};
type ChemicalComponentValues = PD.Values<typeof ChemicalComponentParams>;

/** A CCD file's models (v5's `CCDFormat.is`, by the facts' source format). */
const isCcd = (f: StructureFacts) => f.sourceFormat === 'CCD' || 'For a chemical component (a CCD file)';

/**
 * v5's "Chemical Component" (`preset-structure-representation-chemical-component`): the structure as one component
 * named by its coordinates ("Ideal", "Model"), ball and stick with aromatic bonds dashed; hidden when asked (the
 * structure's eye, after its nodes).
 */
export const ChemicalComponentPreset: StructPreset<typeof ChemicalComponentParams> = {
  id: 'ext:wwpdb-chemical-component',
  aliases: ['preset-structure-representation-chemical-component'],
  kind: 'representation',
  title: 'Chemical Component',
  group: 'Miscellaneous',
  description: `Show 'Ideal' and 'Model' coordinates of chemical components.`,
  params: () => ChemicalComponentParams,
  applies: isCcd,
  build: (_f, v) => ({
    nodes: [
      component('all', v.coordinateType === 'ideal' ? 'Ideal' : 'Model', [
        repr('ball-and-stick', {
          color: CommonPresetParts.theme(v),
          colorParams: CommonPresetParts.carbon(v),
          typeParams: CommonPresetParts.typeParams(v, { aromaticBonds: v.aromaticBonds }),
        }),
      ]),
    ],
  }),
  after: async (structure, v: ChemicalComponentValues, run) => {
    if (v.isHidden) await run('scene.set-visibility', { node: structure, visible: false });
  },
};

/** v5's `ChemicalCompontentTrajectoryHierarchyPreset`'s params. */
const ChemicalComponentHierarchyParams = {
  // v5's: hydrogens left out unless asked
  representationPresetParams: PD.Group({ ...CommonPresetParams, ignoreHydrogens: PD.Boolean(true) }),
  showOriginalCoordinates: PD.Boolean(true, {
    description: `Show original coordinates for 'model' and 'ideal' structure and do not align them.`,
  }),
  shownCoordinateType: PD.Select('ideal', PD.arrayToOptions(['ideal', 'model', 'both'] as const), {
    description: `What coordinate sets are visible.`,
  }),
  aromaticBonds: PD.Boolean(false, { description: 'Display aromatic bonds with dashes' }),
};
export type ChemicalComponentHierarchyValues = PD.Values<typeof ChemicalComponentHierarchyParams>;

/**
 * v5's "Chemical Component" hierarchy (`preset-trajectory-ccd`): a load naming it (Options › Hierarchy) builds the
 * ideal and the model coordinates as two structures, superposed unless the originals are kept, each with the
 * Chemical Component preset (`wwpdb.chemical-component-hierarchy`, the loaded part's).
 */
export const ChemicalComponentHierarchy: StructPreset<typeof ChemicalComponentHierarchyParams> = {
  id: 'ext:wwpdb-chemical-component-hierarchy',
  aliases: ['preset-trajectory-ccd'],
  kind: 'hierarchy',
  title: 'Chemical Component',
  group: 'Preset',
  description: 'Shows molecules from the Chemical Component Dictionary.',
  params: () => ChemicalComponentHierarchyParams,
  applies: isCcd,
  command: Ids.chemicalComponentHierarchy,
};

const category = 'Connections';

/** wwPDB (chemical components, connections), lazy: compose it in `extensions`. */
export const Wwpdb: LazyStructExtension = {
  id: WwpdbId,
  title: 'wwPDB',
  stub: {
    commands: [
      { id: Ids.connections, title: 'List the connections (struct_conn)', category, effect: 'read' },
      { id: Ids.inspectConnection, title: 'Inspect a connection', category, effect: 'commit' },
      { id: Ids.clearConnections, title: 'Clear the connection inspections', category, effect: 'commit' },
      {
        id: Ids.chemicalComponentHierarchy,
        title: 'Build a chemical component’s ideal and model coordinates',
        category: 'Chemical components',
        effect: 'commit',
      },
    ],
    presets: [ChemicalComponentPreset as StructPreset, ChemicalComponentHierarchy as StructPreset],
  },
  load: () => import('./struct/plugin.js').then((m) => m.WwpdbLoaded),
};
