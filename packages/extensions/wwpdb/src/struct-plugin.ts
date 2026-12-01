/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// wwPDB's Struct* plugin part (the package's `_spec`, Plugin part; plugin › Extensions › Lazy): v5's chemical component
// preset (a pure choice: in the catalog from creation) and a stub that declares the connections' commands (v5's
// `wwPDBStructConn` functions); their engine part is a chunk loaded at the first use.

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { LazyStructExtension } from '@molstar/struct-plugin';
import { component, repr, type StructPreset } from '@molstar/struct-plugin/features/look/presets';
import { WwpdbCommandIds as Ids, WwpdbId } from './struct/types.js';

export {
  type Connection,
  type ConnectionPartner,
  type ConnectionsArgs,
  type InspectConnectionArgs,
  WwpdbCommandIds,
  WwpdbId,
} from './struct/types.js';

/** v5's `ChemicalComponentPreset`'s own params (`isHidden` is its hierarchy preset's, not a choice). */
const ChemicalComponentParams = {
  aromaticBonds: PD.Boolean(true, { description: 'Display aromatic bonds with dashes' }),
  coordinateType: PD.Select('ideal', PD.arrayToOptions(['ideal', 'model'] as const)),
};

/**
 * v5's "Chemical Component" (`preset-structure-representation-chemical-component`): the structure as one component
 * named by its coordinates ("Ideal", "Model"), ball and stick with aromatic bonds dashed. A CCD file's ideal and model
 * coordinates are its two models (a load of every model: two structures, a component each).
 */
export const ChemicalComponentPreset: StructPreset<typeof ChemicalComponentParams> = {
  id: 'ext:wwpdb-chemical-component',
  aliases: ['preset-structure-representation-chemical-component'],
  kind: 'representation',
  title: 'Chemical Component',
  group: 'Miscellaneous',
  description: `Show 'Ideal' and 'Model' coordinates of chemical components.`,
  params: () => ChemicalComponentParams,
  // v5 offers it for a CCD file's models; the facts do not name the format: a small molecule, not a PDB entry
  offered: (f) => (!f.pdbEntry && f.polymerUnits === 0) || 'For a chemical component',
  build: (_f, v) => ({
    nodes: [
      component('all', v.coordinateType === 'ideal' ? 'Ideal' : 'Model', [
        repr('ball-and-stick', { typeParams: { aromaticBonds: v.aromaticBonds } }),
      ]),
    ],
  }),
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
    ],
    presets: [ChemicalComponentPreset as StructPreset],
  },
  load: () => import('./struct/plugin.js').then((m) => m.WwpdbLoaded),
};
