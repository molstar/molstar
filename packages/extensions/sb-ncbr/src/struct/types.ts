/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// SB NCBR's Struct* shapes (the package's `_spec`): ids, the commands' args and results, what the stub reads of a
// structure; no engine code (the stub and the viewer part import this module only).

import type { Ref, SceneNode, StructPlugin } from '@molstar/struct-plugin';

export const SbNcbrId = 'sb-ncbr';
export const ChargeThemeName = 'sb-ncbr-partial-charges';
export const ChargeLabelId = 'sb-ncbr.charge';
/** The sequence track of the residues' charges (plugin › Sequence › Tracks). */
export const ChargeTrackId = 'sb-ncbr.charge';

export const SbNcbrCommandIds = {
  chargeSets: 'sb-ncbr.charge-sets',
  setChargeSet: 'sb-ncbr.set-charge-set',
  loadTunnels: 'sb-ncbr.load-tunnels',
} as const;

/** Home's Tunnels section's id. */
export const TunnelsSectionId = 'sb-ncbr.home.tunnels';

/** The inspector's Charges section's id. */
export const ChargesSectionId = 'sb-ncbr.inspector.charges';

/** The structure a scene node is of: itself, or the structure above it (a component, a representation); none else. */
export function structureOfNode(plugin: StructPlugin, node: SceneNode | undefined): Ref | undefined {
  for (let n = node; n; n = n.parent ? plugin.models.scene.node(n.parent).value : undefined) {
    if (n.kind === 'structure') return n.id;
  }
  return undefined;
}

/** ChannelsDB (v5's `TunnelsData.DefaultServerUrl`; the engine's `channelsdb-server` config item overrides it). */
export const ChannelsDbUrl = 'https://channelsdb2.biodata.ceitec.cz/api';

/** The partial charges' custom property (its descriptor's name): a session's properties node naming it loads the part. */
export const ChargePropertyName = 'sb-ncbr-partial-charges-property-provider';

/** The tunnels' transformers as session kinds (plugin › Session › Data): a session holding one loads the extension. */
export const TunnelSessionKinds = [
  'sb-ncbr-tunnels:sb-ncbr-tunnels-from-data',
  'sb-ncbr-tunnels:sb-ncbr-tunnel-from-tunnels',
  'sb-ncbr-tunnels:sb-ncbr-tunnel-from-data',
  'sb-ncbr-tunnels:sb-ncbr-tunnel-shape-provider',
];

/**
 * `sb-ncbr.load-tunnels`: tunnels from ChannelsDB (v5's sources: PDB ids, UniProtKB accessions of AlphaFill's models)
 * or a URL of ChannelsDB's JSON, or those of a loaded structure's PDB entry (v5's preset); each tunnel a shape.
 */
export interface LoadTunnelsArgs {
  /** Default `pdb`, or the structure's entry when `structure` is given. */
  readonly source?: 'pdb' | 'alphafold' | 'url';
  /** PDB ids or UniProtKB accessions, comma or space separated. */
  readonly id?: string;
  readonly url?: string;
  /** A loaded structure: its PDB entry's tunnels. */
  readonly structure?: Ref;
}

/** What `load-tunnels` read: the tunnels shown, by source. */
export interface LoadedTunnels {
  readonly tunnels: number;
  readonly sources: readonly string[];
}

/** The mmCIF categories of the partial charges: a file carrying them has charges (v5's `hasPartialChargesCategories`). */
export const ChargeCategories = ['atom_site', 'sb_ncbr_partial_atomic_charges', 'sb_ncbr_partial_atomic_charges_meta'];

/** Whether a model's file carries partial charges (its mmCIF categories, read cheaply: no engine code). */
export function carriesCharges(categories: readonly string[]): boolean {
  return ChargeCategories.every((c) => categories.includes(c));
}

export interface StructureArgs {
  readonly structure: Ref;
}

/** `sb-ncbr.set-charge-set`: the charge set the theme and the hover line read (v5's property param `typeId`). */
export interface SetChargeSetArgs {
  readonly structure: Ref;
  /** A set's id, as `charge-sets` lists them (the file's `sb_ncbr_partial_atomic_charges_meta.id`). */
  readonly set: number;
}

/** One charge set of a file, and whether it is the one read. */
export interface ChargeSet {
  readonly id: number;
  /** The method, as the file names it ("SQE+qp/Schindler 2021 (CCD_gen)"). */
  readonly method: string;
  readonly current: boolean;
}
