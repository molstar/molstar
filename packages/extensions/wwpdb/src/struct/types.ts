/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// wwPDB's Struct* shapes (the package's `_spec`): ids and the commands' args and results the stub and the loaded part
// share. No engine code.

import type { Ref } from '@molstar/struct-plugin';

export const WwpdbId = 'wwpdb';

export const WwpdbCommandIds = {
  connections: 'wwpdb.connections',
  inspectConnection: 'wwpdb.inspect-connection',
  clearConnections: 'wwpdb.clear-connections',
  chemicalComponentHierarchy: 'wwpdb.chemical-component-hierarchy',
} as const;

/** `wwpdb.chemical-component-hierarchy`: what a load gives an extension's hierarchy preset (plugin › Loading). */
export interface ChemicalComponentHierarchyArgs {
  readonly trajectory: Ref;
  readonly params?: object;
  readonly visuals?: boolean;
}

/** One partner (an atom) of a connection (v5's `StructConnPartner`). */
export interface ConnectionPartner {
  readonly asymId: string;
  readonly seqId: number | undefined;
  readonly authSeqId: number | undefined;
  readonly insCode: string;
  readonly compId: string;
  readonly atomId: string;
  readonly altId: string;
}

/** A row of `wwpdb.connections` (v5's `StructConnRecord`): the file's `struct_conn`. */
export interface Connection {
  readonly id: string;
  readonly distance: number;
  readonly partner1: ConnectionPartner;
  readonly partner2: ConnectionPartner;
}

export interface ConnectionsArgs {
  readonly structure: Ref;
}

/** `wwpdb.inspect-connection` (v5's `inspectStructConn`): its residues and atoms shown, the camera on them. */
export interface InspectConnectionArgs {
  readonly structure: Ref;
  /** The connection's `struct_conn.id`. */
  readonly id: string;
  /** Keep what earlier inspections made (v5's `keepExisting`, off). */
  readonly keepExisting?: boolean;
}
