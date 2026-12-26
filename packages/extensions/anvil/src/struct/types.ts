/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// ANVIL's Struct* shapes (the package's `_spec`, Plugin part): its id, its command ids and their args, and the row's
// model as the viewer part reads it. No engine here: the stub (`struct-plugin.ts`) and the viewer part import this
// module only, so the app's start carries no engine code of the extension.

import type { ReadonlyState } from '@molstar/core/reactive';
import type { Ref } from '@molstar/struct-plugin';

/** The extension's id: its commands' area, `plugin.models.ext[id]`, its viewer part's owner. */
export const AnvilId = 'anvil';

/** The Scene other row's id: the stub's and the loaded entry's (the loaded one takes the stub's place). */
export const MembraneRowId = 'anvil.row.membrane';

/** The sequence track of the residues in the membrane (plugin › Sequence › Tracks). */
export const MembraneTrackId = 'anvil.membrane';
/** Why the track is not offered: it draws the membrane shown. */
export const ShowMembraneFirst = 'Show the membrane first: the track draws the residues in it';

export const AnvilCommandIds = {
  compute: 'anvil.compute',
  show: 'anvil.show',
  hide: 'anvil.hide',
  remove: 'anvil.remove',
  look: 'anvil.look',
  fit: 'anvil.fit',
  info: 'anvil.info',
  selectEmbedded: 'anvil.select-embedded',
  set: 'anvil.set',
} as const;

/** The membrane's scene kind: its node under the structure's Other group (the package's `_spec`, Plugin part). */
export const MembraneKind = 'ext:anvil-membrane';

/** The membrane's transformer as a session kind (plugin › Session › Data): a session holding one loads the extension. */
export const MembraneSessionKind = 'membrane-orientation-3d';

/** ANVIL's custom property (its descriptor's name): a session's properties node naming it loads the extension. */
export const MembranePropertyName = 'anvil_computed_membrane_orientation';

/** The shortest protein chain ANVIL places a membrane around (v5's `isApplicable`: shorter peptides fail). */
export const MinProteinLength = 15;

/** `anvil.show`: places the membrane (computed locally, once) and shows it; one hidden is shown as it was. */
export interface ShowArgs {
  readonly structure: Ref;
  /** False hides it (the row's eye passes its state); default true. */
  readonly visible?: boolean;
}

export interface StructureArgs {
  readonly structure: Ref;
}

/** `anvil.look`: how the shown membrane looks (v5's representation params); each absent kept. */
export interface LookArgs {
  readonly structure: Ref;
  readonly planes?: boolean;
  readonly rims?: boolean;
  readonly dashed?: boolean;
  /** The planes' opacity, 0.01–1. */
  readonly opacity?: number;
  /** The planes' and rims' color (`0xRRGGBB`). */
  readonly color?: number;
  /** The planes' radius as a factor of the membrane's, 0.01–3. */
  readonly radius?: number;
}

/** `anvil.fit`: ANVIL's settings (v5's `ANVILParams`), each absent its default; the membrane placed again with them. */
export interface FitArgs {
  readonly structure: Ref;
  readonly numberOfSpherePoints?: number;
  readonly stepSize?: number;
  readonly minThickness?: number;
  readonly maxThickness?: number;
  readonly asaCutoff?: number;
  readonly adjust?: number;
  readonly tmdetDefinition?: boolean;
}

/** `anvil.set`: one of the membrane node's params (v5's representation params) by its path (the inspector's form). */
export interface SetArgs {
  readonly ref: Ref;
  readonly path: string;
  readonly value: unknown;
}

/** `anvil.info`: where the membrane is (placed first when it is not). */
export interface MembraneInfo {
  /** The distance between the two planes, in Å. */
  readonly thickness: number;
  /** The planes' radius (without the look's factor), in Å. */
  readonly radius: number;
  /** The membrane's normal, a unit vector. */
  readonly normal: readonly [number, number, number];
  readonly center: readonly [number, number, number];
  /** Polymer residues with an atom between the planes (v5's "Residues Embedded in Membrane"). */
  readonly embeddedResidues: number;
  /** ANVIL's settings it was placed with. */
  readonly settings: Required<Omit<FitArgs, 'structure'>>;
}

/** A structure's row: what the viewer part draws (never computed for it: a command computes). */
export interface MembraneRow {
  /** Atomic protein chains of 15 residues or more: what ANVIL places a membrane around. */
  readonly applies: boolean;
  /** It is in the scene, not hidden. */
  readonly shown: boolean;
  /** Its node, shown or hidden. */
  readonly node?: Ref;
  /** Once placed: the distance between the planes, in Å (one decimal). */
  readonly thickness?: number;
  /** How it looks, shown or hidden. */
  readonly look?: {
    readonly planes: boolean;
    readonly rims: boolean;
    readonly dashed: boolean;
    readonly opacity: number;
  };
  /** ANVIL's settings the membrane is placed with (its defaults before), what Fit… starts from. */
  readonly settings: Required<Omit<FitArgs, 'structure'>>;
}

/** `plugin.models.ext.anvil.membrane`. */
export interface MembraneModel {
  /** Whether the row is for this structure (EC-222): followed, so a load or a switch asks again (EC-40). */
  applies(structure: Ref): ReadonlyState<boolean>;
  row(structure: Ref): ReadonlyState<MembraneRow>;
}
