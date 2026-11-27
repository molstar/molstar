/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Assembly symmetry's Struct* shapes (the package's `_spec`, Plugin part): its id, its command ids and their params,
// and the row's model as the viewer part reads it. No engine here: the stub (`struct-plugin.ts`) and the viewer part
// import this module only, so the app's start carries no engine code of the extension.

import type { ReadonlyState } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { Ref } from '@molstar/struct-plugin';

/** The extension's id: its commands' area, `plugin.models.ext[id]`, its viewer part's owner. */
export const AssemblySymmetryId = 'assembly-symmetry';

/** The Scene other row's id: the stub's and the loaded entry's (the loaded one takes the stub's place). */
export const SymmetryRowId = 'assembly-symmetry.row.symmetry';

export const AssemblySymmetryCommandIds = {
  fetch: 'assembly-symmetry.fetch',
  show: 'assembly-symmetry.show',
  hide: 'assembly-symmetry.hide',
  set: 'assembly-symmetry.set',
} as const;

/** `assembly-symmetry.fetch`: the symmetries the service has for a structure's assembly (a read, no step). */
export interface FetchArgs {
  readonly structure: Ref;
}

/** `assembly-symmetry.show`: the axes of a symmetry (by number; none: the chosen one, else the first not C1). */
export interface ShowArgs {
  readonly structure: Ref;
  /** A symmetry's number from 1, as `fetch` lists them; 0 or none: the chosen one, else the first that is not C1. */
  readonly symmetry?: number;
  /** False hides them (the row's eye passes its state); default true. */
  readonly visible?: boolean;
}

export interface HideArgs {
  readonly structure: Ref;
}

/** `assembly-symmetry.set`: the chosen symmetry (its axes follow when shown) and the coloring by its clusters. */
export interface SetArgs {
  readonly structure: Ref;
  readonly symmetry?: number;
  readonly colorByCluster?: boolean;
}

/** The commands' params (the stub declares them: the menu's forms, args checked before the extension loads). */
export const AssemblySymmetryParams = {
  fetch: () => ({ structure: PD.Text('') }),
  show: () => ({
    structure: PD.Text(''),
    symmetry: PD.Numeric(0, { min: 0, step: 1 }, { description: 'A symmetry by its number (1, 2, …); 0: the chosen' }),
    visible: PD.Boolean(true),
  }),
  hide: () => ({ structure: PD.Text('') }),
  set: () => ({
    structure: PD.Text(''),
    symmetry: PD.Numeric(0, { min: 0, step: 1 }, { description: 'A symmetry by its number (1, 2, …); 0: unchanged' }),
    colorByCluster: PD.Boolean(false),
  }),
} as const;

/** One symmetry of an assembly, as the service lists it. */
export interface SymmetryInfo {
  /** Its number, from 1: what `show` and `set` take. */
  readonly index: number;
  /** "Global Symmetry", "Pseudo Symmetry", "Local Symmetry". */
  readonly kind: string;
  /** The point group: C1, C2, D3, H, … */
  readonly symbol: string;
  /** "Cyclic", "Dihedral", "Helical", … */
  readonly type: string;
  readonly oligomericState: string;
  readonly stoichiometry: readonly string[];
  readonly clusters: number;
  readonly axes: number;
  /** The select's text: `D3 · global · A3B3`. */
  readonly label: string;
}

/** A structure's row: what the viewer part draws (never fetched for it: `fetch`, `show` and `set` fetch). */
export interface SymmetryRow {
  /** A PDB entry's assembly with two polymer chains or more: what the service annotates past C1. */
  readonly applies: boolean;
  /** The service: "RCSB PDB" (or "PDBe" when the engine is configured so). */
  readonly service: string;
  readonly fetching: boolean;
  /** The last fetch's failure, naming the service. */
  readonly error?: string;
  /** Every symmetry the service lists (C1 too), once fetched. */
  readonly symmetries?: readonly SymmetryInfo[];
  /** The chosen symmetry's number. */
  readonly chosen?: number;
  /** Its axes are in the scene. */
  readonly shown: boolean;
  /** The structure's representations are colored by the chosen symmetry's clusters. */
  readonly colorByCluster: boolean;
}

/** `plugin.models.ext['assembly-symmetry'].symmetry`. */
export interface AssemblySymmetryModel {
  /** Whether the row is for this structure (EC-222): followed, so a load or a switch asks again (EC-40). */
  applies(structure: Ref): ReadonlyState<boolean>;
  row(structure: Ref): ReadonlyState<SymmetryRow>;
}

/** The select's text of a symmetry: its point group, its kind's first word, its stoichiometry (`D3 · global · A3B3`). */
export function symmetryLabel(s: Pick<SymmetryInfo, 'symbol' | 'kind' | 'stoichiometry'>): string {
  const kind = s.kind.split(' ')[0]?.toLowerCase() ?? '';
  return [s.symbol, kind, s.stoichiometry.join('')].filter((x) => x).join(' · ');
}

/** The row's line: the axes shown, the count fetched, the empty answer, the failure, the service before a fetch. */
export function rowLine(r: SymmetryRow): string {
  if (r.fetching) return `Fetching from ${r.service}…`;
  if (r.error) return `${r.service} failed`;
  const chosen = r.symmetries?.find((s) => s.index === r.chosen);
  if (r.shown && chosen) return `${chosen.symbol} axes`;
  if (r.symmetries) {
    const n = r.symmetries.filter((s) => s.symbol !== 'C1').length;
    return n === 0 ? 'C1 only' : n === 1 ? '1 symmetry' : `${n} symmetries`;
  }
  return `From ${r.service}`;
}
