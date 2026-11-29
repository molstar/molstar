/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Model Archive's Struct* shapes (the package's `_spec`, Plugin part): its ids, its commands' args, and the PAE model as
// the viewer part reads it. No engine here: the stubs (`struct-plugin.ts`, `struct-viewer.tsx`) import this module
// only, so the app's start carries no engine code of the extension.

import type { ReadonlyState } from '@molstar/core/reactive';
import type { Ref, TargetInput } from '@molstar/struct-plugin';
import type { TargetKeyword } from '@molstar/struct-plugin/selection/types';
import { MolScriptBuilder as MS } from '@molstar/query-language/language/builder';
import { Expression } from '@molstar/query-language/language/expression';
import type { PaeMatrix } from '../pae/data.js';

export type { PaeMatrix, PaeResidue } from '../pae/data.js';

/** The extension's id: `plugin.models.ext['model-archive']`, its viewer part's owner. */
export const ModelArchiveId = 'model-archive';

export const PaeCommandIds = {
  fetch: 'pae.fetch',
  show: 'pae.show',
  setStrips: 'pae.set-strips',
} as const;

/** The viewer part's entries (here so the plugin part names the pane it opens without loading a view). */
export const PaePlaceIds = {
  pane: 'model-archive.pane.pae',
  row: 'model-archive.row.pae',
  toolbar: 'model-archive.toolbar.pae',
  atomMenu: 'model-archive.atom-menu.pae',
} as const;

/** The hover's quality line (v5's `showTooltip`: "pLDDT: 92.3 (Very high)"). */
export const QualityLabelId = 'model-archive.quality';

/** The query symbols the loaded part registers (the residue's pLDDT, its QMEAN), by id. */
export const QualitySymbols = { plddt: 'model-archive.plddt', qmean: 'model-archive.qmean' } as const;

/** v5's selection query "Confident pLDDT (> 70)": whole residues above 70 (the loaded part's symbol). */
export const ConfidentPlddt: TargetKeyword = {
  name: 'confident-plddt',
  description: 'Residues with a pLDDT above 70 (confident)',
  expression: MS.struct.modifier.wholeResidues([
    MS.struct.generator.atomGroups({
      'residue-test': MS.core.rel.gr([Expression.Apply(Expression.Symbol(QualitySymbols.plddt)), 70]),
    }),
  ]) as unknown as TargetKeyword['expression'],
};

/** The confidence track of the sequence band (plugin › Sequence › Tracks). */
export const ConfidenceTrackId = 'model-archive.confidence';

/** The services a PAE is fetched from, by name (the row's line, the messages). */
export type PaeService = 'AlphaFold DB' | 'Model Archive';

/** `pae.fetch`: a structure's PAE from where its model says (a read, no step). */
export interface FetchArgs {
  readonly structure: Ref;
}

/**
 * `pae.show`: opens the PAE pane on a structure (none: the first that has or can fetch one), fetching it first when it
 * has none; `target` (the atom menu's) is the residue the pane puts its cursor on.
 */
export interface ShowArgs {
  readonly structure?: Ref;
  readonly target?: TargetInput;
  /** One of the model's own PAE metrics (`row.metrics`): the pane shows it. */
  readonly metric?: number;
}

/** `pae.set-strips`: the pane's confidence strips along both axes (the view's, never saved). */
export interface SetStripsArgs {
  readonly on: boolean;
}

/** A structure's PAE as the row and the pane read it (never fetched for them: `pae.fetch` and `pae.show` fetch). */
export interface PaeRow {
  /** The matrix is there: the model's own (a ModelCIF's pairwise metric) or fetched. */
  readonly has: boolean;
  /** Where a fetch would read it, while it has none. */
  readonly service?: PaeService;
  /** The id a message names: the AlphaFold DB entry, the model's entry id. */
  readonly id?: string;
  readonly fetching: boolean;
  /** The last fetch's failure, naming the service. */
  readonly error?: string;
  /** Why the read policy refuses the fetch for the person (before any press). */
  readonly refused?: string;
  /** Its residues on each side and their chains (the row's line), once it has one. */
  readonly size?: { readonly residues: number; readonly chains: number };
  /** A fetched PAE of another version than the model file's. */
  readonly note?: string;
  /** The host a fetch contacts (`alphafold.ebi.ac.uk`; an associated file's own, its address from the file). */
  readonly host?: string;
  /** The matrix's identity: a new one (another model, a refetch, another metric) is another number. */
  readonly matrix?: number;
  /** The highest error (Å), once it has one. */
  readonly max?: number;
  /** The model's own PAE metrics, when its file has several (the pane's choice), and the one shown. */
  readonly metrics?: readonly { readonly id: number; readonly name: string }[];
  readonly metric?: number;
}

/** What `pae.show` asked last: the pane follows it (the structure in its picker, the residue under its cursor). */
export interface PaeShown {
  readonly structure?: Ref;
  /** A residue's address (`A:12`) the pane's cursor goes to. */
  readonly target?: TargetInput;
  /** The matrix's index of the target's residue (its first), when it is in the matrix. */
  readonly residue?: number;
  /** Moves at each ask (a second ask of the same structure moves the cursor again). */
  readonly asked: number;
}

/** `plugin.models.ext['model-archive'].pae`. */
export interface PaeModel {
  /** Whether a structure has or can fetch a PAE (EC-222): followed, so a load or a fetch asks again (EC-40). */
  applies(structure: Ref): ReadonlyState<boolean>;
  row(structure: Ref): ReadonlyState<PaeRow>;
  /** Its matrix (read once a model), when it has one. */
  matrix(structure: Ref): PaeMatrix | undefined;
  /** The structures that have or can fetch a PAE, in the scene's order (the pane's picker, the toolbar button). */
  readonly structures: ReadonlyState<readonly Ref[]>;
  /** The pane's confidence strips (`pae.set-strips`). */
  readonly strips: ReadonlyState<boolean>;
  readonly shown: ReadonlyState<PaeShown>;
}

/** The model of a plugin whose Model Archive part is loaded; undefined before. */
export function paeModelOf(models: { readonly ext: Readonly<Record<string, object>> }): PaeModel | undefined {
  return (models.ext[ModelArchiveId] as { pae?: PaeModel } | undefined)?.pae;
}

/** The service as a person reads it: an associated file's names its host (its address is the file's). */
export const serviceName = (r: PaeRow) =>
  r.service === 'Model Archive' && r.host ? `Model Archive (${r.host})` : (r.service ?? 'the service');

/** The row's line: "149 residues · 2 chains", "Fetching from AlphaFold DB…", "Not loaded · AlphaFold DB". */
export function rowLine(r: PaeRow): string {
  if (r.fetching) return `Fetching from ${serviceName(r)}…`;
  if (r.has && r.size) {
    const { residues, chains } = r.size;
    return `${residues} residue${residues === 1 ? '' : 's'} · ${chains} chain${chains === 1 ? '' : 's'}`;
  }
  if (r.error) return `${r.service ?? 'The service'} failed`;
  return r.service ? `Not loaded · ${serviceName(r)}` : 'Not loaded';
}
