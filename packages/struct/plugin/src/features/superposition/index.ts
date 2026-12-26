/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The `superposition` feature (plugin › Tools › Superposition): structures superposed onto a reference (the first
// loaded unless named) by the engine's algorithms, each result the structure's conformation transform tagged with what
// it was superposed onto, how and the RMSD (the tree is the record: undo, sessions). What a structure contributes is
// its entry of `targets`, else its selection (one with a polymer), else its polymer, of which the two chains that align
// best are taken; why one cannot is the error's message.

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { lazyCommands } from '../../commands/lazy.js';
import type { Cmd } from '../../commands/table.js';
import type { StructCommand } from '../../commands/types.js';
import { optional } from '../../models/scene-edit.js';
import type { Ref } from '../../models/scene-types.js';
import type { TargetInput } from '../../selection/types.js';
import type { StructFeature, StructFeatureContext } from '../../spec.js';
import { targetRefusal } from '../selection/index.js';
import { superposedNow } from './record.js';

export type { SuperpositionConfig } from './config.js';
export { SuperpositionConfigDefaults } from './config.js';

export type SuperposeMethod = 'chains' | 'tm-align' | 'ligands' | 'atoms' | 'db';

/** What one superposed structure got. */
export interface SuperposedStructure {
  readonly structure: Ref;
  /** Å, over all atoms the method paired, as they lie. */
  readonly rmsd: number;
  /** Atoms (residues for TM-align) paired. */
  readonly paired: number;
  /** The pairs over 2 Å dropped in rounds (ChimeraX's rule), the fit of the rest: what papers quote. None: too few are left. */
  readonly pruned?: { readonly rmsd: number; readonly paired: number };
  /** By the length of the reference's chain: small where that is much the longer. */
  readonly tmScore?: number;
  /** By the length of the structure's own chain. */
  readonly tmScoreOwn?: number;
  /** The chains that were paired, by the author's names (by chains and TM-align). */
  readonly chains?: { readonly own: string; readonly reference: string };
  readonly matched?: 'atom-name' | 'mccs';
  /** False: it already was there. */
  readonly moved: boolean;
}

export interface SuperposeResult {
  readonly method: SuperposeMethod;
  readonly reference: Ref;
  readonly results: readonly SuperposedStructure[];
  /** What was left out or passed over, and why; the message says the first. */
  readonly warnings: readonly string[];
}

/** One structure on the reference, both as they were loaded: where it would go. */
export interface MeasuredSuperposition extends Omit<SuperposedStructure, 'moved'> {
  /** From its coordinates as loaded to the reference's as loaded: 16 numbers, a column after the other. */
  readonly matrix: readonly number[];
}

export interface SuperpositionMeasured {
  readonly method: SuperposeMethod;
  readonly reference: Ref;
  readonly results: readonly MeasuredSuperposition[];
  readonly warnings: readonly string[];
}

export type MeasureSuperpositionArgs = Chains &
  FitOption & {
    /** Default `chains`. */
    by?: SuperposeMethod;
    alignSequences?: boolean;
    /** Of `by: 'atoms'`: each structure's atoms, paired in order. */
    atoms?: Readonly<Record<Ref, readonly TargetInput[]>>;
  };

export interface SuperposedInfo {
  readonly structure: Ref;
  readonly reference?: Ref;
  readonly method?: SuperposeMethod;
  /** Of when it was superposed. */
  readonly rmsd?: number;
  /** Its pairs and its pruned fit; none: too few were left, or an older session's record. */
  readonly paired?: number;
  readonly pruned?: SuperposedStructure['pruned'];
  /** Whether it still lies on the reference as it was put: false once either was moved since. */
  readonly fits: boolean;
}

export interface Selection {
  /** The structure each target contributes: the reference first. */
  readonly structures?: readonly Ref[];
  readonly reference?: Ref;
}

export interface FitOption {
  /** Which fit places the structure: over `all` pairs (default), or the `pruned` one. */
  readonly fit?: 'all' | 'pruned';
}

export type Chains = Selection & {
  /** What a structure contributes, by its ref; default its selection (one chain), else its polymer. Of several chains the two that align best are taken. */
  targets?: Readonly<Record<Ref, TargetInput>>;
  traceOnly?: boolean;
};

declare module '../../commands/table.js' {
  interface StructCommandTable {
    'superposition.by-chains': Cmd<Chains & FitOption & { alignSequences?: boolean }, SuperposeResult>;
    'superposition.by-tm-align': Cmd<Chains & FitOption, SuperposeResult>;
    'superposition.by-database': Cmd<Selection & FitOption & { traceOnly?: boolean }, SuperposeResult>;
    'superposition.by-ligands': Cmd<
      Selection & FitOption & { targets?: Readonly<Record<Ref, TargetInput>> },
      SuperposeResult
    >;
    /**
     * The same number of atoms in each structure, paired in order: `atoms` (each structure's atoms in the order given:
     * the picks), else `target` (default the selection) in each structure it selects in.
     */
    'superposition.by-atoms': Cmd<
      FitOption & { reference?: Ref; target?: TargetInput; atoms?: Readonly<Record<Ref, readonly TargetInput[]>> },
      SuperposeResult
    >;
    /**
     * How well structures fit and where each would go, nothing moved: from the coordinates as loaded. Reads its
     * arguments alone, never the selection: a structure without a target gives its polymer.
     */
    'superposition.measure': Cmd<MeasureSuperpositionArgs, SuperpositionMeasured>;
    /** `structure`: that one back where it was loaded; none: every superposed one (Clear all). */
    'superposition.remove': Cmd<{ structure?: Ref }>;
    'superposition.list': Cmd<Record<never, never>, readonly (SuperposedInfo & { readonly rmsd: number })[]>;
  }
}

const Methods: [SuperposeMethod, string][] = [
  ['chains', 'Chains'],
  ['tm-align', 'TM-align'],
  ['ligands', 'Ligands'],
  ['atoms', 'Atoms'],
  ['db', 'UniProt'],
];

/** The commands: their definitions and the list here, the other runs a chunk (`run.ts`, plugin › Commands › Lazy). */
export function superpositionCommands(ctx: StructFeatureContext): StructCommand[] {
  const { targets } = ctx;
  const common = (method: SuperposeMethod, title: string) => ({
    id: `superposition.by-${method === 'tm-align' ? 'tm-align' : method === 'db' ? 'database' : method}`,
    title,
    category: 'Superposition',
    effect: 'commit' as const,
  });

  const selectionParams = () => ({
    reference: optional(PD.Text('')),
    structures: optional(PD.Value<readonly Ref[]>([])),
  });
  const fitParam = () => ({
    fit: optional(
      PD.Select<'all' | 'pruned'>('all', [
        ['all', 'All pairs'],
        ['pruned', 'Without the far pairs'],
      ]),
    ),
  });
  const targetsParam = () => optional(PD.Value<Readonly<Record<Ref, TargetInput>>>({}));

  const list: StructCommand<Record<string, never>, SuperposedInfo[]> = {
    id: 'superposition.list',
    title: 'List the superpositions',
    category: 'Superposition',
    effect: 'read',
    safe: true,
    async run() {
      const data = superposedNow(ctx).map((m) => ({ ...m, rmsd: m.rmsd ?? Number.NaN }));
      const off = data.filter((m) => !m.fits).length;
      const said = `${data.length} structure${data.length === 1 ? '' : 's'} superposed`;
      return { data, message: off ? `${said}, ${off} moved off its reference since` : said };
    },
  };

  const lazy = lazyCommands(
    [
      {
        ...common('chains', 'Superpose by chains'),
        id: 'superposition.by-chains',
        needs: ['loaded-structure'],
        params: () => ({
          ...selectionParams(),
          ...fitParam(),
          targets: targetsParam(),
          alignSequences: optional(PD.Boolean(true)),
          traceOnly: optional(PD.Boolean(true)),
        }),
      },
      {
        ...common('tm-align', 'Superpose by TM-align'),
        id: 'superposition.by-tm-align',
        // a structural alignment a person waits on holds the app (v5's overlay for TM-align and MCCS)
        holds: true,
        needs: ['loaded-structure'],
        params: () => ({
          ...selectionParams(),
          ...fitParam(),
          targets: targetsParam(),
          traceOnly: optional(PD.Boolean(true)),
        }),
      },
      {
        ...common('db', 'Superpose by UniProt'),
        id: 'superposition.by-database',
        needs: ['loaded-structure'],
        params: () => ({ ...selectionParams(), ...fitParam(), traceOnly: optional(PD.Boolean(true)) }),
      },
      {
        ...common('ligands', 'Superpose by ligands'),
        id: 'superposition.by-ligands',
        // MCCS: held, as TM-align
        holds: true,
        needs: ['loaded-structure'],
        params: () => ({ ...selectionParams(), ...fitParam(), targets: targetsParam() }),
      },
      {
        ...common('atoms', 'Superpose by atoms'),
        id: 'superposition.by-atoms',
        needs: ['loaded-structure'],
        params: () => ({
          reference: optional(PD.Text('')),
          ...fitParam(),
          target: optional(PD.Value<TargetInput>('selection')),
          atoms: optional(PD.Value<Readonly<Record<Ref, readonly TargetInput[]>>>({})),
        }),
        check: (args) => targetRefusal(targets, args.target as TargetInput | undefined),
      },
      {
        id: 'superposition.measure',
        title: 'Measure a superposition',
        category: 'Superposition',
        effect: 'read',
        needs: ['loaded-structure'],
        params: () => ({
          by: optional(PD.Select<SuperposeMethod>('chains', Methods)),
          ...selectionParams(),
          ...fitParam(),
          targets: targetsParam(),
          alignSequences: optional(PD.Boolean(true)),
          traceOnly: optional(PD.Boolean(true)),
          atoms: optional(PD.Value<Readonly<Record<Ref, readonly TargetInput[]>>>({})),
        }),
      },
      {
        id: 'superposition.remove',
        needs: ['loaded-structure'],
        title: 'Remove a superposition',
        category: 'Superposition',
        effect: 'commit',
        params: () => ({ structure: optional(PD.Text('')) }),
      },
    ],
    () => import('./run.js'),
    (m) => m.superpositionRuns(ctx),
  );
  return [...lazy, list];
}

export const Superposition: StructFeature = {
  id: 'superposition',
  title: 'Superposition',
  depends: ['selection', 'structure'],
  commands: superpositionCommands,
};
