/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The `superposition` feature (plugin › Tools › Superposition): structures superposed onto a reference (the first
// loaded unless named) by the engine's algorithms, each result the structure's conformation transform tagged with what
// it was superposed onto, how and the RMSD (the tree is the record: undo, sessions). What a structure contributes is
// its entry of `targets`, else its selection, else its first polymer chain; why one cannot is the error's message.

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
  /** Å, over the atoms the method paired. */
  readonly rmsd: number;
  /** Atoms (residues for TM-align) paired. */
  readonly paired: number;
  readonly tmScore?: number;
  readonly matched?: 'atom-name' | 'mccs';
  /** False: it already was there. */
  readonly moved: boolean;
}

export interface SuperposeResult {
  readonly method: SuperposeMethod;
  readonly reference: Ref;
  readonly results: readonly SuperposedStructure[];
  /** What was left out, and why. */
  readonly warnings: readonly string[];
}

export interface SuperposedInfo {
  readonly structure: Ref;
  readonly reference?: Ref;
  readonly method?: SuperposeMethod;
  readonly rmsd?: number;
}

export interface Selection {
  /** The structure each target contributes: the reference first. */
  readonly structures?: readonly Ref[];
  readonly reference?: Ref;
}

export type Chains = Selection & {
  /** What a structure contributes, by its ref; default its selection, else its first polymer chain. */
  targets?: Readonly<Record<Ref, TargetInput>>;
  traceOnly?: boolean;
};

declare module '../../commands/table.js' {
  interface StructCommandTable {
    'superposition.by-chains': Cmd<Chains & { alignSequences?: boolean }, SuperposeResult>;
    'superposition.by-tm-align': Cmd<Chains, SuperposeResult>;
    'superposition.by-database': Cmd<Selection & { traceOnly?: boolean }, SuperposeResult>;
    'superposition.by-ligands': Cmd<Selection & { targets?: Readonly<Record<Ref, TargetInput>> }, SuperposeResult>;
    /**
     * The same number of atoms in each structure, paired in order: `atoms` (each structure's atoms in the order given:
     * the picks), else `target` (default the selection) in each structure it selects in.
     */
    'superposition.by-atoms': Cmd<
      { reference?: Ref; target?: TargetInput; atoms?: Readonly<Record<Ref, readonly TargetInput[]>> },
      SuperposeResult
    >;
    /** `structure`: that one back where it was loaded; none: every superposed one (Clear all). */
    'superposition.remove': Cmd<{ structure?: Ref }>;
    'superposition.list': Cmd<
      Record<never, never>,
      readonly { structure: Ref; rmsd: number; reference?: Ref; method?: SuperposeMethod }[]
    >;
  }
}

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
  const targetsParam = () => optional(PD.Value<Readonly<Record<Ref, TargetInput>>>({}));

  const list: StructCommand<Record<string, never>, SuperposedInfo[]> = {
    id: 'superposition.list',
    title: 'List the superpositions',
    category: 'Superposition',
    effect: 'read',
    safe: true,
    async run() {
      const data = superposedNow(ctx).map((m) => ({ ...m, rmsd: m.rmsd ?? Number.NaN }));
      return { data, message: `${data.length} structure${data.length === 1 ? '' : 's'} superposed` };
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
        params: () => ({ ...selectionParams(), targets: targetsParam(), traceOnly: optional(PD.Boolean(true)) }),
      },
      {
        ...common('db', 'Superpose by UniProt'),
        id: 'superposition.by-database',
        needs: ['loaded-structure'],
        params: () => ({ ...selectionParams(), traceOnly: optional(PD.Boolean(true)) }),
      },
      {
        ...common('ligands', 'Superpose by ligands'),
        id: 'superposition.by-ligands',
        // MCCS: held, as TM-align
        holds: true,
        needs: ['loaded-structure'],
        params: () => ({ ...selectionParams(), targets: targetsParam() }),
      },
      {
        ...common('atoms', 'Superpose by atoms'),
        id: 'superposition.by-atoms',
        needs: ['loaded-structure'],
        params: () => ({
          reference: optional(PD.Text('')),
          target: optional(PD.Value<TargetInput>('selection')),
          atoms: optional(PD.Value<Readonly<Record<Ref, readonly TargetInput[]>>>({})),
        }),
        check: (args) => targetRefusal(targets, args.target as TargetInput | undefined),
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
