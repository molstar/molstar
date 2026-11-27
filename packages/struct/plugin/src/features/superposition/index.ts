/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The `superposition` feature (plugin › Tools › Superposition): structures superposed onto a reference (the first
// loaded unless named) by the engine's algorithms, each result the structure's conformation transform tagged with what
// it was superposed onto, how and the RMSD (the tree is the record: undo, sessions). What a structure contributes is
// its entry of `targets`, else its selection, else its first polymer chain; why one cannot is the error's message.

import { OrderedSet } from '@molstar/core/data/int/ordered-set';
import { Mat4 } from '@molstar/core/math/linear-algebra';
import { StateTransform } from '@molstar/core/state';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { QueryContext, type Structure, StructureElement, StructureSelection } from '@molstar/model/model/structure';
import { Unit } from '@molstar/model/model/structure/structure/unit';
import { alignAndSuperpose, superpose } from '@molstar/model/model/structure/structure/util/superposition';
import {
  DefaultLigandMccsOptions,
  isSingleLigandLoci,
  superposeLigandsByMccs,
} from '@molstar/model/model/structure/structure/util/superposition-ligand';
import { alignAndSuperposeWithSIFTSMapping } from '@molstar/model/model/structure/structure/util/superposition-sifts-mapping';
import { tmAlign } from '@molstar/model/model/structure/structure/util/tm-align';
import { SIFTSMapping } from '@molstar/model/props/sequence/sifts-mapping';
import type { PluginContext } from '@molstar/plugin/context';
import { trace } from '@molstar/plugin/state/queries/structure/structure';
import { polymer } from '@molstar/plugin/state/queries/structure/type';
import { TransformStructureConformation } from '@molstar/plugin/state/transforms/structure/hierarchy';
import type { Cmd } from '../../commands/table.js';
import type { StructCommand } from '../../commands/types.js';
import { Changed, cellOf, optional, Unchanged } from '../../models/scene-edit.js';
import type { Ref } from '../../models/scene-types.js';
import { codedError } from '../../reporting/errors.js';
import type { TargetInput } from '../../selection/types.js';
import type { StructFeature, StructFeatureContext } from '../../spec.js';
import { isEmptyResolution, targetRefusal } from '../selection/index.js';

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

interface Selection {
  /** The structure each target contributes: the reference first. */
  readonly structures?: readonly Ref[];
  readonly reference?: Ref;
}

type Chains = Selection & {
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

const SuperpositionTag = 'SuperpositionTransform';
const Recorded = {
  onto: 'superposed-onto:',
  method: 'superposed-by:',
  rmsd: 'superposed-rmsd:',
  at: 'superposed-at:',
} as const;
const isRecord = (t: string) => t === SuperpositionTag || Object.values(Recorded).some((p) => t.startsWith(p));
const Methods = new Set<string>(['chains', 'tm-align', 'ligands', 'atoms', 'db']);

const recordTags = (
  reference: Ref,
  method: SuperposeMethod,
  rmsd: number,
  matrix: Mat4,
  kept: readonly string[] = [],
) => [
  ...kept.filter((t) => !isRecord(t)),
  SuperpositionTag,
  `${Recorded.onto}${reference}`,
  `${Recorded.method}${method}`,
  `${Recorded.rmsd}${Number.isFinite(rmsd) ? rmsd.toFixed(3) : 'NaN'}`,
  // where it put the structure: a later move (structure.transform) by hand ends the record (see `made`)
  `${Recorded.at}${Array.from(matrix).join(',')}`,
];

type MatrixParams = { transform?: { name: string; params: { data?: Mat4; transpose?: boolean } } };

/** A structure's conformation transform cell, if it has one. */
function transformCell(engine: PluginContext, structure: Ref) {
  const state = engine.state.data;
  for (const c of state.tree.children.get(structure)?.values() ?? []) {
    const cell = state.cells.get(c);
    if (cell?.transform.transformer === TransformStructureConformation) return cell;
  }
  return undefined;
}

function currentMatrix(engine: PluginContext, structure: Ref): Mat4 {
  const t = (transformCell(engine, structure)?.transform.params as MatrixParams | undefined)?.transform;
  if (t?.name !== 'matrix' || !t.params.data) return Mat4.identity();
  const m = Mat4.clone(t.params.data);
  return t.params.transpose ? Mat4.transpose(m, m) : m;
}

/** The atoms of the first chain of `loci` (the first unit's first chain). */
function firstChain(loci: StructureElement.Loci): StructureElement.Loci {
  const first = loci.elements[0];
  if (!first || !Unit.isAtomic(first.unit)) return loci;
  const { unit, indices } = first;
  const chain = unit.chainIndex[unit.elements[OrderedSet.getAt(indices, 0)]];
  const keep: number[] = [];
  for (let i = 0, n = OrderedSet.size(indices); i < n; i++) {
    const at = OrderedSet.getAt(indices, i);
    if (unit.chainIndex[unit.elements[at]] === chain) keep.push(at);
  }
  return StructureElement.Loci(loci.structure, [{ unit, indices: OrderedSet.ofSortedArray(keep as never) }]);
}

export function superpositionCommands(ctx: StructFeatureContext): StructCommand[] {
  const { engine, targets, config } = ctx;
  const cfg = () => config.superposition;
  const dataOf = (ref: Ref) => cellOf(engine, ref).obj?.data as Structure | undefined;
  const label = (ref: Ref) => ctx.models.scene.get(ref)?.label ?? ref;
  const loaded = () => ctx.models.scene.roots.value.filter((n) => n.kind === 'structure').map((n) => n.id);

  const unusable = (what: string, ref: Ref, why: string) =>
    codedError(
      'struct.superposition.unusable',
      `${label(ref)} cannot be superposed ${what}: ${why}`,
      undefined,
      undefined,
      {
        structure: ref,
      },
    );

  /** The structures to superpose, the reference first. */
  const picked = (s: Selection, minimum = 2): Ref[] => {
    const all = s.structures?.length ? [...s.structures] : loaded();
    for (const ref of all) {
      if (ctx.models.scene.get(ref)?.kind !== 'structure') {
        throw codedError('struct.scene.not-found', `No structure '${ref}'`);
      }
    }
    if (s.reference) {
      if (ctx.models.scene.get(s.reference)?.kind !== 'structure') {
        throw codedError('struct.scene.not-found', `No structure '${s.reference}'`);
      }
      all.splice(0, all.length, s.reference, ...all.filter((r) => r !== s.reference));
    }
    if (all.length < minimum) {
      throw codedError(
        'struct.superposition.too-few',
        'Superposing needs two or more structures',
        undefined,
        undefined,
        {
          structures: all.length,
        },
      );
    }
    return all;
  };

  /** What a structure contributes: its `targets` entry, else its selection, else its first polymer chain. */
  const contribution = (ref: Ref, given: Readonly<Record<Ref, TargetInput>> | undefined, whole: boolean) => {
    const mine = (input: TargetInput) => targets.resolveLoci(input).loci.get(ref);
    if (given?.[ref] !== undefined) {
      const l = mine(given[ref]);
      if (!l || StructureElement.Loci.isEmpty(l)) throw unusable('by its target', ref, 'it selects nothing there');
      return l;
    }
    const sel = mine('selection');
    if (sel && !StructureElement.Loci.isEmpty(sel)) return sel;
    const poly = mine({ structures: [ref], select: { keyword: 'polymer' } } as TargetInput);
    if (!poly || StructureElement.Loci.isEmpty(poly)) throw unusable('by chains', ref, 'it has no polymer');
    return whole ? poly : firstChain(poly);
  };

  /** One polymer chain's atoms (CA and equivalent, or all polymer atoms). */
  const chainLoci = (ref: Ref, loci: StructureElement.Loci, traceOnly: boolean) => {
    const data = dataOf(ref)!;
    const sub = StructureElement.Loci.toStructure(loci);
    const part = StructureElement.Loci.remap(
      StructureSelection.toLociWithSourceUnits(polymer.query(new QueryContext(sub))),
      loci.structure,
    );
    if (StructureElement.Loci.isEmpty(part)) throw unusable('by chains', ref, 'its target has no polymer');
    if (part.elements.length > 1) {
      throw unusable(
        'by chains',
        ref,
        `its target is not one polymer chain (${part.elements.length} chains or copies)`,
      );
    }
    const atoms = StructureElement.Loci.remap(
      StructureSelection.toLociWithSourceUnits(
        (traceOnly ? trace : polymer).query(new QueryContext(StructureElement.Loci.toStructure(part))),
      ),
      data,
    );
    const n = StructureElement.Loci.size(atoms);
    if (n < cfg().minAtoms) {
      throw unusable(
        'by chains',
        ref,
        `${n} ${traceOnly ? 'trace ' : ''}atom${n === 1 ? '' : 's'}, ${cfg().minAtoms} are needed`,
      );
    }
    return atoms;
  };

  interface Move {
    ref: Ref;
    matrix: Mat4;
    rmsd: number;
    paired: number;
    extra?: Partial<SuperposedStructure>;
  }

  /** Writes the moves as one tree update; what moved says so. */
  const apply = async (method: SuperposeMethod, reference: Ref, moves: readonly Move[], warnings: string[]) => {
    // the reference may be moved itself: its transform leads
    const lead = currentMatrix(engine, reference);
    const leads = !Mat4.isIdentity(lead);
    const b = engine.build();
    const out: SuperposedStructure[] = [];
    let any = false;
    for (const m of moves) {
      const matrix = leads ? Mat4.mul(Mat4(), lead, m.matrix) : m.matrix;
      const moved = !Mat4.areEqual(currentMatrix(engine, m.ref), matrix, cfg().sameWithin);
      out.push({ structure: m.ref, rmsd: m.rmsd, paired: m.paired, ...m.extra, moved });
      if (!moved) continue;
      any = true;
      const params = { transform: { name: 'matrix' as const, params: { data: Mat4.clone(matrix), transpose: false } } };
      const existing = transformCell(engine, m.ref);
      if (existing) {
        b.to(existing.transform.ref).update(params);
        b.currentTree.setTags(
          existing.transform.ref,
          recordTags(reference, method, m.rmsd, matrix, existing.transform.tags),
        );
      } else {
        b.to(m.ref).insert(TransformStructureConformation, params as never, {
          tags: recordTags(reference, method, m.rmsd, matrix),
        });
      }
    }
    if (any) await b.commit();
    const how = out.map((r) => `${label(r.structure)} (RMSD ${r.rmsd.toFixed(2)} Å over ${r.paired})`).join('; ');
    const data: SuperposeResult = { method, reference, results: out, warnings };
    if (!any) return { ...Unchanged(`Already superposed onto ${label(reference)}: ${how}`), data };
    return { ...Changed(`Superposed onto ${label(reference)}: ${how}`), data };
  };

  const noRmsd = (reference: Ref) =>
    codedError('struct.superposition.failed', `The superposition onto ${label(reference)} did not converge`);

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

  const byChains: StructCommand<Chains & { alignSequences?: boolean }, SuperposeResult> = {
    ...common('chains', 'Superpose by chains'),
    id: 'superposition.by-chains',
    needs: ['loaded-structure'],
    params: () => ({
      ...selectionParams(),
      targets: targetsParam(),
      alignSequences: optional(PD.Boolean(true)),
      traceOnly: optional(PD.Boolean(true)),
    }),
    async run(args) {
      const refs = picked(args);
      const locis = refs.map((r) => chainLoci(r, contribution(r, args.targets, false), args.traceOnly ?? true));
      const results = (args.alignSequences ?? true) ? alignAndSuperpose(locis) : superpose(locis);
      const moves = results.map((r, i) => {
        if (Number.isNaN(r.rmsd)) throw noRmsd(refs[0]);
        return { ref: refs[i + 1], matrix: r.bTransform, rmsd: r.rmsd, paired: r.nAlignedElements };
      });
      return apply('chains', refs[0], moves, []);
    },
  };

  const byTmAlign: StructCommand<Chains, SuperposeResult> = {
    ...common('tm-align', 'Superpose by TM-align'),
    id: 'superposition.by-tm-align',
    // a structural alignment a person waits on holds the app (v5's overlay for TM-align and MCCS)
    holds: true,
    needs: ['loaded-structure'],
    params: () => ({ ...selectionParams(), targets: targetsParam(), traceOnly: optional(PD.Boolean(true)) }),
    async run(args) {
      const refs = picked(args);
      const locis = refs.map((r) => chainLoci(r, contribution(r, args.targets, false), args.traceOnly ?? true));
      const moves: Move[] = [];
      for (let i = 1; i < refs.length; i++) {
        const r = tmAlign(locis[0], locis[i]);
        if (r.alignedLength === 0 || Number.isNaN(r.rmsd)) {
          throw codedError(
            'struct.superposition.failed',
            `TM-align found nothing in common between ${label(refs[0])} and ${label(refs[i])}`,
          );
        }
        moves.push({
          ref: refs[i],
          matrix: r.bTransform,
          rmsd: r.rmsd,
          paired: r.alignedLength,
          extra: { tmScore: r.tmScoreA },
        });
      }
      return apply('tm-align', refs[0], moves, []);
    },
  };

  const byDatabase: StructCommand<Selection & { traceOnly?: boolean }, SuperposeResult> = {
    ...common('db', 'Superpose by UniProt'),
    id: 'superposition.by-database',
    needs: ['loaded-structure'],
    params: () => ({ ...selectionParams(), traceOnly: optional(PD.Boolean(true)) }),
    async run(args) {
      const mapped = (r: Ref) => !!dataOf(r)?.models.some((m) => SIFTSMapping.Provider.isApplicable(m));
      let refs = picked({ ...args, structures: args.structures?.length ? args.structures : undefined }, 1);
      const warnings: string[] = [];
      if (!args.structures?.length) {
        // every loaded one the mapping can place; the others are left out, and said so
        for (const r of refs.filter((x) => !mapped(x)))
          warnings.push(`${label(r)} was left out: it has no SIFTS UniProt mapping`);
        refs = refs.filter(mapped);
      }
      for (const r of refs) {
        if (!mapped(r))
          throw unusable('by UniProt', r, 'it has no SIFTS UniProt mapping (pdbx_sifts_xref_db_* in atom_site)');
      }
      if (refs.length < 2) {
        const left = warnings[0];
        throw codedError('struct.superposition.too-few', left ?? 'Superposing needs two or more structures');
      }
      const { entries, failedPairs, zeroOverlapPairs } = alignAndSuperposeWithSIFTSMapping(
        refs.map((r) => dataOf(r)!),
        { traceOnly: args.traceOnly ?? true },
      );
      for (const [i, j] of zeroOverlapPairs)
        warnings.push(`${label(refs[i])} and ${label(refs[j])} share no UniProt residues`);
      for (const [i, j] of failedPairs)
        warnings.push(`The superposition of ${label(refs[j])} onto ${label(refs[i])} failed`);
      if (!entries.length) {
        throw codedError('struct.superposition.failed', warnings.join('. ') || 'The structures share no UniProt entry');
      }
      const moves = entries.map((e) => ({
        ref: refs[e.other],
        matrix: e.transform.bTransform,
        rmsd: e.transform.rmsd,
        paired: e.transform.nAlignedElements,
      }));
      return apply('db', refs[0], moves, warnings);
    },
  };

  const byLigands: StructCommand<Selection & { targets?: Readonly<Record<Ref, TargetInput>> }, SuperposeResult> = {
    ...common('ligands', 'Superpose by ligands'),
    id: 'superposition.by-ligands',
    // MCCS: held, as TM-align
    holds: true,
    needs: ['loaded-structure'],
    params: () => ({ ...selectionParams(), targets: targetsParam() }),
    async run(args) {
      const refs = picked(args);
      const locis = refs.map((r) => {
        const given = args.targets?.[r];
        const l =
          given !== undefined ? targets.resolveLoci(given).loci.get(r) : targets.resolveLoci('selection').loci.get(r);
        if (!l || StructureElement.Loci.isEmpty(l) || !isSingleLigandLoci(l)) {
          throw unusable('by ligands', r, 'its target is not one ligand residue (select exactly one)');
        }
        return l;
      });
      const warnings: string[] = [];
      const moves: Move[] = [];
      for (let i = 1; i < refs.length; i++) {
        const r = superposeLigandsByMccs(locis[0], locis[i], DefaultLigandMccsOptions);
        if (!r) {
          warnings.push(
            `The ligands of ${label(refs[i])} and ${label(refs[0])} have too little in common to superpose`,
          );
          continue;
        }
        if (r.truncated)
          warnings.push(`The search for ${label(refs[i])} hit its time budget; the match may not be the best`);
        moves.push({
          ref: refs[i],
          matrix: r.bTransform,
          rmsd: r.rmsd,
          paired: r.atomCount,
          extra: { matched: r.method },
        });
      }
      if (!moves.length) throw codedError('struct.superposition.failed', warnings.join('. '));
      return apply('ligands', refs[0], moves, warnings);
    },
  };

  /** A structure's atoms in the order its targets name them (the elements of each, never merged: they pair in order). */
  const orderedAtoms = (ref: Ref, inputs: readonly TargetInput[]) => {
    if (ctx.models.scene.get(ref)?.kind !== 'structure')
      throw codedError('struct.scene.not-found', `No structure '${ref}'`);
    const elements: StructureElement.Loci['elements'][number][] = [];
    let structure: Structure | undefined;
    for (const input of inputs) {
      const l = targets.resolveLoci(input).loci.get(ref);
      if (!l || StructureElement.Loci.isEmpty(l)) throw unusable('by atoms', ref, 'one of its atoms selects nothing');
      structure ??= l.structure;
      elements.push(...l.elements);
    }
    return structure ? StructureElement.Loci(structure, elements) : undefined;
  };

  const byAtoms: StructCommand<
    { reference?: Ref; target?: TargetInput; atoms?: Readonly<Record<Ref, readonly TargetInput[]>> },
    SuperposeResult
  > = {
    ...common('atoms', 'Superpose by atoms'),
    id: 'superposition.by-atoms',
    needs: ['loaded-structure'],
    params: () => ({
      reference: optional(PD.Text('')),
      target: optional(PD.Value<TargetInput>('selection')),
      atoms: optional(PD.Value<Readonly<Record<Ref, readonly TargetInput[]>>>({})),
    }),
    check: (args) => targetRefusal(targets, args.target as TargetInput | undefined),
    async run(args) {
      const given = args.atoms ? Object.entries(args.atoms).filter(([, list]) => list.length > 0) : [];
      let refs: Ref[];
      let locis: StructureElement.Loci[];
      if (given.length) {
        // the picks: each structure's atoms in the order given (v5's history entries of one atom each)
        refs = given.map(([ref]) => ref);
        locis = given.map(([ref, list]) => orderedAtoms(ref, list)!);
        if (args.reference) {
          const at = refs.indexOf(args.reference);
          if (at < 0) throw unusable('by atoms', args.reference, 'it has no atoms given');
          refs.unshift(...refs.splice(at, 1));
          locis.unshift(...locis.splice(at, 1));
        }
        if (refs.length < 2)
          throw codedError('struct.superposition.too-few', 'Give the same number of atoms in two or more structures');
      } else {
        const r = targets.resolveLoci(args.target ?? 'selection');
        if (isEmptyResolution(r))
          throw codedError('struct.superposition.too-few', 'Select the same atoms in two or more structures');
        refs = loaded().filter((s) => {
          const l = r.loci.get(s);
          return !!l && !StructureElement.Loci.isEmpty(l);
        });
        if (args.reference) refs = [args.reference, ...refs.filter((s) => s !== args.reference)];
        if (refs.length < 2)
          throw codedError('struct.superposition.too-few', 'Select the same atoms in two or more structures');
        locis = refs.map((s) => r.loci.get(s)!);
      }
      const counts = locis.map((l) => StructureElement.Loci.size(l));
      if (counts.some((n) => n !== counts[0])) {
        throw codedError(
          'struct.superposition.unusable',
          `The targets have different numbers of atoms: ${refs.map((s, i) => `${label(s)} ${counts[i]}`).join(', ')}`,
          undefined,
          undefined,
          { counts },
        );
      }
      if (counts[0] < cfg().minAtoms) {
        throw codedError(
          'struct.superposition.unusable',
          `${counts[0]} atom${counts[0] === 1 ? '' : 's'} per structure: ${cfg().minAtoms} are needed`,
        );
      }
      const results = superpose(locis);
      const moves = results.map((x, i) => {
        if (Number.isNaN(x.rmsd)) throw noRmsd(refs[0]);
        return { ref: refs[i + 1], matrix: x.bTransform, rmsd: x.rmsd, paired: x.nAlignedElements };
      });
      return apply('atoms', refs[0], moves, []);
    },
  };

  /** The structures a superposition moved and that are still where it put them. */
  const made = (): SuperposedInfo[] => {
    const out: SuperposedInfo[] = [];
    for (const ref of loaded()) {
      const t = transformCell(engine, ref)?.transform;
      if (
        !t ||
        !StateTransform.hasTag(t, SuperpositionTag) ||
        Mat4.isIdentity(currentMatrix(engine, ref), cfg().sameWithin)
      )
        continue;
      const tag = (prefix: string) => t.tags?.find((x) => x.startsWith(prefix))?.slice(prefix.length);
      // moved on by hand since: no longer this superposition's (a record without a position is an older session's)
      const at = tag(Recorded.at)?.split(',').map(Number);
      if (at && !Mat4.areEqual(currentMatrix(engine, ref), Mat4.fromArray(Mat4(), at, 0), cfg().sameWithin)) continue;
      const method = tag(Recorded.method);
      const rmsd = tag(Recorded.rmsd);
      const onto = tag(Recorded.onto);
      out.push({
        structure: ref,
        ...(onto && loaded().includes(onto) ? { reference: onto } : {}),
        ...(method && Methods.has(method) ? { method: method as SuperposeMethod } : {}),
        ...(rmsd !== undefined && rmsd !== 'NaN' ? { rmsd: Number(rmsd) } : {}),
      });
    }
    return out;
  };

  const list: StructCommand<
    object,
    readonly { structure: Ref; rmsd: number; reference?: Ref; method?: SuperposeMethod }[]
  > = {
    id: 'superposition.list',
    title: 'List the superpositions',
    category: 'Superposition',
    effect: 'read',
    safe: true,
    async run() {
      const data = made().map((m) => ({ ...m, rmsd: m.rmsd ?? Number.NaN }));
      return { data, message: `${data.length} structure${data.length === 1 ? '' : 's'} superposed` };
    },
  };

  const remove: StructCommand<{ structure?: Ref }> = {
    id: 'superposition.remove',
    needs: ['loaded-structure'],
    title: 'Remove a superposition',
    category: 'Superposition',
    effect: 'commit',
    params: () => ({ structure: optional(PD.Text('')) }),
    async run(args) {
      const all = made();
      if (args.structure !== undefined && ctx.models.scene.get(args.structure)?.kind !== 'structure') {
        throw codedError('struct.scene.not-found', `No structure '${args.structure}'`);
      }
      const doomed = args.structure ? all.filter((m) => m.structure === args.structure) : all;
      if (!doomed.length)
        return Unchanged(
          args.structure ? `'${label(args.structure)}' is not superposed` : 'No structure is superposed',
        );
      const b = engine.build();
      for (const m of doomed) {
        const cell = transformCell(engine, m.structure)!;
        b.to(cell.transform.ref).update({
          transform: { name: 'matrix', params: { data: Mat4.identity(), transpose: false } },
        } as never);
        b.currentTree.setTags(
          cell.transform.ref,
          (cell.transform.tags ?? []).filter((t) => !isRecord(t)),
        );
      }
      await b.commit();
      return Changed(
        `Put ${doomed.map((m) => label(m.structure)).join(', ')} back where ${doomed.length === 1 ? 'it was' : 'they were'} loaded`,
      );
    },
  };

  return [byChains, byTmAlign, byDatabase, byLigands, byAtoms, remove, list];
}

export const Superposition: StructFeature = {
  id: 'superposition',
  title: 'Superposition',
  depends: ['selection', 'structure'],
  commands: superpositionCommands,
};
