/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The superpositions' runs (plugin › Tools › Superposition), a chunk of their own with the algorithms they compute with
// (alignments, TM-align, the ligands' common substructure): their stubs are in `index.ts`.

import { OrderedSet } from '@molstar/core/data/int/ordered-set';
import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import { QueryContext, type Structure, StructureElement, StructureSelection } from '@molstar/model/model/structure';
import { Unit } from '@molstar/model/model/structure/structure/unit';
import {
  alignAndSuperpose,
  getPositionTable,
  superpose,
} from '@molstar/model/model/structure/structure/util/superposition';
import {
  DefaultLigandMccsOptions,
  isSingleLigandLoci,
  superposeLigandsByMccs,
} from '@molstar/model/model/structure/structure/util/superposition-ligand';
import { alignAndSuperposeWithSIFTSMapping } from '@molstar/model/model/structure/structure/util/superposition-sifts-mapping';
import { tmAlign } from '@molstar/model/model/structure/structure/util/tm-align';
import { SIFTSMapping } from '@molstar/model/props/sequence/sifts-mapping';
import { trace } from '@molstar/engine/state/queries/structure/structure';
import { polymer } from '@molstar/engine/state/queries/structure/type';
import { placementOfNode, writePlacement } from '../../engine/decorators.js';
import { structuresThatCame } from '../../models/scene-current.js';
import { Changed, cellOf, Unchanged } from '../../models/scene-edit.js';
import type { ElementIndex } from '@molstar/model/model/structure/model/indexing';
import type { Ref } from '../../models/scene-types.js';
import { codedError } from '../../reporting/errors.js';
import type { TargetInput } from '../../selection/types.js';
import type { StructFeatureContext } from '../../spec.js';
import { isEmptyResolution } from '../selection/index.js';
import type { CommandRuns } from '../../commands/lazy.js';
import { bestChains, chainNameOf, kindOf } from './chains.js';
import { type Pairs, prunedFit, rmsdOf } from './prune.js';
import { isRecord, Recorded, SuperpositionTag, superposedNow } from './record.js';
import type {
  Chains,
  FitOption,
  MeasureSuperpositionArgs,
  Selection,
  SuperposeMethod,
  SuperposedStructure,
  SuperposeResult,
  SuperpositionMeasured,
} from './index.js';
import { rmsdWords } from './words.js';

/** What a run's message says of its warnings: the first, and how many more its result has. */
const warningTail = (warnings: readonly string[]) =>
  warnings.length ? `. ${warnings[0]}${warnings.length > 1 ? ` (and ${warnings.length - 1} more)` : ''}` : '';

const recordTags = (
  reference: Ref,
  method: SuperposeMethod,
  { rmsd, paired, pruned }: Pick<SuperposedStructure, 'rmsd' | 'paired' | 'pruned'>,
  matrix: Mat4,
  lead: Mat4,
  kept: readonly string[] = [],
) => [
  ...kept.filter((t) => !isRecord(t)),
  SuperpositionTag,
  `${Recorded.onto}${reference}`,
  `${Recorded.method}${method}`,
  `${Recorded.rmsd}${Number.isFinite(rmsd) ? rmsd.toFixed(3) : 'NaN'}`,
  ...(pruned ? [`${Recorded.pruned}${pruned.rmsd.toFixed(3)},${pruned.paired},${paired}`] : []),
  // where it put the structure, and where the reference was: whether it still lies there (see `superposedNow`)
  `${Recorded.at}${Array.from(matrix).join(',')}`,
  `${Recorded.from}${Array.from(lead).join(',')}`,
];

/** Whether a structure without a target contributes its polymer, whatever is selected. */
interface SaidOnly {
  saidOnly?: true;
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

/** Within how much of a line (Å) atoms lie on it. */
const OnLine = 0.1;

/** Whether the atoms of `loci` lie on one point or one line: a fit of them leaves a turn open. */
function lyingOn(loci: StructureElement.Loci): 'point' | 'line' | undefined {
  const at: Vec3[] = [];
  StructureElement.Loci.forEachLocation(loci, ({ unit, element }) => {
    at.push(unit.conformation.position(element, Vec3()));
  });
  const [first] = at;
  const far = at.reduce((p, q) => (Vec3.squaredDistance(first, q) > Vec3.squaredDistance(first, p) ? q : p), first);
  const axis = Vec3.sub(Vec3(), far, first);
  const length = Vec3.magnitude(axis);
  if (length < OnLine) return 'point';
  const off = (p: Vec3) => Vec3.magnitude(Vec3.cross(Vec3(), Vec3.sub(Vec3(), p, first), axis)) / length;
  return at.every((p) => off(p) < OnLine) ? 'line' : undefined;
}

export function superpositionRuns(ctx: StructFeatureContext): CommandRuns {
  const { engine, targets, config } = ctx;
  const cfg = () => config.superposition;
  const dataOf = (ref: Ref) => cellOf(engine, ref).obj?.data as Structure | undefined;
  /** Its name; with its number before it where another is called the same: `#1 1CBS`. */
  const label = (ref: Ref) => {
    const { scene } = ctx.models;
    const name = scene.get(ref)?.label ?? ref;
    const isShared = scene.roots.value.filter((n) => n.kind === 'structure' && n.label === name).length > 1;
    const number = isShared ? scene.numberOf(ref) : undefined;
    return number ? `#${number} ${name}` : name;
  };
  const loaded = () => [...structuresThatCame(ctx.models.scene)];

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

  const polymerOf = (loci: StructureElement.Loci) =>
    StructureElement.Loci.remap(
      StructureSelection.toLociWithSourceUnits(
        polymer.query(new QueryContext(StructureElement.Loci.toStructure(loci))),
      ),
      loci.structure,
    );

  /** What `input` is in a structure: a text that names none is of this one, whichever are current. */
  const inside = (ref: Ref, input: TargetInput) => {
    const target = targets.readInput(input);
    return targets.resolveLoci(target.structures ? target : { ...target, structures: [ref] }).loci.get(ref);
  };

  /**
   * What a structure contributes: its `targets` entry, else its selection (not where `saidOnly`), else its polymer. A
   * selection with no polymer (a ligand picked for something else) is passed over, which `warnings` says; a target
   * never is. `isOne`: a selection is one chain, as it was picked; of anything else the pair that aligns best is taken.
   */
  const contribution = (
    ref: Ref,
    { targets: given, saidOnly }: Pick<Chains, 'targets'> & SaidOnly,
    warnings: string[],
  ): { loci: StructureElement.Loci; isOne?: true } => {
    const mine = (input: TargetInput) => inside(ref, input);
    if (given?.[ref] !== undefined) {
      const l = mine(given[ref]);
      if (!l || StructureElement.Loci.isEmpty(l)) throw unusable('by its target', ref, 'it selects nothing there');
      return { loci: l };
    }
    const sel = saidOnly ? undefined : mine('selection');
    const selected = !!sel && !StructureElement.Loci.isEmpty(sel);
    if (selected && !StructureElement.Loci.isEmpty(polymerOf(sel))) return { loci: sel, isOne: true };
    const poly = mine({ structures: [ref], select: { keyword: 'polymer' } } as TargetInput);
    if (!poly || StructureElement.Loci.isEmpty(poly)) throw unusable('by chains', ref, 'it has no polymer');
    if (selected) warnings.push(`The selection in ${label(ref)} has no polymer: its polymer was used`);
    return { loci: poly };
  };

  /** One polymer chain's atoms (CA and equivalent, or all polymer atoms). */
  const chainLoci = (ref: Ref, loci: StructureElement.Loci, traceOnly: boolean) => {
    const data = dataOf(ref)!;
    const part = polymerOf(loci);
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

  /**
   * Each structure's chain and the reference's it goes on, the traces ready to be paired. Where either gives several,
   * they are the two that align best (`bestChains`); a protein never goes on a nucleic acid.
   */
  const chainPairs = (refs: readonly Ref[], args: Chains & SaidOnly, warnings: string[]) => {
    const [reference, ...others] = refs.map((ref) => {
      const { loci, isOne } = contribution(ref, args, warnings);
      const part = polymerOf(loci);
      if (StructureElement.Loci.isEmpty(part)) throw unusable('by chains', ref, 'its target has no polymer');
      return { ref, part, isOne };
    });
    const trace = (ref: Ref, loci: StructureElement.Loci) => chainLoci(ref, loci, args.traceOnly ?? true);
    return others.map((it) => {
      const isSeveral = [reference, it].some((s) => !s.isOne && s.part.elements.length > 1);
      const isRefused = [reference, it].some((s) => s.isOne && s.part.elements.length > 1);
      const best = isSeveral && !isRefused ? bestChains(reference.part, it.part) : undefined;
      const [a, b] = best
        ? [best.reference, best.moved]
        : [reference.part, it.part].map(isSeveral && !isRefused ? firstChain : (l) => l);
      const [on, own] = [trace(reference.ref, a), trace(it.ref, b)];
      const [there, here] = [kindOf(on), kindOf(own)];
      if (there && here && there !== here)
        throw unusable('by chains', it.ref, `it has a ${here} there, and ${label(reference.ref)} a ${there}`);
      return { ref: it.ref, on, own, chains: { own: chainNameOf(own), reference: chainNameOf(on) } };
    });
  };

  interface Move {
    ref: Ref;
    matrix: Mat4;
    rmsd: number;
    paired: number;
    pruned?: SuperposedStructure['pruned'];
    extra?: Partial<SuperposedStructure>;
  }

  /** What is told of how a move fits. */
  const numbersOf = ({ rmsd, paired, pruned, extra }: Move) => ({
    rmsd,
    paired,
    ...(pruned ? { pruned } : {}),
    ...extra,
  });

  /** What a method found, from the coordinates as loaded: nothing is written. */
  interface Measured {
    method: SuperposeMethod;
    reference: Ref;
    moves: readonly Move[];
    warnings: string[];
  }

  /**
   * `m` with its pruned fit beside, and where that is asked for, placed by it: then `rmsd` is of all pairs as they lie.
   */
  const fitted = (m: Move, pairs: Pairs, { fit = 'all' }: FitOption, warnings: string[]): Move => {
    const found = prunedFit(pairs);
    if (!found) {
      if (fit === 'pruned') warnings.push(`${label(m.ref)} was placed by all pairs: too few lie within 2 Å`);
      return m;
    }
    const { matrix, ...pruned } = found;
    return { ...m, pruned, ...(fit === 'pruned' ? { matrix, rmsd: rmsdOf(pairs, matrix) } : {}) };
  };

  /** "2OCJ, chain A on chain B (RMSD 0.42 Å over 193 of 196, 0.97 Å over all)". */
  const fitWords = ({ structure, chains, ...fit }: Omit<SuperposedStructure, 'moved'>) =>
    `${label(structure)}${chains ? `, chain ${chains.own} on chain ${chains.reference}` : ''} (${rmsdWords(fit)})`;

  /** Writes the moves as one tree update; what moved says so. */
  const apply = async ({ method, reference, moves, warnings }: Measured) => {
    // the reference may be moved itself: its transform leads
    const lead = placementOfNode(engine, reference).matrix;
    const leads = !Mat4.isIdentity(lead);
    const b = engine.build();
    const out: SuperposedStructure[] = [];
    let any = false;
    for (const m of moves) {
      const matrix = leads ? Mat4.mul(Mat4(), lead, m.matrix) : m.matrix;
      const moved = !Mat4.areEqual(placementOfNode(engine, m.ref).matrix, matrix, cfg().sameWithin);
      out.push({ structure: m.ref, ...numbersOf(m), moved });
      if (!moved) continue;
      any = true;
      writePlacement(b, engine, m.ref, matrix, {
        tags: (kept) => recordTags(reference, method, m, matrix, lead, kept),
      });
    }
    if (any) await b.commit();
    const how = out.map(fitWords).join('; ');
    const data: SuperposeResult = { method, reference, results: out, warnings };
    const said = `${label(reference)}: ${how}${warningTail(warnings)}`;
    if (!any) return { ...Unchanged(`Already superposed onto ${said}`), data };
    return { ...Changed(`Superposed onto ${said}`), data };
  };

  const noRmsd = (reference: Ref) =>
    codedError('struct.superposition.failed', `The superposition onto ${label(reference)} did not converge`);

  const byChains = (args: Chains & SaidOnly & FitOption & { alignSequences?: boolean }): Measured => {
    const refs = picked(args);
    const warnings: string[] = [];
    /** Residue by residue in order. */
    const inOrder = (locis: [StructureElement.Loci, StructureElement.Loci]) => {
      const n = Math.min(...locis.map((l) => StructureElement.Loci.size(l)));
      const [a, b] = locis.map((l) => getPositionTable(l, n));
      return superpose(locis).map((r) => ({ ...r, positions: { a, b } }));
    };
    const fit = (args.alignSequences ?? true) ? alignAndSuperpose : inOrder;
    const moves = chainPairs(refs, args, warnings).map(({ ref, on, own, chains }) => {
      const [r] = fit([on, own]);
      if (Number.isNaN(r.rmsd)) throw noRmsd(refs[0]);
      const move = { ref, matrix: r.bTransform, rmsd: r.rmsd, paired: r.nAlignedElements, extra: { chains } };
      return fitted(move, r.positions, args, warnings);
    });
    return { method: 'chains', reference: refs[0], moves, warnings };
  };

  const byTmAlign = (args: Chains & SaidOnly & FitOption): Measured => {
    const refs = picked(args);
    const warnings: string[] = [];
    const moves: Move[] = [];
    for (const { ref, on, own, chains } of chainPairs(refs, args, warnings)) {
      const r = tmAlign(on, own);
      if (r.alignedLength === 0 || Number.isNaN(r.rmsd)) {
        throw codedError(
          'struct.superposition.failed',
          `TM-align found nothing in common between ${label(refs[0])} and ${label(ref)}`,
        );
      }
      const move = {
        ref,
        matrix: r.bTransform,
        rmsd: r.rmsd,
        paired: r.alignedLength,
        extra: { tmScore: r.tmScoreA, tmScoreOwn: r.tmScoreB, chains },
      };
      const at = (l: StructureElement.Loci, indices: ArrayLike<number>) => {
        const all = getPositionTable(l, StructureElement.Loci.size(l));
        const of = (values: ArrayLike<number>) => Array.from(indices, (i) => values[i]);
        return { x: of(all.x), y: of(all.y), z: of(all.z) };
      };
      moves.push(fitted(move, { a: at(on, r.alignmentA), b: at(own, r.alignmentB) }, args, warnings));
    }
    return { method: 'tm-align', reference: refs[0], moves, warnings };
  };

  const byDatabase = (args: Selection & FitOption & { traceOnly?: boolean }): Measured => {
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
    const moves = entries.map(({ other, transform: t, positions }) => {
      const move = { ref: refs[other], matrix: t.bTransform, rmsd: t.rmsd, paired: t.nAlignedElements };
      return fitted(move, positions, args, warnings);
    });
    return { method: 'db', reference: refs[0], moves, warnings };
  };

  const byLigands = (args: Selection & FitOption & { targets?: Readonly<Record<Ref, TargetInput>> }): Measured => {
    const refs = picked(args);
    const locis = refs.map((r) => {
      const given = args.targets?.[r];
      const l = inside(r, given ?? 'selection');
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
        warnings.push(`The ligands of ${label(refs[i])} and ${label(refs[0])} have too little in common to superpose`);
        continue;
      }
      if (r.truncated)
        warnings.push(`The search for ${label(refs[i])} hit its time budget; the match may not be the best`);
      const move = {
        ref: refs[i],
        matrix: r.bTransform,
        rmsd: r.rmsd,
        paired: r.atomCount,
        extra: { matched: r.method },
      };
      const at = (l: StructureElement.Loci, elements: ArrayLike<ElementIndex>) => {
        const c = l.elements[0].unit.conformation;
        const all = Array.from(elements);
        return { x: all.map((e) => c.x(e)), y: all.map((e) => c.y(e)), z: all.map((e) => c.z(e)) };
      };
      const pairs = { a: at(locis[0], r.referenceElements), b: at(locis[i], r.targetElements) };
      moves.push(fitted(move, pairs, args, warnings));
    }
    if (!moves.length) throw codedError('struct.superposition.failed', warnings.join('. '));
    return { method: 'ligands', reference: refs[0], moves, warnings };
  };

  /** A structure's atoms in the order its targets name them (the elements of each, never merged: they pair in order). */
  const orderedAtoms = (ref: Ref, inputs: readonly TargetInput[]) => {
    if (ctx.models.scene.get(ref)?.kind !== 'structure')
      throw codedError('struct.scene.not-found', `No structure '${ref}'`);
    const elements: StructureElement.Loci['elements'][number][] = [];
    let structure: Structure | undefined;
    for (const input of inputs) {
      const l = inside(ref, input);
      if (!l || StructureElement.Loci.isEmpty(l)) throw unusable('by atoms', ref, 'one of its atoms selects nothing');
      structure ??= l.structure;
      elements.push(...l.elements);
    }
    return structure ? StructureElement.Loci(structure, elements) : undefined;
  };

  const byAtoms = (args: {
    reference?: Ref;
    target?: TargetInput;
    atoms?: Readonly<Record<Ref, readonly TargetInput[]>>;
    fit?: FitOption['fit'];
  }): Measured => {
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
    for (const [i, l] of locis.entries()) {
      const flat = lyingOn(l);
      if (flat)
        throw unusable('by atoms', refs[i], `its atoms lie on one ${flat}, which does not say how it is turned`);
    }
    const warnings: string[] = [];
    const [a, ...others] = locis.map((l) => getPositionTable(l, counts[0]));
    const moves = superpose(locis).map((x, i) => {
      if (Number.isNaN(x.rmsd)) throw noRmsd(refs[0]);
      const move = { ref: refs[i + 1], matrix: x.bTransform, rmsd: x.rmsd, paired: x.nAlignedElements };
      return fitted(move, { a, b: others[i] }, args, warnings);
    });
    return { method: 'atoms', reference: refs[0], moves, warnings };
  };

  const measure = async ({ by = 'chains', ...args }: MeasureSuperpositionArgs) => {
    // (what a person selected is no part of the question)
    const said = { ...args, saidOnly: true as const };
    if (by === 'atoms' && !args.atoms)
      throw codedError('struct.superposition.too-few', 'Give the same number of atoms in two or more structures');
    if (by === 'ligands') {
      const without = picked(args).find((r) => args.targets?.[r] === undefined);
      if (without) throw unusable('by ligands', without, 'it has no target: name one ligand residue');
    }
    const found =
      by === 'tm-align'
        ? byTmAlign(said)
        : by === 'db'
          ? byDatabase(args)
          : by === 'ligands'
            ? byLigands(args)
            : by === 'atoms'
              ? byAtoms(args)
              : byChains(said);
    const { method, reference, moves, warnings } = found;
    const results = moves.map((m) => ({ structure: m.ref, matrix: Array.from(m.matrix), ...numbersOf(m) }));
    const how = results.map(fitWords).join('; ');
    const data: SuperpositionMeasured = { method, reference, results, warnings };
    return { data, message: `On ${label(reference)}: ${how}${warningTail(warnings)}` };
  };

  const remove = async (args: { structure?: Ref }) => {
    const all = superposedNow(ctx);
    if (args.structure !== undefined && ctx.models.scene.get(args.structure)?.kind !== 'structure') {
      throw codedError('struct.scene.not-found', `No structure '${args.structure}'`);
    }
    const doomed = args.structure ? all.filter((m) => m.structure === args.structure) : all;
    if (!doomed.length)
      return Unchanged(args.structure ? `'${label(args.structure)}' is not superposed` : 'No structure is superposed');
    const b = engine.build();
    for (const m of doomed) {
      writePlacement(b, engine, m.structure, 'loaded', { tags: (kept) => kept.filter((t) => !isRecord(t)) });
    }
    await b.commit();
    return Changed(
      `Put ${doomed.map((m) => label(m.structure)).join(', ')} back where ${doomed.length === 1 ? 'it was' : 'they were'} loaded`,
    );
  };

  return {
    'superposition.by-chains': async (args: Chains & FitOption & { alignSequences?: boolean }) => apply(byChains(args)),
    'superposition.by-tm-align': async (args: Chains & FitOption) => apply(byTmAlign(args)),
    'superposition.by-database': async (args: Selection & FitOption) => apply(byDatabase(args)),
    'superposition.by-ligands': async (args: Chains & FitOption) => apply(byLigands(args)),
    'superposition.by-atoms': async (args: Parameters<typeof byAtoms>[0]) => apply(byAtoms(args)),
    'superposition.measure': measure,
    'superposition.remove': remove,
  };
}
