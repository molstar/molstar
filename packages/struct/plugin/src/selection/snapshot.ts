/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { MolScriptBuilder as MS } from '@molstar/struct-query-language/language/builder';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import { codedError } from '../reporting/errors.js';
import type { StructSceneModel } from '../models/scene.js';
import { noStructure } from '../models/scene-current.js';
import type {
  Address,
  QueryLanguage,
  QueryLanguageEntry,
  Ref,
  ScriptExpression,
  Target,
  TargetInput,
  TargetKeyword,
} from './types.js';
import { withCurrent, holdsAtoms, holdsPer, isNothing } from './address-forms.js';
import type { LiveSources, LociResolution } from './reader-types.js';

/** What the reader gives to what reads a target's live parts into a query. */
export interface SnapshotSource {
  live(): LiveSources;
  scene(): StructSceneModel | undefined;
  /** The structures loaded, in the scene's order. */
  open(): readonly Ref[];
  language(id: QueryLanguage | undefined): QueryLanguageEntry | undefined;
  nodeTarget(ref: Ref): Target | 'structure';
  /** The keyword of the selection this address names, if it is one. */
  liveKeyword(a: Address): TargetKeyword | undefined;
  perStructure(a: Address): boolean;
  compile(address: Address, structure?: Ref): ScriptExpression;
  print(target: Target): string | undefined;
  snapshot(target: Target): Target;
  resolveLoci(input: TargetInput): LociResolution;
}

/** `StructTargetReader.snapshot`'s target, its live parts read now. */
export function snapshotTarget(source: SnapshotSource, target: Target): Target {
  const live = source.live();
  // the structures the live parts were read in: a node's, the selection's own; undefined once one is unbounded
  let within: Ref[] | undefined = [];
  const keep = (refs: readonly Ref[] | 'current' | undefined) => {
    if (!within) return;
    if (!Array.isArray(refs)) within = undefined;
    else for (const r of refs) if (!within.includes(r)) within.push(r);
  };
  const named = Array.isArray(target.structures) ? (target.structures as readonly Ref[]) : undefined;
  /** What is another in each structure, read in each. */
  const each = (refs: readonly Ref[], of: (ref: Ref) => Address): Address => {
    keep(refs);
    if (refs.length === 1) return of(refs[0]);
    return refs.length ? { per: Object.fromEntries(refs.map((ref) => [ref, of(ref)])) } : { combine: 'union', of: [] };
  };
  const fix = (a: Address): Address => {
    if ('selection' in a || ('live' in a && a.live === 'selection')) {
      const t = live.selectionTarget?.();
      if (!t || isNothing(t.select))
        throw codedError('struct.selection.empty', live.selectionNoAtoms?.() ?? 'Select something first');
      if ('per' in t.select) return fix(t.select);
      keep(t.structures);
      return t.select;
    }
    if ('live' in a) {
      const t = live.focusTarget?.();
      if (!t) throw codedError('struct.focus.none', 'Nothing is focused');
      if ('per' in t.select) return fix(t.select);
      keep(t.structures);
      return t.select;
    }
    // a node: its own target now (a structure's all, a component's selection), never its ref, which a rebuild
    // replaces (the stale "No structure or component")
    if ('node' in a) {
      const t = source.nodeTarget(a.node);
      const structure = source.scene()?.structureOf(a.node);
      keep(structure ? [structure] : undefined);
      return t === 'structure' ? { all: true } : t.select;
    }
    // a keyword of the selection (v5's `referencesCurrent`): its expression over one structure's selection read now,
    // so a structure's query never holds another's atoms
    const k = source.liveKeyword(a);
    if (k)
      return each(named ?? selectionStructures(source), (ref) => {
        const loci = live.selectionLoci?.(ref);
        const current =
          loci && !StructureElement.Loci.isEmpty(loci)
            ? (StructureElement.Loci.toExpression(loci) as ScriptExpression)
            : (MS.struct.generator.empty() as ScriptExpression);
        return { expression: withCurrent(k.expression, current) };
      });
    if ('per' in a) {
      const of = named ? named.filter((ref) => Object.hasOwn(a.per, ref)) : Object.keys(a.per);
      return of.length === Object.keys(a.per).length && of.length > 1 ? (keep(of), a) : each(of, (ref) => a.per[ref]);
    }
    // a text that is other atoms in each structure: what it is in this one
    if (source.perStructure(a)) {
      // (nothing selected anywhere is said, not stored)
      if ('query' in a && source.language(a.language)?.perStructure?.(a.query) === 'selection')
        selectionStructures(source);
      const refs = scopes(source, target);
      if (!refs.length) throw noStructure();
      return each(refs, (ref) => ({ expression: source.compile(a, ref) }));
    }
    if ('combine' in a) return { combine: a.combine, of: a.of.map(fix) };
    if ('around' in a) return { ...a, around: fix(a.around) };
    return a;
  };
  const select = fix(target.select);
  if (select === target.select) return target;
  // the target's own structures, else those its live parts were read in (a node's, inside a `combine` too), so a
  // node's selection never reaches the other structures
  const structures = target.structures ?? (within && within.length ? within : undefined);
  // what it was typed as, which its expression no longer says
  const label =
    target.label ?? (source.perStructure(target.select) ? source.print({ select: target.select }) : undefined);
  return { ...(structures ? { structures } : {}), select, ...(label ? { label } : {}) };
}

/**
 * The target as a query (plugin › Themes › Layers: a layer holds a query, never atoms): its live parts read now
 * (`snapshot`); exact atoms (a bundle: a pick's, `scene.pick`) written per structure as their element-level
 * expression (the engine's loci → expression), as the live selection's parts are. `per`: each structure's own query,
 * so one structure's atoms never select another's.
 */
export function asQueryTarget(
  source: SnapshotSource,
  target: Target,
): { target: Target; structures?: readonly Ref[]; per?: ReadonlyMap<Ref, Target> } {
  const held = source.snapshot(target);
  const each = snapshotPerTarget(source, held);
  const atoms = holdsAtoms(held.select);
  if (!each && !atoms) return { target: held };
  const per = new Map<Ref, Target>();
  for (const [ref, part] of atoms ? [] : each!)
    per.set(ref, { select: { expression: source.compile(part.select, ref) } });
  if (atoms)
    for (const [ref, loci] of source.resolveLoci(held).loci) {
      if (StructureElement.Loci.isEmpty(loci)) continue;
      per.set(ref, { select: { expression: StructureElement.Loci.toExpression(loci) as ScriptExpression } });
    }
  if (per.size === 0) throw codedError('struct.target.not-found', 'The target selects nothing');
  const structures = [...per.keys()];
  return { target: per.get(structures[0])!, structures, per };
}

/**
 * The target stored for each structure, where it is other atoms in each of several (`per`: the selection over two, a
 * text with `#1` or a saved name in it), without those it is nothing in; undefined otherwise.
 */
export function snapshotPerTarget(source: SnapshotSource, target: Target): ReadonlyMap<Ref, Target> | undefined {
  const held = source.snapshot(target);
  if (!holdsPer(held.select)) return undefined;
  const open = source.open();
  const refs = (Array.isArray(held.structures) ? (held.structures as readonly Ref[]) : open).filter((ref) =>
    open.includes(ref),
  );
  if (!refs.length) throw noStructure(held.structures as readonly Ref[]);
  const { loci } = source.resolveLoci({ structures: refs, select: held.select });
  const there = refs.filter((ref) => !StructureElement.Loci.isEmpty(loci.get(ref)!));
  const label = held.label === undefined ? {} : { label: held.label };
  return new Map(
    (there.length ? there : refs).map((ref) => [
      ref,
      { ...source.snapshot({ structures: [ref], select: held.select }), ...label },
    ]),
  );
}

/** The structures the live selection is in. */
function selectionStructures(source: SnapshotSource): readonly Ref[] {
  const t = source.live().selectionTarget?.();
  if (!t || isNothing(t.select))
    throw codedError('struct.selection.empty', source.live().selectionNoAtoms?.() ?? 'Select something first');
  return Array.isArray(t.structures) ? t.structures : [];
}

/** The structures a text that is another in each is stored for: the target's, the selection's it reads, the current. */
function scopes(source: SnapshotSource, target: Target): readonly Ref[] {
  if (Array.isArray(target.structures)) return target.structures as readonly Ref[];
  const selects = (a: Address): boolean => {
    if (source.liveKeyword(a)) return true;
    if ('query' in a) return source.language(a.language)?.perStructure?.(a.query) === 'selection';
    return 'combine' in a ? a.of.some(selects) : 'around' in a && selects(a.around);
  };
  return selects(target.select) ? selectionStructures(source) : source.scene()!.resolveStructures().refs;
}
