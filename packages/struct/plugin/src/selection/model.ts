/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The live selection (plugin › Selection): what is selected now, view state (never saved, never an undo step), the
// engine's atoms per structure as its truth (ordered sets: a toggle costs the residue, not the selection), written as a
// target only when asked (`asTarget()`). Its additions, last pick, bounded history; named selections are the saved
// form (plugin › Selection › Named).

import { batch, derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { Interval } from '@molstar/core/data/int/interval';
import { OrderedSet } from '@molstar/core/data/int/ordered-set';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import type { Structure } from '@molstar/model/model/structure/structure/structure';
import type { UnitIndex } from '@molstar/model/model/structure/structure/element/util';
import { codedError } from '../reporting/errors.js';
import { printAddress } from './address.js';
import { printPartName } from './names.js';
import { applyGranularity, bundleTarget } from './pick.js';
import type { SelectionConfig } from './config.js';
import { addCounts, countsOf, holdsAtoms, type LociResolution, type StructTargetReader } from './reader.js';
import type { Counts, ElementBundle, Granularity, Ref, ScriptExpression, Target } from './types.js';

export { applyGranularity, bundleTarget };

export type SelectionMode = 'interact' | 'select';
export type SelectionOp = 'set' | 'add' | 'remove' | 'intersect' | 'toggle' | 'extend';

/** A structure's part of the selection: its bundle and counts made when read (a toggle makes neither). */
export interface SelectedPart {
  readonly bundle: ElementBundle;
  readonly count: Counts;
}

/** An entry of the selection history: what the selection was before it was replaced or cleared. */
export interface SelectionEntry {
  readonly target: Target;
  readonly label: string;
  readonly count: Counts;
}

/** A committed query, by name (the session's `selections` level). */
export interface NamedSelection {
  readonly name: string;
  readonly target: Target;
}

export interface SelectionSummary {
  readonly label: string;
  readonly count: Counts;
  readonly structures: readonly Ref[];
}

type Parts = ReadonlyMap<Ref, StructureElement.Loci>;

/**
 * A structure's selected atoms by unit, copy on write: an operation touches only the units of what it applies (a
 * toggle costs the residue, not the selection), the engine's `Loci` made when read (once a frame for the marks).
 */
export class Sel {
  #loci?: StructureElement.Loci;
  /** Residues and chains per unit, computed when read and kept for the units an edit did not touch. */
  readonly #unitCounts: Map<number, { residues: number; chains: number }>;
  private constructor(
    readonly structure: Structure,
    readonly units: ReadonlyMap<number, OrderedSet<UnitIndex>>,
    readonly atoms: number,
    unitCounts?: Map<number, { residues: number; chains: number }>,
  ) {
    this.#unitCounts = unitCounts ?? new Map();
  }

  static of(loci: StructureElement.Loci): Sel {
    const units = new Map<number, OrderedSet<UnitIndex>>();
    let atoms = 0;
    for (const e of loci.elements) {
      if (OrderedSet.size(e.indices) === 0) continue;
      const cur = units.get(e.unit.id);
      const next = cur ? OrderedSet.union(cur, e.indices) : e.indices;
      units.set(e.unit.id, next);
      atoms += OrderedSet.size(next) - (cur ? OrderedSet.size(cur) : 0);
    }
    return new Sel(loci.structure, units, atoms);
  }

  get loci(): StructureElement.Loci {
    if (this.#loci) return this.#loci;
    const s = this.structure;
    const ids = [...this.units.keys()].sort((a, b) => s.unitIndexMap.get(a) - s.unitIndexMap.get(b));
    return (this.#loci = StructureElement.Loci(
      s,
      ids.map((id) => ({ unit: s.unitMap.get(id), indices: this.units.get(id)! })),
    ));
  }

  /** Atoms, residues and chains: each unit counted once and kept (a toggle counts only the units it touched). */
  get counts(): Counts {
    let residues = 0;
    let chains = 0;
    for (const [id, indices] of this.units) {
      let c = this.#unitCounts.get(id);
      if (!c) {
        const unit = this.structure.unitMap.get(id);
        const counted = countsOf(StructureElement.Loci(this.structure, [{ unit, indices }]));
        c = { residues: counted.residues, chains: counted.chains };
        this.#unitCounts.set(id, c);
      }
      residues += c.residues;
      chains += c.chains;
    }
    return { atoms: this.atoms, residues, chains };
  }

  get isEmpty() {
    return this.atoms === 0;
  }

  /** Every element group of `loci` within this selection. */
  contains(loci: StructureElement.Loci): boolean {
    for (const e of loci.elements) {
      if (OrderedSet.size(e.indices) === 0) continue;
      const cur = this.units.get(e.unit.id);
      if (!cur || !OrderedSet.isSubset(cur, e.indices)) return false;
    }
    return true;
  }

  /** Exactly the atoms of `loci`. */
  equals(loci: StructureElement.Loci): boolean {
    return loci.structure === this.structure && StructureElement.Loci.size(loci) === this.atoms && this.contains(loci);
  }

  union(loci: StructureElement.Loci): Sel {
    return this.#edit(loci, (cur, x) => (cur ? OrderedSet.union(cur, x) : x));
  }

  subtract(loci: StructureElement.Loci): Sel {
    return this.#edit(loci, (cur, x) => (cur ? OrderedSet.subtract(cur, x) : undefined));
  }

  intersect(loci: StructureElement.Loci): Sel {
    const units = new Map<number, OrderedSet<UnitIndex>>();
    let atoms = 0;
    for (const e of loci.elements) {
      const cur = this.units.get(e.unit.id);
      if (!cur) continue;
      const next = OrderedSet.intersect(cur, e.indices);
      const n = OrderedSet.size(next);
      if (n) {
        units.set(e.unit.id, next);
        atoms += n;
      }
    }
    return atoms === this.atoms ? this : new Sel(this.structure, units, atoms);
  }

  /** Only the units `loci` names change (`new Map` copies natively); nothing changed: this one. */
  #edit(
    loci: StructureElement.Loci,
    f: (cur: OrderedSet<UnitIndex> | undefined, x: OrderedSet<UnitIndex>) => OrderedSet<UnitIndex> | undefined,
  ): Sel {
    let units: Map<number, OrderedSet<UnitIndex>> | undefined;
    let counts: Map<number, { residues: number; chains: number }> | undefined;
    let atoms = this.atoms;
    for (const e of loci.elements) {
      const cur = (units ?? this.units).get(e.unit.id);
      const next = f(cur, e.indices);
      const before = cur ? OrderedSet.size(cur) : 0;
      const after = next ? OrderedSet.size(next) : 0;
      // union only grows and subtraction only shrinks: the same size is the same set
      if (after === before) continue;
      units ??= new Map(this.units);
      counts ??= new Map(this.#unitCounts);
      if (after) units.set(e.unit.id, next!);
      else units.delete(e.unit.id);
      counts.delete(e.unit.id);
      atoms += after - before;
    }
    return units ? new Sel(this.structure, units, atoms, counts) : this;
  }
}

type Sels = ReadonlyMap<Ref, Sel>;

class Part implements SelectedPart {
  #bundle?: ElementBundle;
  #count?: Counts;
  constructor(readonly sel: Sel) {}
  get bundle() {
    return (this.#bundle ??= StructureElement.Bundle.fromLoci(this.sel.loci));
  }
  get count() {
    return (this.#count ??= this.sel.counts);
  }
}

class Entry implements SelectionEntry {
  #target?: Target;
  #count?: Counts;
  constructor(
    readonly parts: Parts,
    private readonly write: (parts: Parts) => Target,
  ) {}
  get target() {
    return (this.#target ??= this.write(this.parts));
  }
  get count() {
    return (this.#count ??= sumCounts(this.parts));
  }
  get label() {
    return countLabel(this.count);
  }
}

function sumCounts(parts: Parts): Counts {
  let c: Counts = { atoms: 0, residues: 0, chains: 0 };
  for (const l of parts.values()) c = addCounts(c, countsOf(l));
  return c;
}

/** "Nothing selected", "1 atom", "1 residue", "12 residues". */
export function countLabel(c: Counts): string {
  if (c.atoms === 0) return 'Nothing selected';
  if (c.atoms === 1) return '1 atom';
  return c.residues === 1 ? `1 residue (${c.atoms} atoms)` : `${c.residues} residues`;
}

export interface SelectionModelOptions {
  readonly config: SelectionConfig;
  readonly targets: StructTargetReader;
  /** The structure of a scene ref now (its version), if it is still there. */
  readonly structure: (ref: Ref) => Structure | undefined;
  /** `config.component.fromSelection.maxRanges`: past it the selection is written as bundles. */
  readonly maxRanges: () => number;
}

export class StructSelectionModel {
  readonly #sels = new State<Sels>(new Map());
  readonly #additions = new State<readonly { ref: Ref; loci: StructureElement.Loci }[]>([]);
  readonly #last = new State<{ ref: Ref; loci: StructureElement.Loci; target: Target } | undefined>(undefined);
  readonly #previous = new State<readonly Entry[]>([]);
  readonly #named = new State<readonly NamedSelection[]>([]);
  readonly #granularity: State<Granularity>;
  readonly #mode: State<SelectionMode>;
  readonly #options: SelectionModelOptions;
  /** Raised by every write to the named selections (the checkpoint level's). */
  namedRevision = 0;

  readonly byStructure: ReadonlyState<ReadonlyMap<Ref, SelectedPart>>;
  readonly summary: ReadonlyState<SelectionSummary>;
  readonly additions: ReadonlyState<readonly Target[]>;
  readonly granularity: ReadonlyState<Granularity>;
  readonly mode: ReadonlyState<SelectionMode>;
  readonly lastPicked: ReadonlyState<Target | undefined>;
  readonly previous: ReadonlyState<readonly SelectionEntry[]>;
  readonly named: ReadonlyState<readonly NamedSelection[]>;
  /** The structures holding the selection (the current rule's `selection`). */
  readonly structures: ReadonlyState<readonly Ref[]>;
  /** The engine's atoms per structure, made when read (internal: the features'). */
  readonly parts: ReadonlyState<Parts>;

  constructor(options: SelectionModelOptions) {
    this.#options = options;
    this.#granularity = new State<Granularity>(options.config.interaction.granularity.select);
    this.#mode = new State<SelectionMode>(options.config.interaction.clickMode);
    this.parts = derive(this.#sels, (sels) => lociOf(sels));
    this.byStructure = derive(this.#sels, (sels) => {
      const out = new Map<Ref, SelectedPart>();
      for (const [ref, sel] of sels) out.set(ref, new Part(sel));
      return out;
    });
    this.summary = derive(this.byStructure, (by) => {
      let count: Counts = { atoms: 0, residues: 0, chains: 0 };
      for (const p of by.values()) count = addCounts(count, p.count);
      return { label: countLabel(count), count, structures: [...by.keys()] };
    });
    this.additions = derive(this.#additions, (list) => list.map((a) => bundleTarget(a.ref, a.loci)));
    this.granularity = this.#granularity.asReadonly;
    this.mode = this.#mode.asReadonly;
    this.lastPicked = derive(this.#last, (l) => l?.target);
    this.previous = this.#previous.asReadonly;
    this.named = this.#named.asReadonly;
    this.structures = derive(this.#sels, (sels) => [...sels.keys()], sameRefs);
  }

  /** A structure's selected atoms, if any. */
  lociOf(ref: Ref): StructureElement.Loci | undefined {
    return this.#sels.value.get(ref)?.loci;
  }

  get isEmpty(): boolean {
    return this.#sels.value.size === 0;
  }

  /** The atoms selected now, kept per operation (never counted again). */
  get atoms(): number {
    let n = 0;
    for (const sel of this.#sels.value.values()) n += sel.atoms;
    return n;
  }

  /**
   * The selection as a target: one address list (author numbering, ranges compressed) when it reads back exactly in
   * each structure, else the exact atoms with their structure's hash (past `maxRanges`, scattered atoms, EC-274).
   */
  asTarget(): Target {
    return this.#write(this.parts.value);
  }

  /** One structure's part as a target: its address when it reads back, else its exact atoms (a layer's, per structure). */
  partTarget(ref: Ref): Target | undefined {
    const loci = this.parts.value.get(ref);
    return loci ? this.#write(new Map([[ref, loci]])) : undefined;
  }

  /**
   * A layer's target with its live parts read now (plugin › Themes › Layers: a layer keeps what it was). The live
   * selection: each selected structure of the target's (none named, or `current`: every one) holds its own part
   * (`per`), as an expression, its address's when it reads back (`expressionOf`: the layer's compiler), else its atoms'
   * (the engine's loci → expression); nothing selected there is `struct.selection.empty`. Another live part (the
   * focus's): read by the target reader, as an expression. Why here: the minimal plugin has no live target, and no code
   * for one.
   */
  layerTarget(
    read: Target,
    expressionOf: (part: Target) => ScriptExpression,
  ): { structures?: Ref[]; target: Target; per?: ReadonlyMap<Ref, Target> } {
    const a = read.select;
    if (!('selection' in a || ('live' in a && a.live === 'selection'))) {
      const target = this.#options.targets.snapshot(read);
      // exact atoms: the layer writes them per structure (the reader's `asQuery`)
      if (target === read || holdsAtoms(target.select)) return { target };
      return { target: { ...target, select: { expression: expressionOf(target) } } };
    }
    const only = read.structures === 'current' ? undefined : read.structures;
    const per = new Map<Ref, Target>();
    for (const ref of this.structures.value) {
      const part = only && !only.includes(ref) ? undefined : this.partTarget(ref);
      if (!part) continue;
      const expression =
        'bundle' in part.select
          ? (StructureElement.Loci.toExpression(this.lociOf(ref)!) as ScriptExpression)
          : expressionOf(part);
      per.set(ref, { select: { expression } });
    }
    if (per.size === 0) throw codedError('struct.selection.empty', 'Select something first');
    const structures = [...per.keys()];
    return { structures, target: per.get(structures[0])!, per };
  }

  /** A part in words ("CA · ARG 108 [auth 111] · A", "REA 200 · B [auth A]": v5's form, `names.ts`; larger, its address): a measurement's point, a pick. */
  nameOf(loci: StructureElement.Loci): string {
    return printPartName(loci);
  }

  /** Atoms as a short address (at most `maxRanges` ranges), else undefined: a layer's `where`. */
  addressOf(loci: StructureElement.Loci, maxRanges: number): string | undefined {
    return printAddress(loci, maxRanges);
  }

  #write = (parts: Parts): Target => {
    const refs = [...parts.keys()];
    if (refs.length === 0) return { structures: [], select: { combine: 'union', of: [] } };
    const max = this.#options.maxRanges();
    const printed = refs.map((ref) => {
      const loci = parts.get(ref)!;
      const text = printAddress(loci, max);
      return text !== undefined && this.#readsBack(ref, text, loci) ? text : undefined;
    });
    if (printed[0] !== undefined && printed.every((t) => t === printed[0])) {
      return { structures: refs, select: { address: printed[0] } };
    }
    const of = refs.map((ref) => bundleTarget(ref, parts.get(ref)!).select);
    return { structures: refs, select: of.length === 1 ? of[0] : { combine: 'union', of } };
  };

  /** The printed address selects exactly these atoms (a chain id in two units, a number shared, read otherwise). */
  #readsBack(ref: Ref, text: string, loci: StructureElement.Loci): boolean {
    try {
      const back = this.#options.targets.resolveLoci({
        structures: [ref],
        select: { address: text, numbering: 'auth' },
      });
      const l = back.loci.get(ref);
      if (!l) return false;
      const a = Sel.of(l);
      return a.atoms === Sel.of(loci).atoms && a.contains(loci);
    } catch {
      return false;
    }
  }

  // --- operations: each one model write ------------------------------------------------------------------------------

  /** Applies a resolved target by `op` at `granularity` (the model's when not given); the atoms selected now. */
  apply(op: SelectionOp, r: LociResolution, granularity?: Granularity): { atoms: number; changed: boolean } {
    const g = granularity ?? this.#granularity.value;
    const before = this.#sels.value;
    const sels = new Map(before);
    const added: { ref: Ref; loci: StructureElement.Loci }[] = [];
    let picked: { ref: Ref; loci: StructureElement.Loci } | undefined;
    // a toggle or an extend that took atoms away
    let removed = false;
    if (op === 'set' || op === 'intersect') {
      // structures in scope the target misses lose their part (set: replaced; intersect: nothing in common)
      for (const ref of r.loci.keys()) sels.delete(ref);
    }
    for (const [ref, raw] of r.loci) {
      if (StructureElement.Loci.isEmpty(raw)) continue;
      const loci = applyGranularity(raw, g);
      const current = before.get(ref);
      let next: Sel | undefined;
      switch (op) {
        case 'set':
          next = current?.equals(loci) ? current : Sel.of(loci);
          added.push({ ref, loci });
          break;
        case 'add':
          next = current ? current.union(loci) : Sel.of(loci);
          added.push({ ref, loci });
          break;
        case 'remove':
          next = current?.subtract(loci);
          break;
        case 'intersect':
          next = current?.intersect(loci);
          break;
        case 'toggle':
          if (current?.contains(loci)) {
            next = current.subtract(loci);
            removed = true;
          } else {
            next = current ? current.union(loci) : Sel.of(loci);
            added.push({ ref, loci });
          }
          break;
        case 'extend': {
          // v5's toggle-extend: the span from the last pick, removed when all of it is selected, else added
          const last = this.#last.value;
          const span = last && last.ref === ref ? spanBetween(last.loci, loci, g) : loci;
          if (current?.contains(span)) {
            next = current.subtract(span);
            removed = true;
          } else {
            next = current ? current.union(span) : Sel.of(span);
            added.push({ ref, loci });
          }
          break;
        }
      }
      picked = { ref, loci };
      if (!next || next.isEmpty) sels.delete(ref);
      else sels.set(ref, next);
    }
    // compared by identity: an operation that changed nothing returns the same parts
    let changed = sels.size !== before.size;
    if (!changed) for (const [ref, sel] of sels) if (before.get(ref) !== sel) changed = true;
    const deselected = op === 'remove' || op === 'intersect' || removed;
    batch(() => {
      if (changed) {
        if (op === 'set') this.#remember();
        this.#sels.set(sels);
        if (op === 'set') this.#additions.set([]);
        // additions no longer selected leave them (a measurement never reads a deselected atom)
        if (deselected) {
          const kept = this.#additions.value.filter((a) => sels.get(a.ref)?.contains(a.loci));
          if (kept.length !== this.#additions.value.length) this.#additions.set(kept);
        }
      }
      if (added.length && (changed || op !== 'set')) this.#addAdditions(added);
      if (picked && op !== 'remove' && op !== 'intersect') this.#last.set({ ...picked, target: r.target });
    });
    return { atoms: this.atoms, changed };
  }

  /** Everything gone; the selection before kept in the history, the last pick unset. */
  clear(): boolean {
    if (this.isEmpty) return false;
    batch(() => {
      this.#remember();
      this.#sels.set(new Map());
      this.#additions.set([]);
      this.#last.set(undefined);
    });
    return true;
  }

  /** The selection replaced by `parts` (invert, expand, around), the one before remembered. */
  replace(parts: Parts): number {
    const next = selsOf(parts);
    batch(() => {
      this.#remember();
      this.#sels.set(next);
      this.#additions.set([]);
      // no pick made it: Shift+click has no anchor (plugin › Selection, Extend)
      this.#last.set(undefined);
    });
    return this.atoms;
  }

  /** The history's entry `index` (0 the newest) made the selection; the current one takes its place. */
  restore(index: number): number {
    const list = this.#previous.value;
    const entry = list[index];
    if (!entry) throw codedError('struct.selection.no-history', 'No earlier selection');
    const rest = list.filter((_, i) => i !== index);
    const current = this.parts.value;
    batch(() => {
      this.#previous.set(current.size ? this.#bounded([new Entry(current, this.#write), ...rest]) : rest);
      this.#sels.set(selsOf(entry.parts));
      this.#additions.set([]);
      this.#last.set(undefined);
    });
    return this.atoms;
  }

  setMode(mode: SelectionMode): boolean {
    if (this.#mode.value === mode) return false;
    this.#mode.set(mode);
    return true;
  }

  setGranularity(g: Granularity): boolean {
    if (this.#granularity.value === g) return false;
    this.#granularity.set(g);
    return true;
  }

  /** The named selections replaced (a commit's, or the checkpoint's restore). */
  setNamed(list: readonly NamedSelection[]) {
    this.namedRevision++;
    this.#named.set(list);
  }

  namedTarget(name: string): Target | undefined {
    return this.#named.value.find((n) => n.name === name)?.target;
  }

  /**
   * Follows the structures' versions (one model write): a structure gone leaves the selection, its additions and its
   * history entries (EC-273); a new version keeps its atoms by unit where every unit is there again (the same model
   * and invariant id: a property, a representation), else re-resolves from the address the atoms printed as before
   * (an assembly or symmetry switch: units are new).
   */
  sync(): boolean {
    const remap = (ref: Ref, loci: StructureElement.Loci): StructureElement.Loci | undefined | 'same' => {
      const s = this.#options.structure(ref);
      if (s === loci.structure) return 'same';
      if (!s) return undefined;
      let next: StructureElement.Loci | undefined;
      if (sameUnits(loci, s)) next = StructureElement.Loci.remap(loci, s);
      else {
        const text = printAddress(loci, this.#options.maxRanges());
        if (text === undefined) return undefined;
        try {
          next = this.#options.targets
            .resolveLoci({ structures: [ref], select: { address: text, numbering: 'auth' } })
            .loci.get(ref);
        } catch {
          next = undefined;
        }
      }
      return next && !StructureElement.Loci.isEmpty(next) ? next : undefined;
    };
    const fix = (parts: Parts): Map<Ref, StructureElement.Loci> | undefined => {
      let out: Map<Ref, StructureElement.Loci> | undefined;
      for (const [ref, loci] of parts) {
        const next = remap(ref, loci);
        if (next === 'same') continue;
        out ??= new Map(parts);
        if (next) out.set(ref, next);
        else out.delete(ref);
      }
      return out;
    };
    let sels: Map<Ref, Sel> | undefined;
    for (const [ref, sel] of this.#sels.value) {
      const next = remap(ref, sel.loci);
      if (next === 'same') continue;
      sels ??= new Map(this.#sels.value);
      if (next) sels.set(ref, Sel.of(next));
      else sels.delete(ref);
    }
    let additionsChanged = false;
    const additions = this.#additions.value.flatMap((a) => {
      const l = remap(a.ref, a.loci);
      if (l === 'same') return [a];
      additionsChanged = true;
      return l ? [{ ref: a.ref, loci: l }] : [];
    });
    let previousChanged = false;
    const previous = this.#previous.value.flatMap((e) => {
      const p = fix(e.parts);
      if (!p) return [e];
      previousChanged = true;
      return p.size ? [new Entry(p, this.#write)] : [];
    });
    // the anchor goes with any change made here (an undo, a session, a structure's new version): no pick made it
    const last = this.#last.value;
    const lastGone = !!last && (!!sels || this.#options.structure(last.ref) !== last.loci.structure);
    if (!sels && !additionsChanged && !previousChanged && !lastGone) return false;
    batch(() => {
      if (sels) this.#sels.set(sels);
      if (additionsChanged) this.#additions.set(additions);
      if (previousChanged) this.#previous.set(previous);
      if (lastGone) this.#last.set(undefined);
    });
    return true;
  }

  #remember() {
    const current = this.parts.value;
    if (current.size === 0 || this.#options.config.selection.historySize <= 0) return;
    this.#previous.set(this.#bounded([new Entry(current, this.#write), ...this.#previous.value]));
  }

  #bounded(list: readonly Entry[]) {
    return list.slice(0, this.#options.config.selection.historySize);
  }

  #addAdditions(added: { ref: Ref; loci: StructureElement.Loci }[]) {
    const limit = this.#options.config.selection.additions.limit;
    const list = [...this.#additions.value, ...added];
    this.#additions.set(list.length > limit ? list.slice(list.length - limit) : list);
  }

  /**
   * An addition out of the picks only (v5's history entry removed): what is selected stays selected. False: no such
   * place.
   */
  removeAddition(index: number): boolean {
    const list = this.#additions.value;
    if (!Number.isInteger(index) || index < 0 || index >= list.length) return false;
    this.#additions.set(list.filter((_, i) => i !== index));
    return true;
  }

  /** An addition to another place in the order (the measure points': the last ones are measured); false: no such place. */
  moveAddition(index: number, to: number): boolean {
    const list = this.#additions.value;
    if (!Number.isInteger(index) || index < 0 || index >= list.length || !Number.isFinite(to)) return false;
    const target = Math.max(0, Math.min(list.length - 1, Math.floor(to)));
    if (target === index) return true;
    const next = [...list];
    const [item] = next.splice(index, 1);
    next.splice(target, 0, item);
    this.#additions.set(next);
    return true;
  }

  /** The additions' atoms, oldest first (measurements read the last ones). */
  additionLoci(): readonly { ref: Ref; loci: StructureElement.Loci }[] {
    return this.#additions.value;
  }
}

/** Every unit of `loci` is in `s` with the same model and invariant id (a new version of the same units). */
function sameUnits(loci: StructureElement.Loci, s: Structure): boolean {
  for (const e of loci.elements) {
    const u = s.unitMap.has(e.unit.id) ? s.unitMap.get(e.unit.id) : undefined;
    if (!u || u.model !== e.unit.model || u.invariantId !== e.unit.invariantId) return false;
  }
  return true;
}

function lociOf(sels: Sels): Parts {
  const out = new Map<Ref, StructureElement.Loci>();
  for (const [ref, sel] of sels) out.set(ref, sel.loci);
  return out;
}

function selsOf(parts: Parts): Map<Ref, Sel> {
  const out = new Map<Ref, Sel>();
  for (const [ref, loci] of parts) {
    const sel = Sel.of(loci);
    if (!sel.isEmpty) out.set(ref, sel);
  }
  return out;
}

/**
 * From the last pick to `to` along the structure's order, at `g` (Shift+click): in one unit, every element between
 * them; across units, `to` alone (a plain add).
 */
function spanBetween(from: StructureElement.Loci, to: StructureElement.Loci, g: Granularity): StructureElement.Loci {
  const a = from.elements[0];
  const b = to.elements[0];
  if (!a || !b || a.unit.id !== b.unit.id) return to;
  const lo = Math.min(OrderedSet.min(a.indices), OrderedSet.min(b.indices));
  const hi = Math.max(OrderedSet.max(a.indices), OrderedSet.max(b.indices));
  const span = StructureElement.Loci(to.structure, [
    { unit: b.unit, indices: Interval.ofRange(lo as UnitIndex, hi as UnitIndex) as OrderedSet<UnitIndex> },
  ]);
  return applyGranularity(span, g);
}

function sameRefs(a: readonly Ref[], b: readonly Ref[]) {
  return a.length === b.length && a.every((x, i) => x === b[i]);
}
