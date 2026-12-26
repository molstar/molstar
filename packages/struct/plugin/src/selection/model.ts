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
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import type { Structure } from '@molstar/model/model/structure/structure/structure';
import type { ViewHold } from '../commands/checkpoint.js';
import { codedError } from '../reporting/errors.js';
import { isOfResidues, moveLoci, ofResidues } from './places.js';
import { type Parts, Sel, spanBetween } from './sel.js';
import { printAddress } from './address.js';
import { noAtomsReason } from './kind-words.js';
import { findNamed, namedNow } from './named.js';
import { printPartName } from './names.js';
import { ByNumbering, countLabel, Entry, nodeWords, Part, partsWords, summaryLabel, type Wording } from './summary.js';
import { defaultLevels, KindLevels, loadKinds, partOfPick } from './node-parts.js';

export { defaultLevels, KindLevels, loadKinds };
import { applyGranularity, bundleTarget, isResidueLevel } from './pick.js';
import type { SelectionConfig } from './config.js';
import { addCounts, holdsAtoms, type LociResolution, type StructTargetReader } from './reader.js';
import type { Loci } from '@molstar/model/model/loci';
import type { KindAdapter } from './kinds.js';
import type {
  Counts,
  ElementBundle,
  Granularity,
  NodeKind,
  NodeLevel,
  NodePart,
  Ref,
  ScriptExpression,
  SelectionKind,
  SelectionLevels,
  Target,
} from './types.js';

export { applyGranularity, bundleTarget, countLabel, nodeWords, Sel, summaryLabel };

export type SelectionMode = 'interact' | 'select';
export type SelectionOp = 'set' | 'add' | 'remove' | 'intersect' | 'toggle' | 'extend';

/** A structure's part of the selection: its bundle, counts and words made when read (a toggle makes none). */
export interface SelectedPart {
  readonly bundle: ElementBundle;
  readonly count: Counts;
  /** Where, then how many ("A 23–38 · 16 residues", "HEM 501 A"; `words.ts`). */
  readonly words: string;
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
  /**
   * Every kind in words, the atoms' where then how many: "A 23–38 · 16 residues · 14 volume cells · 1 shape"; "Nothing
   * selected". Made when read.
   */
  readonly label: string;
  /** The words for a name (a component's): the first range, "…" where more follow, then how many; made when read. */
  readonly name: string;
  /** The structures' atoms, residues and chains. */
  readonly count: Counts;
  readonly structures: readonly Ref[];
  /** The nodes of other kinds holding a part (volumes, shapes, particle lists). */
  readonly nodes: readonly Ref[];
  /** The kinds selected, structures first. */
  readonly kinds: readonly SelectionKind[];
  /** Nothing of any kind. */
  readonly empty: boolean;
  /** The structures' part in words ("2 residues"), none without atoms: what a structure reader names. */
  readonly atoms?: string;
  /** The other kinds' parts in words ("14 volume cells · 1 shape"), none without them. */
  readonly others?: string;
}

/**
 * A node's part that is not atoms (plugin › Selection › A selection of any kind): its kind, the engine's loci on what
 * the node draws, its count and words ("14 volume cells", "1 shape").
 */
export interface NodeSelected {
  readonly kind: NodeKind;
  readonly loci: Loci;
  readonly count: number;
  readonly words: string;
}

type Nodes = ReadonlyMap<Ref, NodeSelected>;

type Sels = ReadonlyMap<Ref, Sel>;

/** What is selected, held by reference: the states are immutable. */
interface Held {
  readonly sels: Sels;
  readonly nodes: Nodes;
}

/** A step whose own runs selected. */
export interface SelectingStep {
  /** Later steps have higher ones. */
  readonly order: number;
  readonly was: Held;
  readonly left: Held;
}

export interface SelectionModelOptions {
  readonly config: SelectionConfig;
  readonly targets: StructTargetReader;
  /** The structure of a scene ref now (its version), if it is still there. */
  readonly structure: (ref: Ref) => Structure | undefined;
  /** `config.component.fromSelection.maxRanges`: past it the selection is written as bundles. */
  readonly maxRanges: () => number;
  /** What a node of another kind draws now (its volume, shape, list), if it is still there. */
  readonly nodeData?: (ref: Ref, kind: NodeKind) => unknown;
  /** A structure's name in the words where several are selected (its scene label); its ref without one. */
  readonly name?: (ref: Ref) => string;
  /** The steps that keep what was selected before them (the history's checkpoints). */
  readonly maxSteps: number;
  /** What a structure that is gone was made again as (a name follows it); without it none is. */
  readonly madeAgain?: ReadonlyState<(ref: Ref) => readonly Ref[]>;
  /** The scene node a pick of a volume, a shape or a list is in, and its kind. */
  readonly nodeOfPick?: (loci: Loci) => { node: Ref; kind: NodeKind } | undefined;
}

export class StructSelectionModel {
  readonly #sels = new State<Sels>(new Map());
  readonly #additions = new State<readonly { ref: Ref; loci: StructureElement.Loci }[]>([]);
  readonly #last = new State<{ ref: Ref; loci: StructureElement.Loci; target: Target } | undefined>(undefined);
  readonly #previous = new State<readonly Entry[]>([]);
  readonly #named = new State<readonly NamedSelection[]>([]);
  readonly #nodes = new State<Nodes>(new Map());
  /** The last pick of another kind: where Shift+click extends from on its node. */
  #lastNode: { ref: Ref; loci: Loci } | undefined;
  /** The kinds' chunk once loaded (a part past structures loaded it). */
  #kinds: Readonly<Record<NodeKind, KindAdapter>> | undefined;
  readonly #levels: State<SelectionLevels>;
  readonly #mode: State<SelectionMode>;
  readonly #options: SelectionModelOptions;
  readonly #wording: Wording;
  /** Raised by every write to the named selections (the checkpoint level's). */
  namedRevision = 0;

  readonly byStructure: ReadonlyState<ReadonlyMap<Ref, SelectedPart>>;
  readonly summary: ReadonlyState<SelectionSummary>;
  readonly additions: ReadonlyState<readonly Target[]>;
  /** What a click selects in a structure (`levels.structure`). */
  readonly granularity: ReadonlyState<Granularity>;
  /** One level kept per kind (plugin › Selection › A selection of any kind). */
  readonly levels: ReadonlyState<SelectionLevels>;
  /** The parts of other kinds by node (internal: the features'; read `summary` in a view). */
  readonly nodes: ReadonlyState<Nodes>;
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
    this.#levels = new State<SelectionLevels>(defaultLevels(options.config.interaction.granularity.select));
    this.#mode = new State<SelectionMode>(options.config.interaction.clickMode);
    this.#wording = {
      numbering: () => options.config.targets.numbering,
      name: (ref) => options.name?.(ref) ?? ref,
    };
    const wording = this.#wording;
    this.parts = derive(this.#sels, (sels) => lociOf(sels));
    this.byStructure = derive(this.#sels, (sels) => {
      const out = new Map<Ref, SelectedPart>();
      for (const [ref, sel] of sels) out.set(ref, new Part(sel, wording));
      return out;
    });
    this.summary = derive([this.byStructure, this.#nodes], (by, nodes) => {
      let count: Counts = { atoms: 0, residues: 0, chains: 0 };
      for (const p of by.values()) count = addCounts(count, p.count);
      const others = nodeWords(nodes);
      const kinds: SelectionKind[] = count.atoms > 0 ? ['structure'] : [];
      for (const n of nodes.values()) if (!kinds.includes(n.kind)) kinds.push(n.kind);
      // the words made when read (a toggle's summary costs no walk until a view reads it), once
      // the words made when read (a toggle's summary costs no walk until a view reads it), in the numbering now
      const label = new ByNumbering();
      const name = new ByNumbering();
      const sels = new Map([...by].map(([ref, p]) => [ref, (p as Part).sel]));
      return {
        get label() {
          return label.get(wording.numbering(), () => partsWords(sels, count, nodes, wording));
        },
        get name() {
          return name.get(wording.numbering(), () => partsWords(sels, count, nodes, wording, true));
        },
        count,
        structures: [...by.keys()],
        nodes: [...nodes.keys()],
        kinds,
        empty: count.atoms === 0 && nodes.size === 0,
        ...(count.atoms > 0 ? { atoms: countLabel(count) } : {}),
        ...(others ? { others } : {}),
      };
    });
    this.additions = derive(this.#additions, (list) => list.map((a) => bundleTarget(a.ref, a.loci)));
    this.levels = this.#levels.asReadonly;
    this.granularity = derive(this.#levels, (l) => l.structure);
    this.nodes = this.#nodes.asReadonly;
    this.mode = this.#mode.asReadonly;
    this.lastPicked = derive(this.#last, (l) => l?.target);
    this.previous = this.#previous.asReadonly;
    this.named = options.madeAgain
      ? derive([this.#named, options.madeAgain], (list, now) => {
          const next = list.map((n) => namedNow(n, now));
          return next.some((n, i) => n !== list[i]) ? next : list;
        })
      : this.#named.asReadonly;
    this.structures = derive(this.#sels, (sels) => [...sels.keys()], sameRefs);
  }

  /** A pick of a volume, a shape or a list as a node part (the click path's: plain JSON), else none. */
  partOf(loci: Loci): NodePart | undefined {
    const at = this.#options.nodeOfPick?.(loci);
    return at ? partOfPick(at.node, loci) : undefined;
  }

  /** Whether a node's part is all selected, at its kind's level (its Select's). */
  holdsPart(part: NodePart): boolean {
    const now = this.#nodes.value.get(part.node);
    const k = now && this.#kinds?.[now.kind];
    if (!k) return false;
    const data = this.#options.nodeData?.(part.node, now.kind);
    const loci = data === undefined ? undefined : k.fromInput(part, data, this.#levels.value[now.kind]);
    return !!loci && !k.isEmpty(loci) && k.contains(now.loci, loci);
  }

  /** A structure's selected atoms, if any. */
  lociOf(ref: Ref): StructureElement.Loci | undefined {
    return this.#sels.value.get(ref)?.loci;
  }

  /** Nothing of any kind. */
  get isEmpty(): boolean {
    return this.#sels.value.size === 0 && this.#nodes.value.size === 0;
  }

  /**
   * Why a structure reader has nothing to read when the selection holds only other kinds ("Select atoms first (the
   * selection is 14 volume cells)"); none else (plugin › Selection › A selection of any kind, Consumers).
   */
  noAtoms(): string | undefined {
    const others = this.summary.value.others;
    return others && !this.hasAtoms ? noAtomsReason(others) : undefined;
  }

  /** No atoms (other kinds may be selected): what a structure reader needs. */
  get hasAtoms(): boolean {
    return this.#sels.value.size > 0;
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
      // exact atoms, or others in each structure: the layer writes them per structure (the reader's `asQuery`)
      if (target === read || holdsAtoms(target.select) || this.#options.targets.isPerStructure(target.select))
        return { target };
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
    if (per.size === 0) throw codedError('struct.selection.empty', this.noAtoms() ?? 'Select something first');
    const structures = [...per.keys()];
    return { structures, target: per.get(structures[0])!, per };
  }

  /**
   * A part in words ("CA · ARG 111 [108 sequence] · A", "REA 200 · A [B in the file]": `names.ts`; larger, its address):
   * a measurement's point, a pick.
   */
  nameOf(loci: StructureElement.Loci): string {
    return printPartName(loci, this.#options.config.targets.numbering);
  }

  /** Atoms as a short address (at most `maxRanges` ranges), else undefined: a layer's `where`. */
  addressOf(loci: StructureElement.Loci, maxRanges: number): string | undefined {
    return printAddress(loci, maxRanges);
  }

  /** `atoms`: how exact atoms are written; a bundle, which goes with what the structure becomes. */
  #write = (
    parts: Parts,
    atoms = (ref: Ref, loci: StructureElement.Loci) => bundleTarget(ref, loci).select,
  ): Target => {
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
    const each = refs.map((ref, i) => {
      const text = printed[i];
      return text !== undefined ? { address: text } : atoms(ref, parts.get(ref)!);
    });
    // each its own: two copies of one file have the same atoms, and are not the same
    const select = refs.length === 1 ? each[0] : { per: Object.fromEntries(refs.map((ref, i) => [ref, each[i]])) };
    return { structures: refs, select };
  };

  /** A resolved target as it is saved by name: its atoms in each structure, whatever words it was given in. */
  fixed(r: LociResolution): Target | undefined {
    const parts = new Map([...r.loci].filter(([, l]) => !StructureElement.Loci.isEmpty(l)));
    if (!parts.size) return undefined;
    return this.#write(parts, (_, loci) => ({
      expression: StructureElement.Loci.toExpression(loci) as ScriptExpression,
    }));
  }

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

  /**
   * What a Shift+click on `loci` (atoms of the structure `ref`, at the level `g`) acts on: the span from the last pick on
   * that structure to it (v5's extend), else the atoms themselves. The one Shift gesture (plugin › Selection › Extend):
   * `extend` applies it, every surface's Shift hover previews it (the hover's highlight).
   */
  extendSpan(
    ref: Ref,
    loci: StructureElement.Loci,
    g: Granularity = this.#levels.value.structure,
  ): StructureElement.Loci {
    const last = this.#last.value;
    return last && last.ref === ref ? spanBetween(last.loci, loci, g) : loci;
  }

  // --- operations: each one model write ------------------------------------------------------------------------------

  /** Applies a resolved target by `op` at `granularity` (the model's when not given); the atoms selected now. */
  apply(op: SelectionOp, r: LociResolution, granularity?: Granularity): { atoms: number; changed: boolean } {
    const g = granularity ?? this.#levels.value.structure;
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
      ofResidues(loci, isResidueLevel(g));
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
          // a target on a chain's copies (a band row standing for them) is selected where any copy has it: a click
          // removes it from every copy, else adds it to every copy (plugin › Selection › Toggle)
          if (current?.containsOnACopy(loci)) {
            next = current.subtract(loci);
            removed = true;
          } else {
            next = current ? current.union(loci) : Sel.of(loci);
            added.push({ ref, loci });
          }
          break;
        case 'extend': {
          // v5's toggle-extend: the span from the last pick, removed when all of it is selected, else added
          const span = this.extendSpan(ref, loci, g);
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
      if (next && next !== current)
        next.residues =
          op === 'set' || !current
            ? isOfResidues(loci)
            : current.residues && (op === 'remove' || op === 'intersect' || isOfResidues(loci));
      picked = { ref, loci };
      if (!next || next.isEmpty) sels.delete(ref);
      else sels.set(ref, next);
    }
    // compared by identity: an operation that changed nothing returns the same parts
    let changed = sels.size !== before.size;
    if (!changed) for (const [ref, sel] of sels) if (before.get(ref) !== sel) changed = true;
    const deselected = op === 'remove' || op === 'intersect' || removed;
    // a set replaces the whole selection: the other kinds' parts too
    const dropNodes = op === 'set' && this.#nodes.value.size > 0;
    if (dropNodes) changed = true;
    batch(() => {
      if (changed) {
        if (op === 'set') this.#remember();
        if (dropNodes) {
          this.#nodes.set(new Map());
          this.#lastNode = undefined;
        }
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
      this.#nodes.set(new Map());
      this.#lastNode = undefined;
      this.#additions.set([]);
      this.#last.set(undefined);
    });
    return true;
  }

  /**
   * Applies a node's part (a volume's, a shape's, a list's: `loci` at its level already) by `op`, with its kind's
   * adapter (the kinds' chunk); `set` replaces the whole selection. The node's count after, and whether it changed.
   */
  applyNode(
    op: SelectionOp,
    ref: Ref,
    loci: Loci,
    kinds: Readonly<Record<NodeKind, KindAdapter>>,
    kind: NodeKind,
  ): { count: number; changed: boolean } {
    this.#kinds = kinds;
    const k = kinds[kind];
    const before = this.#nodes.value;
    const current = before.get(ref);
    let next: Loci | undefined;
    switch (op) {
      case 'set':
        next = loci;
        break;
      case 'add':
        next = current ? k.union(current.loci, loci) : loci;
        break;
      case 'remove':
        next = current ? k.subtract(current.loci, loci) : undefined;
        break;
      case 'intersect':
        next = current ? k.subtract(current.loci, k.subtract(current.loci, loci)) : undefined;
        break;
      case 'toggle':
        if (!current) next = loci;
        else next = k.contains(current.loci, loci) ? k.subtract(current.loci, loci) : k.union(current.loci, loci);
        break;
      case 'extend': {
        // the span from the last pick on this node, removed when all of it is selected, else added (as atoms')
        const last = this.#lastNode;
        const span = last && last.ref === ref ? k.span(last.loci, loci) : loci;
        if (!current) next = span;
        else next = k.contains(current.loci, span) ? k.subtract(current.loci, span) : k.union(current.loci, span);
        break;
      }
    }
    const nodes = new Map(op === 'set' ? [] : before);
    if (!next || k.isEmpty(next)) nodes.delete(ref);
    else {
      const c = k.count(next);
      nodes.set(ref, { kind, loci: next, count: c.count, words: c.words });
    }
    const was = before.get(ref);
    const now = nodes.get(ref);
    const changed =
      op === 'set'
        ? this.#sels.value.size > 0 || before.size !== nodes.size || was?.words !== now?.words || !sameLoci(was, now, k)
        : was?.words !== now?.words || !sameLoci(was, now, k);
    batch(() => {
      if (changed) {
        if (op === 'set') {
          this.#remember();
          this.#sels.set(new Map());
          this.#additions.set([]);
          this.#last.set(undefined);
        }
        this.#nodes.set(nodes);
      }
      if (op !== 'remove' && op !== 'intersect') this.#lastNode = { ref, loci };
    });
    return { count: now?.count ?? 0, changed };
  }

  /**
   * The selection replaced by `parts` (invert, expand, around) and, given, each node's part by `nodes` (Invert, Select
   * all within the kinds selected): one write, the one before remembered once.
   */
  replace(parts: Parts, nodes?: Nodes): number {
    const next = selsOf(parts);
    batch(() => {
      this.#remember();
      this.#sels.set(next);
      if (nodes) {
        this.#nodes.set(nodes);
        this.#lastNode = undefined;
      }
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
    const nodes = this.#nodes.value;
    batch(() => {
      this.#previous.set(
        current.size || nodes.size
          ? this.#bounded([new Entry(current, this.#write, this.#wording, nodes), ...rest])
          : rest,
      );
      this.#sels.set(selsOf(entry.parts));
      this.#nodes.set(entry.nodes);
      this.#lastNode = undefined;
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
    return this.setLevel('structure', g);
  }

  /** A kind's level (what a click on it selects); false: it is that already. */
  setLevel(kind: SelectionKind, level: Granularity | NodeLevel): boolean {
    const now = this.#levels.value;
    if (now[kind] === level) return false;
    this.#levels.set({ ...now, [kind]: level });
    return true;
  }

  /** The named selections replaced (a commit's, or the checkpoint's restore). */
  setNamed(list: readonly NamedSelection[]) {
    this.namedRevision++;
    this.#named.set(list);
  }

  namedTarget(name: string, exact = false): Target | undefined {
    const list = this.named.value;
    return (exact ? list.find((n) => n.name === name) : findNamed(list, name))?.target;
  }

  /** The states each `hold` watches: what `sync` or the step's own runs wrote since is the step's, else a person's. */
  readonly #held = new Set<{ sels: Sels; nodes: Nodes }>();

  /**
   * The steps whose own runs selected (a script's `select`), oldest first: what was selected before each, and what it
   * left. Undo of one gives back what was before it, Redo what it left, unless somebody selected something since. A
   * checkpoint level of its own (`setSteps`); the selection stays no step's otherwise.
   *
   * Steps may go and others come at once (a page's update goes back to its start, then is a step itself): the newest
   * of them says whether it is an undo or a redo. Within a step not over yet what this gives back is that step's.
   */
  steps: readonly SelectingStep[] = [];
  #order = 0;

  setSteps(to: readonly SelectingStep[]) {
    const from = this.steps;
    this.steps = to;
    this.sync();
    const undone = from.filter((s) => !to.includes(s));
    const redone = to.filter((s) => !from.includes(s));
    const newest = (steps: readonly SelectingStep[]) => steps[steps.length - 1]?.order ?? -1;
    const [left, back] =
      newest(undone) > newest(redone)
        ? [undone[undone.length - 1].left, undone[0].was]
        : redone.length
          ? [redone[0].was, redone[redone.length - 1].left]
          : [];
    if (!left || !back || !this.#isNow(left)) return;
    this.#asOwn(() => {
      this.#sels.set(back.sels);
      this.#nodes.set(back.nodes);
      this.sync();
    });
  }

  /** What `write` leaves is still the steps' that hold what there is. */
  #asOwn(write: () => void) {
    const own = [...this.#held].filter((h) => this.#sels.value === h.sels && this.#nodes.value === h.nodes);
    batch(write);
    for (const h of own) {
      h.sels = this.#sels.value;
      h.nodes = this.#nodes.value;
    }
  }

  /** Whether what is selected is `held`, on the structures there are now. */
  #isNow({ sels, nodes }: Held): boolean {
    const now = this.#sels.value;
    let left = now.size;
    for (const [ref, sel] of sels) {
      const structure = this.#options.structure(ref);
      if (!structure) continue;
      const loci = sel.loci.structure === structure ? sel.loci : moveLoci(sel.loci, structure);
      const own = now.get(ref)?.loci;
      if (!loci !== !own || (loci && own && !StructureElement.Loci.areEqual(loci, own))) return false;
      if (own) left--;
    }
    if (left) return false;
    const there = this.#nodes.value;
    return (
      [...there.keys()].every((ref) => nodes.has(ref)) &&
      [...nodes].every(([ref, n]) => there.get(ref)?.words === n.words || !there.has(ref))
    );
  }

  /**
   * The selection held by reference (the states are immutable), for a step that may not be kept: given back once the
   * structures are as they were, unless somebody selected something meanwhile (`ViewHold`).
   */
  hold(): ViewHold {
    const was = {
      sels: this.#sels.value,
      nodes: this.#nodes.value,
      additions: this.#additions.value,
      last: this.#last.value,
      lastNode: this.#lastNode,
      previous: this.#previous.value,
    };
    const held = { sels: was.sels, nodes: was.nodes };
    this.#held.add(held);
    const isOwn = () => this.#sels.value === held.sels && this.#nodes.value === held.nodes;
    let selects = false;
    const keep = () => {
      selects ||= held.sels !== this.#sels.value || held.nodes !== this.#nodes.value;
      held.sels = this.#sels.value;
      held.nodes = this.#nodes.value;
    };
    const back = () => {
      if (!this.#held.delete(held) || !isOwn()) return;
      batch(() => {
        this.#sels.set(was.sels);
        this.#nodes.set(was.nodes);
        this.#additions.set(was.additions);
        this.#previous.set(was.previous);
        this.sync();
        // Shift+click's anchor: `sync` drops it with any change, and nothing changed
        const last = was.last;
        const structure = last && this.#options.structure(last.ref);
        const loci = last && structure && moveLoci(last.loci, structure);
        if (loci) this.#last.set({ ...last, loci });
        this.#lastNode = was.lastNode;
      });
    };
    const drop = (isStep: boolean) => {
      const own = this.#held.delete(held) && isStep && selects && isOwn();
      if (own && this.#options.maxSteps > 0)
        this.steps = [
          ...this.steps,
          { order: this.#order++, was: { sels: was.sels, nodes: was.nodes }, left: { ...held } },
        ].slice(-this.#options.maxSteps);
    };
    return Object.assign(back, { isOwn, keep, drop });
  }

  /**
   * Follows the structures' versions (one model write): a structure gone, or another entry under its ref, leaves the
   * selection, its additions and its history entries (EC-273); a new version keeps its atoms by unit where every unit is
   * there again as it was (a property, a representation, a frame), else by name (`places.ts`: an assembly, model or
   * symmetry switch, the file again), never through a printed address: two residues can print as one.
   */
  sync(): boolean {
    const remap = (ref: Ref, loci: StructureElement.Loci): StructureElement.Loci | undefined | 'same' => {
      const s = this.#options.structure(ref);
      if (s === loci.structure) return 'same';
      return s && moveLoci(loci, s);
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
    // the other kinds' parts: on what their nodes draw now (a rebuild), gone with their node
    const fixNodes = (nodes: Nodes): Map<Ref, NodeSelected> | undefined => {
      let out: Map<Ref, NodeSelected> | undefined;
      for (const [ref, n] of nodes) {
        const data = this.#options.nodeData?.(ref, n.kind);
        const k = this.#kinds?.[n.kind];
        const loci = data === undefined || !k ? undefined : k.remap(n.loci, data);
        if (loci === n.loci) continue;
        out ??= new Map(nodes);
        if (loci) {
          const c = k!.count(loci);
          out.set(ref, { kind: n.kind, loci, count: c.count, words: c.words });
        } else out.delete(ref);
      }
      return out;
    };
    let sels: Map<Ref, Sel> | undefined;
    for (const [ref, sel] of this.#sels.value) {
      const next = remap(ref, sel.loci);
      if (next === 'same') continue;
      sels ??= new Map(this.#sels.value);
      if (next) {
        const at = Sel.of(next);
        at.residues = sel.residues;
        sels.set(ref, at);
      } else sels.delete(ref);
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
      const n = e.nodes.size ? fixNodes(e.nodes) : undefined;
      if (!p && !n) return [e];
      previousChanged = true;
      const parts = p ?? e.parts;
      const ns = n ?? e.nodes;
      return parts.size || ns.size ? [new Entry(parts, this.#write, this.#wording, ns)] : [];
    });
    const nodes = this.#nodes.value.size ? fixNodes(this.#nodes.value) : undefined;
    // the anchor goes with any change made here (an undo, a session, a structure's new version): no pick made it
    const last = this.#last.value;
    const lastGone = !!last && (!!sels || this.#options.structure(last.ref) !== last.loci.structure);
    if (!sels && !nodes && !additionsChanged && !previousChanged && !lastGone) return false;
    this.#asOwn(() => {
      if (sels) this.#sels.set(sels);
      if (nodes) {
        this.#nodes.set(nodes);
        this.#lastNode = undefined;
      }
      if (additionsChanged) this.#additions.set(additions);
      if (previousChanged) this.#previous.set(previous);
      if (lastGone) this.#last.set(undefined);
    });
    return true;
  }

  #remember() {
    const current = this.parts.value;
    const nodes = this.#nodes.value;
    if ((current.size === 0 && nodes.size === 0) || this.#options.config.selection.historySize <= 0) return;
    this.#previous.set(this.#bounded([new Entry(current, this.#write, this.#wording, nodes), ...this.#previous.value]));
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

function sameLoci(a: NodeSelected | undefined, b: NodeSelected | undefined, k: KindAdapter): boolean {
  if (a === b) return true;
  if (!a || !b) return false;
  return a.loci === b.loci || (k.contains(a.loci, b.loci) && k.contains(b.loci, a.loci));
}

function sameRefs(a: readonly Ref[], b: readonly Ref[]) {
  return a.length === b.length && a.every((x, i) => x === b[i]);
}
