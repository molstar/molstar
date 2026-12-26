/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Superpose's state, with no DOM (viewer › Selection › Panel, Superpose): the method, a row per loaded structure saying what
// it contributes (a chain or a ligand picked from its list, its selection, its atom picks, its SIFTS mapping; the
// reference first), the pairs of the atom picks, the options, the results (`superposition.list`) and why Apply is
// greyed. Every action is a command run as the person's.

import { OrderedSet } from '@molstar/core/data/int/ordered-set';
import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import type { Ref, StructPlugin, StructResult, Target } from '@molstar/struct-plugin';
import { latestWins } from '@molstar/ui/commands/transactions';
import type { EditRunOptions } from '../run-options.js';

export interface SuperposeHost {
  readonly plugin: StructPlugin;
  run(id: string, args?: object, options?: EditRunOptions): Promise<StructResult>;
  /** A structure's label ("1CBS", "1CBS (2)"). */
  label(ref: Ref): string;
}

export interface SuperposeOptions {
  /** The reference until one is picked: the first taking part, or the one with most atoms. */
  readonly reference?: 'first' | 'most-atoms';
}

/** Superpose lists this many structures, then "Show all (N)" (EC-368). */
export const SuperposeListed = 5;

/** What a structure's picker offers: its value (`auto`, `out` or an Entities row's id) and its words. */
export type SuperposeChoice = readonly [value: string, label: string];

/** A structure's row in Superpose (EC-93): its part (the reference, moved onto it, or out) and why. */
export interface SuperposeRow {
  readonly ref: Ref;
  readonly label: string;
  readonly role: 'reference' | 'moves' | 'out';
  /** Its contribution ("A 23–38 · 16 residues", "its SIFTS mapping") or why it gives none ("nothing selected in it"). */
  readonly why: string;
  /** What it can contribute, to pick from (chains and ligands: the selection, each one, or left out); none else. */
  readonly options: readonly SuperposeChoice[];
  /** The option in effect (`auto`: its selection). */
  readonly choice: string;
}

/** The atoms picked in the same place of each structure's list (by atoms): one name per structure, if it has one. */
export interface SuperposePair {
  readonly n: number;
  readonly names: readonly (string | undefined)[];
}

/** A method of the picker, greyed with why it cannot be used now. */
export interface SuperposeMethodRow {
  readonly value: SuperposeMethod;
  readonly label: string;
  readonly disabled?: string;
}

/** The superposition methods (plugin › Tools › Superposition), each its command. */
export const SuperposeMethods = [
  ['by-chains', 'Chains (sequence alignment)'],
  ['by-tm-align', 'Chains (TM-align)'],
  ['by-atoms', 'Atoms'],
  ['by-ligands', 'Ligands'],
  ['by-database', 'Database (SIFTS)'],
] as const;
export type SuperposeMethod = (typeof SuperposeMethods)[number][0];

/** Superposition results as `superposition.list` answers. */
export interface Superposed {
  readonly structure: Ref;
  readonly reference?: Ref;
  readonly rmsd: number;
  /** Its pairs, and the fit without the far ones; an older session's has none. */
  readonly paired?: number;
  readonly pruned?: { readonly rmsd: number; readonly paired: number };
  /** It still lies on the reference as it was put. */
  readonly fits: boolean;
}

/** What a structure's Entities rows offer: its polymer chains and its ligand residues, each as the row names it. */
interface Candidates {
  readonly chains: readonly SuperposeChoice[];
  readonly ligands: readonly SuperposeChoice[];
}

/** An atom picked (the selection's addition), in the order picked. */
interface AtomPick {
  readonly name: string;
  readonly target: Target;
}

const atoms = (n: number) => `${n} atom${n === 1 ? '' : 's'}`;

const Auto = 'auto';
const Out = 'out';
const kindOf = (method: SuperposeMethod) => (method === 'by-ligands' ? 'ligand' : 'chain');

export class SuperposeSectionModel {
  readonly #host: SuperposeHost;
  readonly #off: (() => void)[] = [];
  #disposed = false;

  readonly method = new State<SuperposeMethod>('by-chains');
  /** C-alpha (trace) atoms only (v5's "Trace only"; chains, TM-align, database). */
  readonly traceOnly = new State(true);
  /** v5's "Align sequences": the chains paired by a sequence alignment (on), or residue by residue in order (by chains). */
  readonly alignSequences = new State(true);
  /** The reference structure picked; none: the first taking part (`viewerSpec.selection.superposeReference`). */
  readonly reference = new State<Ref | undefined>(undefined);
  readonly superposed = new State<readonly Superposed[]>([]);
  /** What the last run here passed over or left out, until the next step. */
  readonly warnings = new State<readonly string[]>([]);
  /** Every current structure's row, the reference first (EC-93). */
  readonly rows: ReadonlyState<readonly SuperposeRow[]>;
  /** The structures that take part, the leading one first: the reference's pick. */
  readonly referenceOptions: ReadonlyState<readonly SuperposeChoice[]>;
  /** The atom picks' pairs (by atoms); none for another method. */
  readonly pairs: ReadonlyState<readonly SuperposePair[]>;
  /** The structures the pairs' columns are (the structures that take part, the reference first). */
  readonly pairColumns: ReadonlyState<readonly string[]>;
  /** The methods, each greyed with why while it cannot be used. */
  readonly methods: ReadonlyState<readonly SuperposeMethodRow[]>;
  /** Past `SuperposeListed` rows, all shown (EC-368). */
  readonly showAllStructures = new State(false);
  /** Why Apply is greyed now, or nothing. */
  readonly reason: ReadonlyState<string | undefined>;
  /** What each structure's pick is, per kind (chains, ligands): `auto` (its selection) is no entry. */
  readonly #chosen = new State<ReadonlyMap<string, string>>(new Map());
  readonly #candidates = new State<ReadonlyMap<Ref, Candidates>>(new Map());
  readonly #following = new Map<Ref, () => void>();
  readonly #watching = new State(false);
  readonly #picks: ReadonlyState<ReadonlyMap<Ref, readonly AtomPick[]>>;
  readonly #taking: ReadonlyState<readonly Ref[]>;

  constructor(host: SuperposeHost, options: SuperposeOptions = {}) {
    this.#host = host;
    const { plugin } = host;
    const selection = plugin.models.selection;
    const scene = plugin.models.scene;
    const byAtomsFirst = options.reference === 'most-atoms';
    // every structure loaded (`scene.current` narrows to the selection's while there is one)
    const loaded = derive(scene.roots, (roots) => roots.filter((n) => n.kind === 'structure').map((n) => n.id));
    const has = (id: string) => plugin.commands.get(id) !== undefined;
    // the single atoms picked (v5's history entries of one atom), per structure in the order picked
    this.#picks = derive(selection.additions, (targets) => {
      const by = new Map<Ref, AtomPick[]>();
      selection.additionLoci().forEach((a, i) => {
        if (a.loci.elements.reduce((n, e) => n + OrderedSet.size(e.indices), 0) !== 1) return;
        const list = by.get(a.ref) ?? [];
        list.push({ name: selection.nameOf(a.loci), target: targets[i] });
        by.set(a.ref, list);
      });
      return by;
    });
    /** Each structure's part for the method: whether it takes part, its words and what it can contribute. */
    const parts = derive(
      [selection.byStructure, loaded, this.method, this.#chosen, this.#candidates, this.#picks],
      (by, current, method, chosen, cands, picks) => {
        const out = new Map<Ref, Omit<SuperposeRow, 'ref' | 'label' | 'role'> & { taking: boolean }>();
        for (const ref of current) {
          const part = by.get(ref);
          if (method === 'by-database') {
            out.set(ref, { taking: true, why: 'its SIFTS mapping', options: [], choice: Auto });
          } else if (method === 'by-atoms') {
            const n = picks.get(ref)?.length ?? 0;
            out.set(ref, { taking: n > 0, why: n > 0 ? atoms(n) : 'no atoms picked in it', options: [], choice: Auto });
          } else {
            const c = cands.get(ref);
            const list = (method === 'by-ligands' ? c?.ligands : c?.chains) ?? [];
            const asked = chosen.get(`${kindOf(method)}|${ref}`);
            const picked = list.find(([v]) => v === asked);
            const choice = picked ? picked[0] : asked === Out ? Out : Auto;
            // the part's words: where, then how many ("A 23–38 · 16 residues", the plugin's)
            const selected = part?.count.atoms ? part.words : undefined;
            const options: SuperposeChoice[] = [
              [Auto, selected ? `Selection · ${selected}` : 'Selection (nothing selected)'],
              ...list,
              [Out, 'Leave out'],
            ];
            if (choice === Out) out.set(ref, { taking: false, why: 'left out', options, choice });
            else if (picked) out.set(ref, { taking: true, why: `${kindOf(method)} ${picked[1]}`, options, choice });
            else out.set(ref, { taking: !!selected, why: selected ?? 'nothing selected in it', options, choice });
          }
        }
        return out;
      },
    );
    this.#taking = derive([parts, loaded], (p, current) => current.filter((r) => p.get(r)?.taking));
    const leader = derive(
      [this.#taking, this.reference, selection.byStructure],
      (taking, picked, by): Ref | undefined =>
        picked && taking.includes(picked)
          ? picked
          : byAtomsFirst
            ? [...taking].sort((a, b) => (by.get(b)?.count.atoms ?? 0) - (by.get(a)?.count.atoms ?? 0))[0]
            : taking[0],
    );
    this.rows = derive([parts, loaded, leader], (p, current, first) => {
      const rows = current.map((ref): SuperposeRow => {
        const { taking, ...part } = p.get(ref)!;
        const role = !taking ? 'out' : ref === first ? 'reference' : 'moves';
        return { ref, label: host.label(ref), role, ...part };
      });
      const order = { reference: 0, moves: 1, out: 2 } as const;
      return rows.sort((a, b) => order[a.role] - order[b.role]);
    });
    this.referenceOptions = derive([this.#taking, leader], (taking, first) =>
      first ? [first, ...taking.filter((r) => r !== first)].map((r): SuperposeChoice => [r, host.label(r)]) : [],
    );
    const inRows = derive(this.rows, (rows) => rows.filter((r) => r.role !== 'out'));
    this.pairColumns = derive(inRows, (rows) => rows.map((r) => r.label));
    this.pairs = derive([this.method, inRows, this.#picks], (method, rows, picks) => {
      if (method !== 'by-atoms') return [];
      const lists = rows.map((r) => picks.get(r.ref) ?? []);
      const n = Math.max(0, ...lists.map((l) => l.length));
      return Array.from({ length: n }, (_, i): SuperposePair => ({ n: i + 1, names: lists.map((l) => l[i]?.name) }));
    });
    const minAtoms = () =>
      (plugin as unknown as { config?: { superposition?: { minAtoms?: number } } }).config?.superposition?.minAtoms ??
      3;
    this.methods = derive([loaded, this.#candidates, this.#watching], (current, cands, watching) =>
      SuperposeMethods.map(([value, label]): SuperposeMethodRow => {
        if (!has(`superposition.${value}`)) return { value, label, disabled: 'Superposing is not available here' };
        if (current.length < 2)
          return { value, label, disabled: `Superposing needs 2 structures, ${current.length} loaded` };
        if (value === 'by-ligands' && watching && current.every((r) => cands.has(r))) {
          const n = current.filter((r) => (cands.get(r)?.ligands.length ?? 0) > 0).length;
          if (n < 2) return { value, label, disabled: `Needs a ligand in 2 structures, ${n} has one` };
        }
        return { value, label };
      }),
    );
    this.reason = derive([this.methods, this.method, inRows, this.#picks], (methods, method, rows, picks) => {
      const off = methods.find((m) => m.value === method)?.disabled;
      if (off) return off;
      if (method === 'by-database') return undefined;
      if (method === 'by-atoms') {
        if (rows.length < 2) return `Needs atoms picked in 2 structures, ${rows.length} has them`;
        const counts = rows.map((r) => picks.get(r.ref)?.length ?? 0);
        // "3 atoms in 1CBS, 2 in 1TQN"
        if (counts.some((n) => n !== counts[0]))
          return counts.map((n, i) => `${i === 0 ? atoms(n) : n} in ${rows[i].label}`).join(', ');
        const min = minAtoms();
        return counts[0] < min ? `${min} atoms per structure are needed, ${counts[0]} picked` : undefined;
      }
      return rows.length < 2
        ? `Needs 2 structures with a selection or a ${kindOf(method)} picked, ${rows.length} has one`
        : undefined;
    });
    // the superpositions are read by `superposition.list`: again after each step (an undo too)
    this.#off.push(
      plugin.on('history', () => {
        this.warnings.set([]);
        void this.refresh();
      }),
    );
    // the structures' chains and ligands are read only while the section is open (a survey of each structure)
    // a pick of a structure that left is gone with it (one back under the same ref, an undo, starts again)
    const prune = () => {
      const here = new Set(loaded.value);
      const kept = [...this.#chosen.value].filter(([key]) => here.has(key.slice(key.indexOf('|') + 1)));
      if (kept.length !== this.#chosen.value.size) this.#chosen.set(new Map(kept));
    };
    this.#off.push(loaded.listen(prune));
    const follow = () => this.#follow(loaded.value);
    this.#off.push(loaded.listen(follow), this.#watching.listen(follow));
  }

  /** A structure's label ('1CBS', '1CBS (2)'). */
  label = (ref: Ref) => this.#host.label(ref);

  /**
   * The section is open: its structures' chains and ligands are read (their Entities rows, `scene.children`) and kept
   * up to date; closed, no more (`false`).
   */
  watch(open: boolean): void {
    this.#watching.set(open);
  }

  #follow(loaded: readonly Ref[]): void {
    const scene = this.#host.plugin.models.scene;
    const want = this.#watching.value ? new Set(loaded) : new Set<Ref>();
    for (const [ref, stop] of this.#following) {
      if (want.has(ref)) continue;
      stop();
      this.#following.delete(ref);
    }
    for (const ref of want) {
      if (this.#following.has(ref)) continue;
      const facts = scene.facts(ref);
      const entities = scene.children(ref, 'entities');
      const read = () => {
        const f = facts.value;
        if (f === 'pending' || this.#disposed) return;
        const kinds = new Map(f.entities.map((e) => [e.id, e.kind]));
        const chains: SuperposeChoice[] = [];
        const ligands: SuperposeChoice[] = [];
        for (const row of entities.value) {
          const kind = kinds.get(decodeURIComponent(row.id.slice(row.id.lastIndexOf('/') + 1)));
          for (const leaf of scene.children(row.id).value) {
            if (kind === 'polymer' && leaf.kind === 'chain') chains.push([leaf.id, leaf.label]);
            else if (kind === 'non-polymer' && leaf.kind === 'residue') ligands.push([leaf.id, leaf.label]);
          }
        }
        const next = new Map(this.#candidates.value);
        next.set(ref, { chains, ligands });
        this.#candidates.set(next);
      };
      const offs = [facts.listen(read), entities.listen(read)];
      this.#following.set(ref, () => {
        for (const off of offs) off();
      });
      read();
    }
  }

  /** The structure's pick: `auto` (its selection), an Entities row's id of its options, or `out`. */
  choose(ref: Ref, value: string): void {
    const key = `${kindOf(this.method.value)}|${ref}`;
    const next = new Map(this.#chosen.value);
    if (value === Auto) next.delete(key);
    else next.set(key, value);
    this.#chosen.set(next);
  }

  readonly #refresh = latestWins(() => this.#reread());

  /** Reads the superpositions made (quietly nothing without `superposition.list`). */
  refresh(): Promise<void> {
    return this.#disposed ? Promise.resolve() : this.#refresh.run();
  }

  async #reread(): Promise<void> {
    const { plugin } = this.#host;
    if (!plugin.commands.get('superposition.list')) return;
    const r = await (plugin.commands as unknown as Untyped).run('superposition.list', {});
    if (r.ok && !this.#disposed) this.superposed.set(r.value as readonly Superposed[]);
  }

  /** The structures that take part, the reference first. */
  structures(): Ref[] {
    return this.rows.value.filter((r) => r.role !== 'out').map((r) => r.ref);
  }

  /** The command and its arguments for the method and what each structure contributes. */
  args(): { id: string; args: object } {
    const structures = this.structures();
    const reference = structures[0];
    const method = this.method.value;
    const id = `superposition.${method}`;
    if (method === 'by-database') return { id, args: { reference, traceOnly: this.traceOnly.value } };
    if (method === 'by-atoms') {
      const picks = this.#picks.value;
      const per = Object.fromEntries(structures.map((r) => [r, (picks.get(r) ?? []).map((p) => p.target)]));
      return { id, args: { reference, atoms: per } };
    }
    // a structure's pick is what it contributes; none: its selection
    const rows = new Map(this.rows.value.map((r) => [r.ref, r]));
    const targets = Object.fromEntries(
      structures.flatMap((ref) => {
        const choice = rows.get(ref)?.choice ?? Auto;
        return choice === Auto || choice === Out ? [] : [[ref, { structures: [ref], select: { node: choice } }]];
      }),
    );
    const given = Object.keys(targets).length ? { targets } : {};
    if (method === 'by-ligands') return { id, args: { structures, reference, ...given } };
    return {
      id,
      args: {
        structures,
        reference,
        ...given,
        traceOnly: this.traceOnly.value,
        ...(method === 'by-chains' ? { alignSequences: this.alignSequences.value } : {}),
      },
    };
  }

  async superpose(): Promise<StructResult> {
    const { id, args } = this.args();
    const r = await this.#host.run(id, args);
    if (!this.#disposed)
      this.warnings.set((r.ok && (r.value as { warnings?: readonly string[] } | undefined)?.warnings) || []);
    await this.refresh();
    return r;
  }

  unsuperpose = async (structure?: Ref) => {
    await this.#host.run('superposition.remove', structure ? { structure } : {});
    await this.refresh();
  };

  async dispose(): Promise<void> {
    this.#disposed = true;
    for (const off of this.#off.splice(0)) off();
    for (const stop of this.#following.values()) stop();
    this.#following.clear();
    await this.#refresh.idle();
  }
}

interface Untyped {
  run(id: string, args: object): Promise<StructResult>;
}
