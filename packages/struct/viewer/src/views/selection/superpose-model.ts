/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Superpose's state, with no DOM (viewer › Selection › Superpose): the method, a row per loaded structure (its part,
// the reference first), the options, the results (`superposition.list`) and why Apply is greyed. Every action is a
// command run as the person's.

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import type { Ref, StructPlugin, StructResult } from '@molstar/struct-plugin';
import { latestWins } from './clipping-model.js';

export interface SuperposeHost {
  readonly plugin: StructPlugin;
  run(id: string, args?: object, options?: { gesture?: string }): Promise<StructResult>;
  /** A structure's label ("1CBS", "1CBS (2)"). */
  label(ref: Ref): string;
}

export interface SuperposeOptions {
  /** The reference until one is picked: the first taking part, or the one with most atoms. */
  readonly reference?: 'first' | 'most-atoms';
}

/** Superpose lists this many structures, then "Show all (N)" (EC-368). */
export const SuperposeListed = 5;

/** A structure's row in Superpose (EC-93): its part (the reference, moved onto it, or out) and why. */
export interface SuperposeRow {
  readonly ref: Ref;
  readonly label: string;
  readonly role: 'reference' | 'moves' | 'out';
  /** Its contribution ("8 residues", "its SIFTS mapping") or why it gives none ("nothing selected in it"). */
  readonly why: string;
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
  readonly rmsd: number;
}

/** A part's count in words: "8 residues", "1 atom". */
function words(c: { atoms: number; residues: number }): string {
  if (c.atoms === 1) return '1 atom';
  return c.residues === 1 ? `1 residue (${c.atoms} atoms)` : `${c.residues} residues`;
}

export class SuperposeSectionModel {
  readonly #host: SuperposeHost;
  readonly #off: (() => void)[] = [];
  #disposed = false;

  readonly method = new State<SuperposeMethod>('by-chains');
  /** C-alpha (trace) atoms only (v5's "Trace only"; chains, TM-align, database). */
  readonly traceOnly = new State(true);
  /** The reference structure picked; none: the first taking part (`viewerSpec.selection.superposeReference`). */
  readonly reference = new State<Ref | undefined>(undefined);
  readonly superposed = new State<readonly Superposed[]>([]);
  /** Every current structure's row, the reference first (EC-93). */
  readonly rows: ReadonlyState<readonly SuperposeRow[]>;
  /** Past `SuperposeListed` rows, all shown (EC-368). */
  readonly showAllStructures = new State(false);
  /** Why Apply is greyed now, or nothing. */
  readonly reason: ReadonlyState<string | undefined>;

  constructor(host: SuperposeHost, options: SuperposeOptions = {}) {
    this.#host = host;
    const { plugin } = host;
    const selection = plugin.models.selection;
    const scene = plugin.models.scene;
    const byAtomsFirst = options.reference === 'most-atoms';
    // every structure loaded (`scene.current` narrows to the selection's while there is one)
    const loaded = derive(scene.roots, (roots) => roots.filter((n) => n.kind === 'structure').map((n) => n.id));
    const has = (id: string) => plugin.commands.get(id) !== undefined;
    this.reason = derive([selection.summary, this.method, loaded], (s, method, current) => {
      const id = `superposition.${method}`;
      if (!has(id)) return 'Superposing is not part of this viewer';
      if (method === 'by-database')
        return current.length < 2 ? `Superposing needs 2 structures, ${current.length} loaded` : undefined;
      return s.structures.length < 2
        ? `Needs 2 structures with a selection, ${s.structures.length} has one`
        : undefined;
    });
    this.rows = derive([selection.byStructure, loaded, this.method, this.reference], (by, current, method, picked) => {
      const database = method === 'by-database';
      const counts = (ref: Ref) => by.get(ref)?.count;
      const taking = current.filter((r) => database || (counts(r)?.atoms ?? 0) > 0);
      const first =
        picked && taking.includes(picked)
          ? picked
          : byAtomsFirst
            ? [...taking].sort((a, b) => (counts(b)?.atoms ?? 0) - (counts(a)?.atoms ?? 0))[0]
            : taking[0];
      const rows = current.map((ref): SuperposeRow => {
        const c = counts(ref);
        const why = database ? 'its SIFTS mapping' : c?.atoms ? words(c) : 'nothing selected in it';
        const role = !taking.includes(ref) ? 'out' : ref === first ? 'reference' : 'moves';
        return { ref, label: host.label(ref), role, why };
      });
      const order = { reference: 0, moves: 1, out: 2 } as const;
      return rows.sort((a, b) => order[a.role] - order[b.role]);
    });
    // the superpositions are read by `superposition.list`: again after each step (an undo too)
    this.#off.push(plugin.on('history', () => void this.refresh()));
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

  /** A structure's label ('1CBS', '1CBS (2)'). */
  label = (ref: Ref) => this.#host.label(ref);

  /** The structures that take part, the reference first: the selection's (by database: every current one). */
  structures(): Ref[] {
    return this.rows.value.filter((r) => r.role !== 'out').map((r) => r.ref);
  }

  async superpose(): Promise<StructResult> {
    const structures = this.structures();
    const method = this.method.value;
    const trace = method === 'by-chains' || method === 'by-tm-align' || method === 'by-database';
    const args =
      method === 'by-atoms'
        ? { reference: structures[0], target: 'selection' }
        : { structures, reference: structures[0], ...(trace ? { traceOnly: this.traceOnly.value } : {}) };
    const r = await this.#host.run(`superposition.${method}`, args);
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
    await this.#refresh.idle();
  }
}

interface Untyped {
  run(id: string, args: object): Promise<StructResult>;
}
