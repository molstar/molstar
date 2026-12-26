/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Committed ⊕ pending (plugin › Models › Overlay; ui commands §4.8): a read model's value is its committed one with each
// open transaction's optimistic value laid over at its key, so every reader sees an edit in the flush it is made and its
// settle or rollback in one flush. With no key open, the committed value as it is (no copy).

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import type { Transaction, Transactions, TxField } from '@molstar/ui/commands/transactions';
import { keepSame } from '@molstar/ui/forms/params-form';
import { parsePath, valueAt, withValueAt } from '@molstar/ui/forms/params-paths';
import type { Ref, SceneNode } from './scene-types.js';

/**
 * `committed` with every optimistic value under `prefix` laid over by `apply` (which copies only the records on the
 * key's path): told when either moves; the committed value itself while no key under `prefix` is open.
 */
export function overlay<T>(
  committed: ReadonlyState<T>,
  transactions: Transactions,
  prefix: string,
  apply: (value: T, key: string, optimistic: unknown) => T,
): ReadonlyState<T> {
  return derive([committed, transactions.revision], (value) => {
    const open = transactions.optimistic;
    if (open.size === 0) return value;
    let out = value;
    // keys and values apart: no entry pair made per key (a drag composes this every frame)
    const values = open.values();
    for (const key of open.keys()) {
      const v = values.next().value;
      if (key.startsWith(prefix)) out = apply(out, key, v);
    }
    return out;
  });
}

/**
 * A read model's committed value read from the engine (plugin › Models › Overlay): `reader()` again after each engine
 * write and each `refresh()` (its read command's run), lazily while followed; a read equal to the last keeps the last
 * (`keepSame`), so an unchanged engine tells no reader. Before its reader is set (a lazy chunk's), `empty`.
 */
export class EngineRead<T> {
  readonly #bump = new State(0);
  #last: T;
  /** The engine's value now: set once the area's reader can run (its chunk loaded). */
  reader: (() => T) | undefined;
  readonly value: ReadonlyState<T>;

  constructor(data: ReadonlyState<unknown>, empty: T) {
    this.#last = empty;
    this.value = derive([data, this.#bump], () => {
      try {
        if (this.reader) this.#last = keepSame(this.#last, this.reader());
      } catch {
        // an engine state the reader cannot read (a node going): the last read stays
      }
      return this.#last;
    });
  }

  /** Read again (a read command ran, the reader was set). */
  refresh(): void {
    this.#bump.set(this.#bump.value + 1);
  }
}

/** `value` with `v` at a dotted path (`background.color`), only the records on it copied. */
export function withDotted(value: unknown, path: readonly string[], v: unknown): unknown {
  if (!path.length) return v;
  const record = (value && typeof value === 'object' ? value : {}) as Record<string, unknown>;
  const [head, ...rest] = path;
  const next = withDotted(record[head], rest, v);
  return Object.is(record[head], next) ? record : { ...record, [head]: next };
}

/** The value at a dotted path. */
export function atDotted(value: unknown, path: readonly string[]): unknown {
  let out = value;
  for (const p of path) out = out && typeof out === 'object' ? (out as Record<string, unknown>)[p] : undefined;
  return out;
}

/**
 * Where two values of one param part: the deepest key (dotted keys from the param) and the value there; a mapped value
 * whose case changed parts at itself; undefined when they part in more than one place (sent whole) or not at all.
 */
export function partedAt(a: unknown, b: unknown): { keys: string[]; value: unknown } | undefined {
  const plain = (v: unknown): v is Record<string, unknown> =>
    !!v && typeof v === 'object' && !Array.isArray(v) && Object.getPrototypeOf(v) === Object.prototype;
  const keys: string[] = [];
  let x = a;
  let y = b;
  for (;;) {
    const p = x;
    const q = y;
    if (!plain(p) || !plain(q)) break;
    if ('name' in p && 'params' in p && p.name !== q.name) break;
    const differ = [...new Set([...Object.keys(p), ...Object.keys(q)])].filter(
      (k) => JSON.stringify(p[k]) !== JSON.stringify(q[k]),
    );
    if (differ.length !== 1) return keys.length ? { keys, value: q } : undefined;
    keys.push(differ[0]);
    x = p[differ[0]];
    y = q[differ[0]];
  }
  return keys.length ? { keys, value: y } : undefined;
}

/**
 * A scene node's key for a transaction (ui commands §4.8): its ref and a form path (`type:cartoon/alpha`, ui params §4:
 * the paths a `ParamsFormModel` edits, so a form's key is the cell's) or `visible`.
 */
export const cellKey = (ref: Ref, path: string) => `cell:${ref}/${path}`;

/** What an edit's key begins with where it is of a thing of the scene (`<area>:<ref>…`), not of the app or a person. */
const SceneAreas: ReadonlySet<string> = new Set([
  'cell',
  'cut',
  'density',
  'frames',
  'layer',
  'measurement',
  'particles',
  'pose',
]);

/** Whether an edit is of a thing of the scene: dropped when the scene is another (plugin › Models › Overlay). */
export const isSceneEdit = (key: string): boolean => SceneAreas.has(key.slice(0, key.indexOf(':')));

/** The kinds of a picture, and the command each edits its params through (`{ ref, path, value }`). */
const Updates: Partial<Record<string, string>> = {
  representation: 'representation.update',
  'volume-representation': 'volume.set-representation',
  'particles-representation': 'particles.set-representation',
};

/** The command a node's param is edited through (`editParam`): its kind's, an extension's node its own; or none. */
export const updateOf = (node: SceneNode): string | undefined => Updates[node.kind] ?? node.update;

/**
 * A node's params with each open transaction on `cell:<ref>/<path>` laid over (plugin › Models › Overlay): what
 * `scene.read-node` returns and a form loads. `params` itself while none is open; only the records on a key's path
 * copied.
 */
export function composeCell(transactions: Transactions | undefined, ref: Ref, params: object): object {
  if (!transactions || transactions.optimistic.size === 0) return params;
  const prefix = cellKey(ref, '');
  let out = params;
  for (const [key, v] of transactions.optimistic) {
    if (!key.startsWith(prefix)) continue;
    const path = key.slice(prefix.length);
    if (path === 'visible') continue;
    out = withValueAt(out, parsePath(path), v);
  }
  return out;
}

/**
 * A transaction seen through a mapping (a form's row over a model's field, or a part of one: a cut's scale, a pose's
 * turn): the row's value in, the field's out; its key, phase, gesture and outcome the field's (ui commands §4.8).
 */
export function through<T, U>(tx: Transaction<T>, to: (u: U) => T, from: (t: T) => U): Transaction<U> {
  return {
    get key() {
      return tx.key;
    },
    get gesture() {
      return tx.gesture;
    },
    get base() {
      return from(tx.base);
    },
    get value() {
      return from(tx.value);
    },
    get committed() {
      return from(tx.committed);
    },
    get phase() {
      return tx.phase;
    },
    update: (u) => tx.update(to(u)),
    commit: () => tx.commit(),
    cancel: (reason) => tx.cancel(reason),
    outcome: tx.outcome,
  };
}

/** `through` for a field (`transactions.field`). */
export function fieldThrough<T, U>(field: TxField<T>, to: (u: U) => T, from: (t: T) => U): TxField<U> {
  return { ...field, value: derive(field.value, from), onChange: (u) => field.onChange(to(u)) };
}

/** A form path inside a param that is one value, whole: how its part is read from it and set in it. */
export interface PartOfParam {
  /** The param's own path. */
  readonly of: string;
  get(whole: unknown): unknown;
  /** The whole with the part set; as it is when the part is of another case. */
  set(whole: unknown, part: unknown): unknown;
}

const Theme = 'colorTheme';
/**
 * The color theme's part at a form path (`colorTheme:uniform/value`), none for any other path. Why one key for the
 * theme: a color is changed in a form's row, by a swatch, by a page's own control (plugin › Values), and what was asked
 * in one must show in the others.
 */
export function partOf(path: string): PartOfParam | undefined {
  if (!path.startsWith(`${Theme}:`)) return undefined;
  const steps = parsePath(path);
  return {
    of: Theme,
    get: (whole) => valueAt({ [Theme]: whole }, steps),
    set: (whole, part) => withValueAt({ [Theme]: whole }, steps, part)[Theme],
  };
}
