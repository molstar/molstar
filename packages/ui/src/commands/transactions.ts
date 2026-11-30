/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Optimistic transactions (commands §4.8): one person's edit of one key shows at once, is sent as the latest value with
// one send in flight, ends as one history step (its gesture, ended at commit: §4.6 `endGesture`), and settles into the
// authoritative value or rolls back with its reason. Headless; the keys are opaque here (an area's key function makes
// them, and the area's read model lays the optimistic values over the committed ones).

import { batch, derive, KeyedState, type Observable, type ReadonlyState, State, Subject } from '@molstar/core/reactive';

/** Where a transaction is: `open` (being edited), `committing` (released, its sends finishing), then ended. */
export type TxPhase = 'open' | 'committing' | 'settled' | 'failed' | 'cancelled';

/** A key's transaction as views read it (`state(key)`): its phase and, once rolled back, why. */
export interface TxState {
  readonly phase: TxPhase;
  readonly gesture: string;
  readonly label?: string;
  readonly reason?: string;
}

/** How a transaction ended. */
export type TxOutcome =
  | { readonly ok: true }
  | { readonly ok: false; readonly phase: 'failed' | 'cancelled'; readonly reason: string };

/** What a send resolves to: a run's outcome (`RunOutcome` fits). */
export interface TxSent {
  readonly ok: boolean;
  readonly message?: string;
}

export interface TxSpec<T> {
  /** What it edits (`cell:<ref>/visible`): one open transaction per key. */
  readonly key: string;
  /** The authoritative value: `base` at begin, and what a settle waits for. */
  readonly read: ReadonlyState<T>;
  /** Sends a value (a command run with the gesture: one history step); a refusal or a throw rolls back. */
  send(value: T, options: { readonly gesture: string }): Promise<TxSent>;
  /** Default `Object.is`; a form passes `PD.isParamEqual`. */
  readonly equals?: (a: T, b: T) => boolean;
  /** Judged at commit only (§4.8: an intermediate value is allowed); a reason refuses and rolls back. */
  readonly validate?: (value: T) => string | undefined;
  /** Default true: each update is sent (latest wins). False: one send at commit (a command that re-makes). */
  readonly live?: boolean;
  readonly label?: string;
}

export interface Transaction<T> {
  readonly key: string;
  readonly gesture: string;
  /** The authoritative value at begin. */
  readonly base: T;
  /** The optimistic value now. */
  readonly value: T;
  /** The authoritative value now (what a rollback shows). */
  readonly committed: T;
  readonly phase: TxPhase;
  /** Sets the optimistic value (synchronous; with `live`, a send is asked). Ignored once released. */
  update(value: T): void;
  /** Validates, sends what is not sent, ends the gesture (one step), then settles; never throws. */
  commit(): Promise<TxOutcome>;
  /** Drops the optimistic value; a `live` one that sent puts `base` back within its gesture (no step). */
  cancel(reason?: string): Promise<TxOutcome>;
  /** How it ended, whoever ended it (a commit, a cancel, a send refused mid-drag, Undo, a retire). */
  readonly outcome: Promise<TxOutcome>;
}

/** What the manager asks of its host: a gesture's step ends (`discard`: it was put back, no step). */
export interface TransactionHost {
  endGesture(gesture: string, options: { readonly discard: boolean }): void;
}

/** A rollback, as the status line and a field say it. */
export interface TxFailure {
  readonly key: string;
  readonly reason: string;
}

const Cancelled = 'Cancelled.';
let serial = 0;

class Tx<T> implements Transaction<T> {
  phase: TxPhase = 'open';
  value: T;
  readonly base: T;
  readonly gesture = `tx:${++serial}`;
  readonly live: boolean;
  readonly equals: (a: T, b: T) => boolean;
  sent = false;
  last: T | undefined;
  /** A send landed (the engine holds `landedValue` of this transaction): a rollback puts `base` back. */
  landed = false;
  landedValue: T | undefined;
  inflight: Promise<void> | undefined;
  hasQueued = false;
  queued: T | undefined;
  failure: string | undefined;
  done: Promise<TxOutcome> | undefined;
  /** Ended (or retired): nothing after it changes the outcome. */
  ended = false;
  #resolve!: (o: TxOutcome) => void;
  readonly outcome = new Promise<TxOutcome>((r) => {
    this.#resolve = r;
  });

  /** @internal Ended from outside (a retire). */
  _retired(): void {
    this.ended = true;
    this.#resolve({ ok: false, phase: 'cancelled', reason: Cancelled });
  }

  constructor(
    readonly manager: Transactions,
    readonly spec: TxSpec<T>,
    base: T,
  ) {
    this.base = base;
    this.value = base;
    this.live = spec.live !== false;
    this.equals = spec.equals ?? Object.is;
  }

  get key() {
    return this.spec.key;
  }

  get committed(): T {
    return this.spec.read.value;
  }

  update(value: T): void {
    if (this.phase !== 'open' || this.equals(this.value, value)) return;
    this.value = value;
    this.manager._show(this, value);
    if (!this.live) return;
    this.hasQueued = true;
    this.queued = value;
    this.pump();
  }

  /** Sends the queued value unless one is in flight (latest wins: one in flight, one queued). */
  pump(): void {
    if (this.inflight || !this.hasQueued || this.failure !== undefined) return;
    const value = this.queued as T;
    this.hasQueued = false;
    this.queued = undefined;
    this.sent = true;
    this.last = value;
    this.inflight = this.#send(value).then((r) => {
      this.inflight = undefined;
      if (r !== undefined) this.fail(r);
      else this.pump();
    });
  }

  /** One send: undefined when it landed, else why not. */
  async #send(value: T): Promise<string | undefined> {
    try {
      const r = await this.spec.send(value, { gesture: this.gesture });
      if (!r.ok) return r.message ?? 'Failed.';
      this.landed = true;
      this.landedValue = value;
      return undefined;
    } catch (e) {
      return e instanceof Error ? e.message : String(e);
    }
  }

  /** A send refused: the rest is dropped; an open one rolls back now (a commit in progress rolls back itself). */
  fail(reason: string): void {
    if (this.failure !== undefined) return;
    this.failure = reason;
    this.hasQueued = false;
    this.queued = undefined;
    if (this.phase !== 'open') return;
    this.phase = 'committing';
    this.manager._phase(this);
    this.done = this.#rollBack('failed', reason);
  }

  async drain(): Promise<void> {
    while (this.inflight) await this.inflight;
  }

  commit(): Promise<TxOutcome> {
    if (this.done) return this.done;
    this.phase = 'committing';
    this.manager._phase(this);
    return (this.done = this.#commit());
  }

  async #commit(): Promise<TxOutcome> {
    const refused = this.spec.validate?.(this.value);
    if (refused !== undefined) return this.#rollBack('failed', refused);
    if (!this.sent ? !this.equals(this.value, this.base) : !this.equals(this.last as T, this.value)) {
      this.hasQueued = true;
      this.queued = this.value;
      this.pump();
    }
    await this.drain();
    if (this.failure !== undefined) return this.#rollBack('failed', this.failure);
    // settled at the last send's end (commands §4.8): a host's read models move inside its runs, so the read holds
    // what the engine made of the value by then (the value itself, or what it normalised it to, unchanged included)
    return this.#ended('settled');
  }

  cancel(reason = Cancelled): Promise<TxOutcome> {
    if (this.done) return this.done;
    this.phase = 'committing';
    this.manager._phase(this);
    return (this.done = this.#rollBack('cancelled', reason));
  }

  /**
   * Rolled back (a cancel, a refusal, a send refused mid-drag): what landed is put back to `base` within the gesture,
   * so its group is discarded (no step); a put-back that fails leaves the step as the engine has it.
   */
  async #rollBack(phase: 'failed' | 'cancelled', reason: string): Promise<TxOutcome> {
    this.hasQueued = false;
    this.queued = undefined;
    await this.drain();
    let restored = !this.landed || this.equals(this.landedValue as T, this.base);
    if (!restored) restored = (await this.#send(this.base)) === undefined;
    return this.#ended(phase, reason, this.sent && restored);
  }

  /** Ends it: the overlay goes in one flush, the gesture's step ends. Once only (a retire ends it first). */
  #ended(phase: 'settled' | 'failed' | 'cancelled', reason?: string, discard = false): Promise<TxOutcome> {
    if (this.ended) return Promise.resolve({ ok: false, phase: 'cancelled', reason: Cancelled });
    this.ended = true;
    this.phase = phase;
    if (this.sent) this.manager._endGesture(this.gesture, discard);
    this.manager._end(this, reason);
    const out: TxOutcome = phase === 'settled' ? { ok: true } : { ok: false, phase, reason: reason ?? Cancelled };
    this.#resolve(out);
    return Promise.resolve(out);
  }
}

const sameState = (a: TxState, b: TxState) =>
  a.phase === b.phase && a.gesture === b.gesture && a.reason === b.reason && a.label === b.label;

/**
 * The transaction manager (commands §4.8): `CommandManager.transactions`. Keyed, one open transaction per key; the
 * optimistic values a read model lays over its committed one (`optimistic`, `has`, `revision`); `state`, `under`,
 * `pending`, `failures` for what a view says about an edit.
 */
export class Transactions {
  readonly #host: TransactionHost;
  /** The latest transaction per key (open or committing). */
  readonly #txs = new Map<string, Tx<any>>();
  /** Every transaction not ended (an older one on a key still committing included): what `idle` waits for. */
  readonly #live = new Set<Tx<any>>();
  readonly #states = new KeyedState<string, TxState>(sameState);
  readonly #values = new KeyedState<string, unknown>();
  readonly #open = new State<ReadonlySet<string>>(new Set());
  readonly #revision = new State(0);
  readonly #failures = new Subject<TxFailure>();
  readonly #pending = derive(this.#open, (s) => s.size);
  #idle: { readonly key?: string; readonly resolve: () => void }[] = [];
  #retired = false;

  constructor(host: TransactionHost) {
    this.#host = host;
  }

  /** Opens a transaction on `spec.key`; an open one on the key is committed first (a second press). */
  begin<T>(spec: TxSpec<T>): Transaction<T> {
    const old = this.#txs.get(spec.key);
    if (old?.phase === 'open') void old.commit();
    // a second press while the first one's sends finish: its base is what the first one sends (its value), so a
    // cancel of the second puts the first one's back, never the value from before it
    const base = old && (old.phase === 'open' || old.phase === 'committing') ? (old.value as T) : spec.read.value;
    const tx = new Tx<T>(this, spec, base);
    if (this.#retired) {
      tx.phase = 'cancelled';
      tx._retired();
      tx.done = Promise.resolve({ ok: false, phase: 'cancelled', reason: Cancelled });
      return tx;
    }
    this.#live.add(tx);
    batch(() => {
      this.#txs.set(spec.key, tx);
      this.#phase(tx);
      this.#setOpen(spec.key, true);
    });
    return tx;
  }

  /** Begin, update and commit in one (a click, a typed value, a pick). */
  edit<T>(spec: TxSpec<T>, value: T): Promise<TxOutcome> {
    const tx = this.begin(spec);
    tx.update(value);
    return tx.commit();
  }

  /** A key's transaction now (phase, reason): undefined when none is open and the last one did not fail. */
  state(key: string): ReadonlyState<TxState | undefined> {
    return this.#states.key(key);
  }

  /** Whether any key under `prefix` (a subject's `cell:<ref>/`) has an open or committing transaction. */
  under(prefix: string): ReadonlyState<boolean> {
    let u = this.#under.get(prefix);
    if (!u) {
      u = derive(this.#open, (s) => {
        for (const k of s) if (k.startsWith(prefix)) return true;
        return false;
      });
      this.#under.set(prefix, u);
    }
    return u;
  }

  /** One state per prefix (a row asks for its subject's at each render). */
  readonly #under = new Map<string, ReadonlyState<boolean>>();

  /** How many transactions are open or committing. */
  get pending(): ReadonlyState<number> {
    return this.#pending;
  }

  /** The rollbacks, as they happen (a failed send or a refused commit; not a cancel). */
  get failures(): Observable<TxFailure> {
    return this.#failures.asObservable();
  }

  /** Whether `key` has an optimistic value now (an update made, not yet settled or rolled back). */
  has(key: string): boolean {
    return this.#values.has(key);
  }

  /** The optimistic values by key (live: read with `revision` followed). */
  get optimistic(): ReadonlyMap<string, unknown> {
    return this.#values.values;
  }

  /** A key's optimistic value as a state (undefined while it has none). */
  value(key: string): ReadonlyState<unknown> {
    return this.#values.key(key);
  }

  /** Moves with every change of the optimistic values: what a read model's overlay follows. */
  get revision(): ReadonlyState<number> {
    return this.#revision.asReadonly;
  }

  /** Resolves once no transaction (or none on `key`) is open or committing. */
  idle(key?: string): Promise<void> {
    if (!this.#busy(key)) return Promise.resolve();
    return new Promise((resolve) => this.#idle.push({ ...(key !== undefined ? { key } : {}), resolve }));
  }

  /** Cancels every open transaction (History's Undo: the person's latest intent), waiting for them to end. */
  async cancelAll(reason = Cancelled): Promise<void> {
    await Promise.all([...this.#live].map((tx) => tx.cancel(reason)));
  }

  /** Retired with its manager: every transaction ends cancelled, nothing more is sent. */
  retire(): void {
    this.#retired = true;
    for (const tx of [...this.#live]) {
      tx.failure ??= Cancelled;
      tx.hasQueued = false;
      tx.phase = 'cancelled';
      tx._retired();
      tx.done ??= Promise.resolve({ ok: false, phase: 'cancelled', reason: Cancelled });
      this._end(tx, Cancelled);
    }
    this.#failures.complete();
  }

  /** @internal An update's optimistic value: one state set, and the overlay's revision. */
  _show(tx: Tx<any>, value: unknown): void {
    if (this.#txs.get(tx.key) !== tx) return;
    // no closure per update (a drag's every frame): the flush's function is made once
    this.#showKey = tx.key;
    this.#showValue = value;
    batch(this.#showFn);
  }

  #showKey = '';
  #showValue: unknown;
  readonly #showFn = () => {
    this.#values.set(this.#showKey, this.#showValue);
    this.#revision.set(this.#revision.value + 1);
    this.#showValue = undefined;
  };

  /** @internal */
  _phase(tx: Tx<any>): void {
    this.#phase(tx);
  }

  /** @internal */
  _endGesture(gesture: string, discard: boolean): void {
    if (!this.#retired) this.#host.endGesture(gesture, { discard });
  }

  /** @internal The overlay entry and the open mark go in one flush; a failure is told after. */
  _end(tx: Tx<any>, reason: string | undefined): void {
    if (!this.#live.delete(tx)) return;
    if (this.#txs.get(tx.key) === tx) this.#endLatest(tx, reason);
    const waiting = this.#idle;
    this.#idle = [];
    for (const w of waiting) {
      if (this.#busy(w.key)) this.#idle.push(w);
      else w.resolve();
    }
  }

  #busy(key: string | undefined): boolean {
    if (key === undefined) return this.#live.size > 0;
    for (const tx of this.#live) if (tx.key === key) return true;
    return false;
  }

  #endLatest(tx: Tx<any>, reason: string | undefined): void {
    const key = tx.key;
    batch(() => {
      this.#txs.delete(key);
      if (this.#values.has(key)) {
        this.#values.delete(key);
        this.#revision.set(this.#revision.value + 1);
      }
      if (tx.phase === 'failed') this.#states.set(key, { ...this.#stateOf(tx), reason: reason ?? 'Failed.' });
      else this.#states.delete(key);
      this.#setOpen(key, false);
    });
    if (tx.phase === 'failed' && !this.#retired) this.#failures.next({ key, reason: reason ?? 'Failed.' });
  }

  #stateOf(tx: Tx<any>): TxState {
    return {
      phase: tx.phase,
      gesture: tx.gesture,
      ...(tx.spec.label !== undefined ? { label: tx.spec.label } : {}),
    };
  }

  #phase(tx: Tx<any>): void {
    this.#states.set(tx.key, this.#stateOf(tx));
  }

  #setOpen(key: string, open: boolean): void {
    const now = this.#open.value;
    if (now.has(key) === open) return;
    const next = new Set(now);
    if (open) next.add(key);
    else next.delete(key);
    this.#open.set(next);
  }
}

/**
 * A read run one at a time, the latest wins: a call while one runs joins it and makes it read once more after, so
 * reads never interleave (two lists set out of order) and a caller awaits the state its own call asked for.
 */
export function latestWins(read: () => Promise<void>): { run(): Promise<void>; idle(): Promise<void> } {
  let running: Promise<void> | undefined;
  let again = false;
  return {
    run() {
      if (running) {
        again = true;
        return running;
      }
      const loop = async () => {
        do {
          again = false;
          await read();
        } while (again);
      };
      running = loop().finally(() => {
        running = undefined;
      });
      return running;
    },
    idle: () => running ?? Promise.resolve(),
  };
}
