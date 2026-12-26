/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Optimistic transactions (commands §4.8): one person's edit of one key shows at once, is sent as the latest value with
// one send in flight, ends as one history step (its gesture, ended at commit: §4.6 `endGesture`), and settles into the
// authoritative value or rolls back with its reason. Headless; the keys are opaque here (an area's key function makes
// them, and the area's read model lays the optimistic values over the committed ones).

import {
  batch,
  derive,
  KeyedState,
  listen,
  type Observable,
  type ReadonlyState,
  State,
  Subject,
} from '@molstar/core/reactive';
import type { OwnAction } from '../components/action/action.js';
import { type FieldGesture, heldEdit } from '../components/field/field-binding.js';
import { DomHost } from '../dom/host.js';
import { type CommandRun, progressOf } from './run-queue.js';

/** Where a transaction is: `open` (being edited), `committing` (released, its sends finishing), then ended. */
export type TxPhase = 'open' | 'committing' | 'settled' | 'failed' | 'cancelled';

/**
 * A key's transaction as views read it (`state(key)`): its phase and, once rolled back, why. On its way is `committing`
 * alone: one still open is in the person's hand.
 */
export interface TxState {
  readonly phase: TxPhase;
  readonly gesture: string;
  readonly label?: string;
  readonly reason?: string;
  /** While `committing`: the run of its send in flight (its progress), found by the gesture. */
  readonly run?: CommandRun<any>;
  /** A cancel waits for the send in flight to end. */
  readonly cancelling?: boolean;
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
  /**
   * Sends a value (a command run with these options: one history step, stopped by the signal); a refusal or a throw
   * rolls back. One that does not read its signal is waited for.
   */
  send(value: T, options: { readonly gesture: string; readonly signal: AbortSignal }): Promise<TxSent>;
  /** Default `Object.is`; a form passes its param's own. */
  readonly equals?: (a: T, b: T) => boolean;
  /** Judged at commit only (§4.8: an intermediate value is allowed); a reason refuses and rolls back. */
  readonly validate?: (value: T) => string | undefined;
  /** Default true: each update is sent (latest wins). False: one send at commit (a command that re-makes). */
  readonly live?: boolean;
  /**
   * Its sends take long beside the lane (a fetch, a computation, then a short edit): History's Undo does not wait for a
   * released one, which ends as a step of its own.
   */
  readonly background?: boolean;
  readonly label?: string;
}

export interface Transaction<T> {
  readonly key: string;
  /** Its runs' gesture, shared with the one it took over (a second press on its way). */
  readonly gesture: string;
  /** What a cancel puts back: the authoritative value at begin, or the value of the one it took over. */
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
  /** Drops the optimistic value: stops the send in flight, puts back what landed within its gesture (no step). */
  cancel(reason?: string): Promise<TxOutcome>;
  /** How it ended, whoever ended it (a commit, a cancel, a send refused mid-drag, Undo, a retire). */
  readonly outcome: Promise<TxOutcome>;
}

/** A key as a field takes it (`Transactions.field`). */
export interface TxField<T> {
  readonly value: ReadonlyState<T>;
  readonly gesture: FieldGesture;
  readonly busy: ReadonlyState<boolean>;
  readonly failed: ReadonlyState<string | undefined>;
  onChange(value: T): void;
}

/** What the manager asks of its host: a gesture's step ends (`discard`: it was put back, no step). */
export interface TransactionHost {
  endGesture(gesture: string, options: { readonly discard: boolean }): void;
  /** Resolves once what is set now is painted (commands §4.7), none where nothing will be: no send waits. */
  painted?(): Promise<void> | undefined;
  /** Every run in flight: a key's is found by its gesture. */
  readonly runs?: ReadonlyState<readonly CommandRun<any>[]>;
}

/** A rollback, as the status line and a field say it. */
export interface TxFailure {
  readonly key: string;
  readonly reason: string;
}

const Cancelled = 'Cancelled.';
const DroppedReason = /* @__PURE__ */ new DOMException(Cancelled, 'AbortError');
/** Whether a send was stopped by a drop: one that wrote in several places puts none of them back (what is there is another). */
export const isDropped = (signal: AbortSignal): boolean => signal.reason === DroppedReason;
/** A send that took longer may have held the page's thread over a frame (ms): the next one waits for the paint. */
const FrameMs = 1000 / 60;
let serial = 0;

/** What the engine has of a key over one gesture: a transaction's, and of those that took it over on its way. */
interface Line<T> {
  readonly gesture: string;
  /** Before any send. */
  readonly origin: T;
  /** Now: the last value that landed, else `origin`. */
  at: T;
  /** The last value sent: `at`, or the one on its way. */
  last: T;
  /** Whether one was sent: there is a step to end. */
  sent: boolean;
  /** What the read held as the last send landed, in a list of one. */
  left?: readonly [T];
  /** The last send took longer than a frame. */
  slow: boolean;
}

class Tx<T> implements Transaction<T> {
  phase: TxPhase = 'open';
  value: T;
  base: T;
  readonly line: Line<T>;
  readonly live: boolean;
  readonly equals: (a: T, b: T) => boolean;
  inflight: Promise<void> | undefined;
  hasQueued = false;
  queued: T | undefined;
  failure: string | undefined;
  /** Why it was cancelled, once it is. */
  cancelled: string | undefined;
  done: Promise<TxOutcome> | undefined;
  /** Another took it over: its step is that one's to end, what it landed that one's to put back. */
  taken = false;
  /** Ended (or retired): nothing after it changes the outcome. */
  ended = false;
  /** Stops its sends; a put-back has a signal of its own. */
  readonly abort = new AbortController();
  #resolve!: (o: TxOutcome) => void;
  readonly outcome = new Promise<TxOutcome>((r) => {
    this.#resolve = r;
  });

  /** @internal Ended from outside (a retire, a drop): nothing more is sent, nothing put back. */
  _stopped(reason = Cancelled): void {
    this.failure ??= reason;
    this.#drop();
    this.phase = 'cancelled';
    this.ended = true;
    this.abort.abort(DroppedReason);
    const out: TxOutcome = { ok: false, phase: 'cancelled', reason };
    this.done ??= Promise.resolve(out);
    this.#resolve(out);
  }

  constructor(
    readonly manager: Transactions,
    readonly spec: TxSpec<T>,
    base: T,
    /** The one on its way that it takes over, until that one ended. */
    public prev?: Tx<T>,
  ) {
    this.base = base;
    this.value = base;
    this.live = spec.live !== false;
    this.equals = spec.equals ?? Object.is;
    if (prev) prev.taken = true;
    this.line = prev?.line ?? {
      gesture: `tx:${++serial}`,
      origin: base,
      at: base,
      last: base,
      sent: false,
      slow: false,
    };
  }

  get key() {
    return this.spec.key;
  }

  get gesture() {
    return this.line.gesture;
  }

  get committed(): T {
    return this.spec.read.value;
  }

  update(value: T): void {
    if (this.phase !== 'open' || this.equals(this.value, value)) return;
    this.value = value;
    this.manager._show(this, value);
    if (this.live) this.#queue(value);
  }

  #queue(value: T): void {
    this.hasQueued = true;
    this.queued = value;
    this.pump();
  }

  #drop(): void {
    this.hasQueued = false;
    this.queued = undefined;
  }

  /**
   * Sends the queued value unless one is in flight (latest wins: one in flight, one queued): at once, or after what it
   * waits for, when the latest may be another, or none.
   */
  pump(): void {
    if (this.inflight || !this.hasQueued || this.failure !== undefined) return;
    const wait = this.#wait();
    this.inflight = (wait ? wait.then(() => this.#next()) : this.#next()).then((r) => {
      this.inflight = undefined;
      if (r !== undefined) this.fail(r);
      else this.pump();
    });
  }

  /** What a send waits for (§4.8): the one it takes over; the paint of its value, before the first and after a slow one. */
  #wait(): Promise<void> | undefined {
    const { prev, line } = this;
    if (prev) {
      // back at what the engine has: the one on its way is for nothing
      prev.yield(this.equals(this.queued as T, line.at));
      return this.#after(prev).then(() => this.#wait());
    }
    return line.sent && !line.slow ? undefined : this.manager._painted();
  }

  /** Once the one it takes over ended; one that did not come about leaves its own base to go back to. */
  async #after(prev: Tx<T>): Promise<void> {
    await prev.done;
    if (this.prev !== prev) return;
    this.prev = undefined;
    if (prev.phase !== 'settled') this.base = prev.base;
  }

  /** Taken over by one with a value: what waits here is not sent; `stop`: what is on its way is stopped too. */
  yield(stop: boolean): void {
    this.#drop();
    if (stop) this.abort.abort();
    this.prev?.yield(stop);
  }

  /** The latest value sent, unless there is none or the engine has it: undefined when it landed, else why not. */
  #next(): Promise<string | undefined> {
    const value = this.queued as T;
    const send = this.hasQueued && !this.equals(value, this.line.at);
    this.#drop();
    return send ? this.#send(value, this.abort.signal) : Promise.resolve(undefined);
  }

  /** One send: undefined when it landed, else why not. */
  async #send(value: T, signal: AbortSignal): Promise<string | undefined> {
    const { line } = this;
    if (this.ended) return this.failure;
    const from = DomHost.now();
    line.sent = true;
    line.last = value;
    let reason: string | undefined;
    try {
      const r = await this.spec.send(value, { gesture: line.gesture, signal });
      if (!r.ok) reason = r.message ?? 'Failed.';
    } catch (e) {
      reason = e instanceof Error ? e.message : String(e);
    }
    line.slow = DomHost.now() - from > FrameMs;
    if (reason === undefined) {
      line.at = value;
      line.left = [this.committed];
    } else line.last = line.at;
    return reason;
  }

  /** A send refused: the rest is dropped; an open one rolls back now (a commit in progress rolls back itself). */
  fail(reason: string): void {
    if (this.failure !== undefined) return;
    this.failure = reason;
    this.#drop();
    if (this.phase !== 'open') return;
    this.phase = 'committing';
    this.manager._phase(this);
    this.done = this.#rollBack('failed', reason);
  }

  async drain(): Promise<void> {
    while (this.inflight) await this.inflight;
    if (this.prev) await this.#after(this.prev);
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
    // again where the one it took over did not land the same value
    do {
      if (!this.equals(this.line.last, this.value)) this.#queue(this.value);
      await this.drain();
      if (this.ended) return this.#ended('cancelled');
      if (this.cancelled !== undefined) return this.#rollBack('cancelled', this.cancelled);
      if (this.taken && this.abort.signal.aborted && !this.equals(this.line.at, this.value))
        return this.#ended('cancelled', Cancelled);
      if (this.failure !== undefined) return this.#rollBack('failed', this.failure);
    } while (!this.taken && !this.equals(this.line.last, this.value));
    // written over since by another run: what is let go of is what was asked last (commands §4.8)
    const { left } = this.line;
    if (!this.taken && left && !this.equals(this.committed, left[0]) && !this.equals(this.committed, this.value)) {
      const reason = await this.#send(this.value, this.abort.signal);
      if (this.cancelled !== undefined) return this.#rollBack('cancelled', this.cancelled);
      if (reason !== undefined) return this.#rollBack('failed', reason);
    }
    // settled at the last send's end (commands §4.8): a host's read models move inside its runs, so the read holds
    // what the engine made of the value by then (the value itself, or what it normalised it to, unchanged included)
    return this.#ended('settled');
  }

  cancel(reason = Cancelled): Promise<TxOutcome> {
    if (this.ended || this.cancelled !== undefined) return this.done ?? this.outcome;
    this.cancelled = reason;
    this.#drop();
    this.abort.abort();
    this.phase = 'committing';
    this.manager._phase(this);
    return (this.done ??= this.#rollBack('cancelled', reason));
  }

  /**
   * Rolled back (a cancel, a refusal, a send refused mid-drag): what is on its way stopped or waited for, what landed
   * put back to `base` within the gesture; a put-back that fails leaves the step as the engine has it.
   */
  async #rollBack(phase: 'failed' | 'cancelled', reason: string): Promise<TxOutcome> {
    this.#drop();
    this.abort.abort();
    await this.drain();
    if (!this.taken && !this.equals(this.line.at, this.base)) await this.#send(this.base, new AbortController().signal);
    return this.#ended(phase, reason);
  }

  /** Ends it: the overlay goes in one flush, the gesture's step ends. Once only (a retire ends it first). */
  #ended(phase: 'settled' | 'failed' | 'cancelled', reason?: string): Promise<TxOutcome> {
    if (this.ended) return this.outcome;
    this.ended = true;
    this.phase = phase;
    // no step where it ends as it began
    const { line } = this;
    if (line.sent && !this.taken) this.manager._endGesture(line.gesture, this.equals(line.at, line.origin));
    this.manager._end(this, reason);
    const out: TxOutcome = phase === 'settled' ? { ok: true } : { ok: false, phase, reason: reason ?? Cancelled };
    this.#resolve(out);
    return Promise.resolve(out);
  }
}

const sameState = (a: TxState, b: TxState) =>
  a.phase === b.phase &&
  a.gesture === b.gesture &&
  a.reason === b.reason &&
  a.label === b.label &&
  a.run === b.run &&
  a.cancelling === b.cancelling;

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

  readonly #offRuns: () => void;

  constructor(host: TransactionHost) {
    this.#host = host;
    this.#offRuns = host.runs
      ? listen(host.runs, () => {
          for (const tx of this.#txs.values()) if (tx.phase === 'committing') this.#phase(tx);
        })
      : () => {};
  }

  /**
   * Opens a transaction on `spec.key`; an open one on the key is committed first (a second press), and one on its way
   * is taken over: its gesture goes on, so both are one step, none when they end where they began.
   */
  begin<T>(spec: TxSpec<T>): Transaction<T> {
    const old = this.#txs.get(spec.key) as Tx<T> | undefined;
    // its base is what the first one sends (its value), so a cancel of the second puts the first one's back, never the
    // value from before it
    const tx = new Tx<T>(this, spec, old ? old.value : spec.read.value, old);
    if (old?.phase === 'open') void old.commit();
    if (this.#retired) {
      tx._stopped();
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

  /**
   * A toggle's edit as an action (action §5), for a switch, an eye, a menu's row: `on` at what was asked at once, `busy`
   * while that is on its way, `failed` with the reason until the next press; a press asks for the other value, on its
   * way too. Made once, by the model.
   */
  action(look: Pick<OwnAction, 'label' | 'icon' | 'keys' | 'reason' | 'danger'>, spec: TxSpec<boolean>): OwnAction {
    const state = this.state(spec.key);
    const on = derive([spec.read, this.value(spec.key)], (now, asked) => (asked as boolean | undefined) ?? now);
    return {
      ...look,
      on,
      busy: derive(state, (s) => s?.phase === 'committing'),
      progress: derive(state, (s) => progressOf(s?.run)),
      failed: derive(state, (s) => (s?.phase === 'failed' ? s.reason : undefined)),
      again: true,
      run: () => void this.edit(spec, !on.value),
    };
  }

  /**
   * A key as a field edits it (field §3), for a slider, a `ColorButton`: spread on it. A press to its release is one
   * step, what was asked shows at once and goes back when it fails.
   */
  field<T>(spec: TxSpec<T>): TxField<T> {
    const state = this.state(spec.key);
    const held = heldEdit(() => this.begin(spec));
    return {
      value: derive([spec.read, this.value(spec.key)], (now, asked) => (this.has(spec.key) ? (asked as T) : now)),
      onChange: held.set,
      gesture: held.gesture,
      busy: derive(state, (s) => s?.phase === 'committing'),
      failed: derive(state, (s) => (s?.phase === 'failed' ? s.reason : undefined)),
    };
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

  /**
   * Cancels every open transaction (History's Undo: the person's latest intent), waiting for them to end, and for those
   * released, whose step it is to undo (a `background` one released is left to its work).
   */
  async cancelAll(reason = Cancelled): Promise<void> {
    await Promise.all(
      [...this.#live].filter((tx) => !tx.done || !tx.spec.background).map((tx) => tx.done ?? tx.cancel(reason)),
    );
  }

  /**
   * Drops the transactions on the keys `is` picks, open or released: what they edit is no longer there, or another under
   * the same key (a document shown in place of another). Cancelled at once; nothing more is sent, nothing put back, no
   * step, and the rest of the press changes nothing.
   */
  drop(is: (key: string) => boolean, reason = Cancelled): void {
    for (const tx of [...this.#live]) {
      if (!is(tx.key)) continue;
      tx._stopped(reason);
      if (tx.line.sent && !tx.taken) this._endGesture(tx.gesture, true);
      this._end(tx, reason);
    }
  }

  /** Retired with its manager: every transaction ends cancelled, nothing more is sent. */
  retire(): void {
    this.#retired = true;
    this.#offRuns();
    for (const tx of [...this.#live]) {
      tx._stopped();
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
  _painted(): Promise<void> | undefined {
    return this.#host.painted?.();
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
    const run = tx.phase === 'committing' ? this.#host.runs?.value.find((r) => r.gesture === tx.gesture) : undefined;
    return {
      phase: tx.phase,
      gesture: tx.gesture,
      ...(tx.spec.label !== undefined ? { label: tx.spec.label } : {}),
      ...(run ? { run } : {}),
      ...(tx.cancelled !== undefined && tx.phase === 'committing' ? { cancelling: true } : {}),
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
