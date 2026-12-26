/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `plugin.value(name, word)` (plugin › Values): one value of the scene, followed by its name as the scene changes, and
// edited by the key the panel's own row has, so both show one value and make one step.

import { batch, type ReadonlyState, State } from '@molstar/core/reactive';
import type { State as EngineState } from '@molstar/core/state';
import { nearest } from '@molstar/core/util/nearest';
import type { Transaction, Transactions, TxOutcome, TxSpec } from '@molstar/ui/commands/transactions';
import { howToCompose } from '../compose.js';
import type { EngineDataChange } from '../engine/bridge.js';
import type { StructSceneModel } from '../models/scene.js';
import type { Ref } from '../models/scene-types.js';
import { codeMessage } from '../reporting/codes.js';
import { codedError } from '../reporting/errors.js';
import { find, type Found, type NameIndex, nameIndex } from './names.js';
import type {
  ValueChoice,
  ValueKind,
  StructValue,
  StructValueId,
  ValueLimits,
  ValueOf,
  ValueOptions,
  ValueOutcome,
  ValueSource,
  ValueStatus,
  ValueTakes,
  StructValueWord,
} from './types.js';

export interface ValuesHost {
  readonly scene: StructSceneModel | undefined;
  readonly state: EngineState;
  readonly data: ReadonlyState<EngineDataChange>;
  readonly transactions: Transactions;
}

/** `plugin.value`. */
export type StructValueFn = <K extends StructValueId>(
  of: string,
  what: K,
  options?: ValueOptions<K>,
) => StructValue<ValueOf<K>, ValueTakes<K>>;

/** Words of features a composition may lack. */
const Elsewhere: Readonly<Record<string, string>> = { isovalue: 'volume' };
/** How long an element that never says it was let go of rests before it counts as let go of (ms). */
const RestMs = 3000;
/** A number's ends before it is there: a slider has some, and a page that reads them at once gets no error. */
const NoLimits: ValueLimits = { min: 0, max: 1, step: 0.01 };
/** How many of what it followed it goes back to. */
const WasMost = 8;
const Disposed = 'It is disposed: ask plugin.value for another';

/** The plugin's values: the words its parts say, and the ones a page follows, all let go of with it. */
export class StructValues {
  readonly #words = new Map<string, StructValueWord[]>();
  readonly #live = new Set<Followed>();

  constructor(private readonly host: ValuesHost) {}

  add(words: readonly StructValueWord[]): void {
    for (const w of words) this.#words.set(w.id, [...(this.#words.get(w.id) ?? []), w]);
  }

  #index: { readonly at: EngineDataChange; readonly index: NameIndex } | undefined;
  /** The scene's names now, read once a change. */
  readonly #names = (): NameIndex => {
    const at = this.host.data.value;
    if (this.#index?.at !== at) this.#index = { at, index: nameIndex(this.host.scene!, this.host.state) };
    return this.#index.index;
  };

  readonly value: StructValueFn = (of, what, given) => {
    const options = (given ?? {}) as Record<string, unknown>;
    const words = this.#words.get(what);
    const no = (problem: string) => {
      const code = 'struct.value.unknown';
      return codedError(code, codeMessage(code, { problem }), undefined, undefined, { known: [...this.#words.keys()] });
    };
    if (!words) throw no(this.#unknown(of, what));
    if (typeof of !== 'string' || !of.trim())
      throw no(`What has ${words[0].title} comes first, by its name: plugin.value('ligand', '${what}')`);
    for (const w of words) {
      const wrong = w.checkOptions?.(options);
      if (wrong) throw no(wrong);
    }
    const value = new Followed(this.host, this.#names, this.#words, words, of, options, () => this.#live.delete(value));
    this.#live.add(value);
    return value as never;
  };

  #unknown(of: unknown, what: unknown): string {
    const ids = [...this.#words.keys()];
    if (typeof of === 'string' && this.#words.has(of))
      return `The name comes first, then the word: plugin.value(${typeof what === 'string' ? `'${what}'` : "'ligand'"}, '${of}')`;
    const text = String(what);
    if (Object.hasOwn(Elsewhere, text))
      return `'${text}' comes with a feature this plugin lacks${howToCompose(Elsewhere[text])}`;
    const small = text.toLowerCase();
    const meant =
      [...this.#words.values()].flat().find((w) => w.id === small || w.aliases?.some((a) => a.toLowerCase() === small))
        ?.id ?? nearest(small, ids);
    return `There is no value '${text}'${meant ? `: write '${meant}'` : `; there is ${ids.join(', ')}`}`;
  }

  /** A new scene is there (a session opened): no value comes back to what it followed in the one before. */
  forget(): void {
    for (const v of this.#live) v.forget();
  }

  dispose(): void {
    for (const v of [...this.#live]) v.dispose();
  }
}

/** What it is bound to now. */
interface Bound {
  readonly refs: ReadonlySet<Ref>;
  readonly id: string;
  readonly source: ValueSource<unknown, unknown>;
  readonly choices: ReadonlyState<readonly ValueChoice[]> | undefined;
  readonly spec: TxSpec<unknown>;
  /** Its nodes are gone: nothing more is sent to them. */
  gone: boolean;
  readonly stop: () => void;
}

const sameLimits = (a: ValueLimits, b: ValueLimits) => a.min === b.min && a.max === b.max && a.step === b.step;

class Followed implements StructValue<unknown, unknown> {
  readonly #value = new State<unknown>(undefined);
  readonly #limits = new State<ValueLimits>(NoLimits, sameLimits);
  readonly #choices = new State<readonly ValueChoice[]>([]);
  readonly #status = new State<ValueStatus>('absent');
  readonly #message = new State<string | undefined>(undefined);
  readonly #of = new State<string | undefined>(undefined);
  readonly #busy = new State(false);
  readonly #failed = new State<string | undefined>(undefined);
  readonly kind: ValueKind;
  readonly label: string;
  readonly unit: string | undefined;
  readonly value = this.#value.asReadonly;
  readonly limits = this.#limits.asReadonly;
  readonly choices = this.#choices.asReadonly;
  readonly status = this.#status.asReadonly;
  readonly message = this.#message.asReadonly;
  readonly of = this.#of.asReadonly;
  readonly busy = this.#busy.asReadonly;
  readonly failed = this.#failed.asReadonly;

  readonly #host: ValuesHost;
  readonly #names: () => NameIndex;
  readonly #all: ReadonlyMap<string, readonly StructValueWord[]>;
  readonly #words: readonly StructValueWord[];
  readonly #name: string;
  readonly #options: Readonly<Record<string, unknown>>;
  readonly #onDispose: () => void;
  #found!: Found;
  #bound: Bound | undefined;
  /** The control's edit, from its first change to its release. */
  #tx: Transaction<unknown> | undefined;
  /** The edit was taken back (Undo) or what it was of is gone: the rest of the press is no edit of what comes next. */
  #over = false;
  /** What was asked last and cannot be: said until something else is asked. */
  #refused: string | undefined;
  /** The same of this press, for its release. */
  #isRefused = false;
  /** What it has followed, the first first: where one of them is there again (an undo), it is that. */
  #was: readonly ReadonlySet<Ref>[] = [];
  /** The scene's names when it was last read: whether what it moved to was there already. */
  #before: NameIndex | undefined;
  /** It follows another than it did, which is gone. */
  #isMoved = false;
  /** The scene moved while an edit of it was on its way: the name is read again as that ends. */
  #stale = false;
  /** The control of this press says itself when it is let go of (`gesture`). */
  #says = false;
  #rest: ReturnType<typeof setTimeout> | undefined;
  readonly #unlisten: () => void;
  #disposed = false;

  constructor(
    host: ValuesHost,
    names: () => NameIndex,
    all: ReadonlyMap<string, readonly StructValueWord[]>,
    words: readonly StructValueWord[],
    name: string,
    options: Readonly<Record<string, unknown>>,
    onDispose: () => void,
  ) {
    this.#host = host;
    this.#names = names;
    this.#all = all;
    this.#words = words;
    this.#name = name;
    this.#options = options;
    this.#onDispose = onDispose;
    this.kind = words[0].kind;
    this.label = words[0].label;
    this.unit = words[0].unit?.(options);
    this.#follow();
    this.#unlisten = host.data.listen((change) => {
      const b = this.#bound;
      // made again under its ref (a session opened): what was dragged was the one before
      if (b && change.removed.some((r) => b.refs.has(r))) this.#unbind(b);
      // an edit of it moves the scene at each send
      else if (b && this.#isEdited(b) && [...b.refs].every((r) => host.scene?.get(r))) {
        this.#stale = true;
        return;
      }
      this.#follow();
    });
  }

  readonly gesture = {
    begin: () => {
      this.#says = true;
    },
    commit: () => void this.commit(),
    cancel: () => this.cancel(),
  };

  readonly onChange = (value: unknown): void => {
    clearTimeout(this.#rest);
    if (this.#disposed) return;
    if (!this.#says) this.#rest = setTimeout(() => void this.#release(), RestMs);
    const b = this.#bound;
    if (value === undefined || this.#over) return;
    if (!b) {
      this.#refuse((this.#found as { message: string }).message);
      return;
    }
    if (this.#tx && this.#tx.phase !== 'open') {
      // released by another control of the same value: this one goes on; taken back, it does not
      const isBack = this.#tx.phase !== 'settled' && (this.#tx.phase !== 'committing' || this.#isCancelling(b));
      this.#tx = undefined;
      if (isBack) {
        this.#over = true;
        return;
      }
    }
    const next = b.source.write(value, this.#tx ? this.#tx.value : this.#now(b));
    this.#refuse('refused' in next ? next.refused : undefined);
    if ('refused' in next) return;
    this.#tx ??= this.#host.transactions.begin(b.spec);
    this.#tx.update(next.value);
  };

  readonly commit = (): Promise<ValueOutcome> => {
    return this.#release();
  };

  async #release(): Promise<ValueOutcome> {
    const tx = this.#take();
    const refused = this.#isRefused ? this.#refused : undefined;
    const over = this.#over;
    this.#over = this.#says = this.#isRefused = false;
    if (tx) return outcomeOf(await tx.commit());
    if (over) return no('struct.value.cancelled', 'Taken back before it was let go of');
    return refused === undefined ? { ok: true } : no('struct.value.refused', refused);
  }

  /** The control's edit, no longer its. */
  #take(): Transaction<unknown> | undefined {
    clearTimeout(this.#rest);
    const tx = this.#tx;
    this.#tx = undefined;
    return tx;
  }

  readonly cancel = (): void => {
    this.#over = this.#says = false;
    this.#refuse(undefined);
    void this.#take()?.cancel();
  };

  readonly set = async (value: unknown): Promise<ValueOutcome> => {
    if (this.#disposed) return no('struct.value.refused', Disposed);
    this.#over = this.#says = this.#isRefused = false;
    // (a control's own drag ends in it: one step)
    this.#take();
    const b = this.#bound;
    if (!b || this.#found.holder === undefined) {
      const { code, message } = this.#found as { code: string; message: string };
      return no(code, message);
    }
    const next = b.source.write(value, this.#now(b));
    this.#refuse('refused' in next ? next.refused : undefined);
    if ('refused' in next) return no('struct.value.refused', next.refused);
    return outcomeOf(await this.#host.transactions.edit(b.spec, next.value));
  };

  readonly dispose = (): void => {
    if (this.#disposed) return;
    this.#unlisten();
    void this.#release();
    this.#bound?.stop();
    this.#bound = undefined;
    this.#found = { code: 'struct.value.refused', message: Disposed };
    this.#tell();
    this.#disposed = true;
    this.#onDispose();
  };

  #refuse(why: string | undefined): void {
    this.#isRefused = why !== undefined;
    if (this.#refused === why) return;
    this.#refused = why;
    this.#tell();
  }

  #isEdited(b: Bound): boolean {
    const { transactions } = this.#host;
    const { value } = transactions.state(b.spec.key);
    return transactions.has(b.spec.key) || (value !== undefined && value.phase !== 'failed');
  }

  #isCancelling(b: Bound): boolean {
    return !!this.#host.transactions.state(b.spec.key).value?.cancelling;
  }

  /** What there is, an edit on its way included. */
  #now({ spec }: Bound): unknown {
    const { transactions } = this.#host;
    return transactions.has(spec.key) ? transactions.value(spec.key).value : spec.read.value;
  }

  /** The name read again. */
  #follow(): void {
    const { scene, state, transactions } = this.#host;
    if (!scene || this.#disposed) return;
    this.#stale = false;
    const names = this.#names();
    this.#found = find(this.#words, this.#name, scene, state, names, this.#was, this.#all);
    const { holder } = this.#found;
    const source = holder?.word.source(holder.nodes, this.#options);
    // (the key too: a picture of another type has its level elsewhere)
    const id = holder && [source!.spec.key, source!.keys, ...holder.nodes.map((n) => n.id)].join('\0');
    if (this.#bound && this.#bound.id !== id) this.#unbind(this.#bound);
    if (holder && source && !this.#bound) {
      const { key, read } = source.spec;
      const choices = source.choices?.();
      const tell = () => {
        const b = this.#bound;
        if (this.#stale && b && !this.#isEdited(b)) this.#follow();
        else this.#tell();
      };
      const offs = [
        read.listen(tell),
        transactions.value(key).listen(tell),
        transactions.state(key).listen(tell),
        ...(choices ? [choices.listen(tell)] : []),
        ...(source.follows ? [source.follows.listen(tell)] : []),
      ];
      const bound: Bound = {
        refs: new Set(holder.nodes.map((n) => n.id)),
        id: id!,
        source,
        choices,
        spec: {
          ...source.spec,
          send: (v, o) => (bound.gone ? Promise.resolve({ ok: true }) : source.spec.send(v, o)),
        },
        gone: false,
        stop: () => {
          for (const off of offs) off();
        },
      };
      this.#bound = bound;
      this.#remember(bound.refs, scene);
    }
    this.#before = names;
    this.#tell();
  }

  /** What it follows now, among what it has followed: it moved where it is another that was there already. */
  #remember(refs: ReadonlySet<Ref>, scene: StructSceneModel): void {
    const has = (of: ReadonlySet<Ref>) => [...refs].some((r) => of.has(r));
    const at = this.#was.findIndex(has);
    this.#isMoved =
      at > 0 ||
      (at < 0 &&
        this.#was.length > 0 &&
        !this.#was.some((w) => [...w].some((r) => scene.get(r))) &&
        !!this.#before?.all.some((p) => refs.has(p.node.id)));
    // (one made again in the place of another, an update's, is no move, and nothing comes back to the other)
    this.#was = at >= 0 ? this.#was.slice(0, at + 1) : [...(this.#isMoved ? this.#was : []), refs].slice(-WasMost);
  }

  /** Its scene is a new one: what it followed before is nothing to come back to. */
  forget(): void {
    this.#was = [];
    this.#isMoved = false;
    this.#follow();
  }

  /** What it was bound to is no longer what the name means: an edit of it is taken back from what is left of it. */
  #unbind(b: Bound): void {
    b.gone = ![...b.refs].some((r) => this.#host.scene?.get(r)) || this.#isMadeAgain(b);
    b.stop();
    this.#bound = undefined;
    const tx = this.#take();
    if (!tx) return;
    this.#over = true;
    if (!this.#says) this.#rest = setTimeout(() => void this.#release(), RestMs);
    void tx.cancel();
  }

  #isMadeAgain(b: Bound): boolean {
    const removed = this.#host.data.value.removed.filter((r) => b.refs.has(r));
    return removed.length === b.refs.size;
  }

  #tell(): void {
    if (this.#disposed) return;
    const b = this.#bound;
    const { holder } = this.#found;
    batch(() => {
      this.#of.set(holder?.label);
      if (!b || !holder) {
        this.#value.set(undefined);
        this.#limits.set(NoLimits);
        this.#choices.set([]);
        this.#busy.set(false);
        this.#failed.set(undefined);
        this.#status.set('absent');
        this.#message.set((this.#found as { message: string }).message);
        return;
      }
      const now = this.#now(b);
      const tx = this.#host.transactions.state(b.spec.key).value;
      const failed = this.#refused ?? (tx?.phase === 'failed' ? tx.reason : undefined);
      const busy = tx?.phase === 'committing';
      this.#limits.set(b.source.limits?.(now) ?? NoLimits);
      this.#value.set(b.source.read(now));
      this.#choices.set(b.choices?.value ?? []);
      this.#busy.set(busy);
      this.#failed.set(failed);
      this.#status.set(failed !== undefined ? 'failed' : busy ? 'busy' : 'ready');
      const { also, name } = this.#found as { also: number; name: (isWhole?: boolean) => string };
      this.#message.set(
        failed ??
          (this.#isMoved ? `What '${this.#name}' was is gone: this is '${name(true)}'` : undefined) ??
          b.source.note?.(now) ??
          (also ? `'${this.#name}' is ${also} more there now: this is still '${name()}'` : undefined),
      );
    });
  }
}

const no = (code: string, message: string): ValueOutcome => ({ ok: false, code, message });

const outcomeOf = (o: TxOutcome): ValueOutcome =>
  o.ok ? { ok: true } : no(o.phase === 'failed' ? 'struct.value.failed' : 'struct.value.cancelled', o.reason);
