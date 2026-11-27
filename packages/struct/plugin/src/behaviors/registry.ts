/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The behavior registry (plugin › Behaviors): the entries in registration order, each with its three layers (the
// composition's, the host's for the run, the person's kept), and the delivery of the plugin's occurrences to them: in
// registration order, before the host's listeners; a group's own held and delivered when it commits, dropped when it
// rolls back; a run's origin and depth from its trigger (a later run's: the narrowest it was triggered by), the chain
// bounded by `config.behaviors.maxDepth`. A behavior that throws is unregistered and listed `failed`; nothing it opened
// calls it after.

import { type ReadonlyState, State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { checkArgs } from '@molstar/ui/commands/validate';
import { type Ambient, narrower } from '../commands/runner.js';
import type { StructCommandManager } from '../commands/table.js';
import type { RunScope, StructModels, StructResult } from '../commands/types.js';
import { codeMessage } from '../reporting/codes.js';
import { codedError, isCodedError, type StructCode } from '../reporting/errors.js';
import type { StructIssue } from '../reporting/log.js';
import type {
  BehaviorHandle,
  BehaviorInfo,
  GestureInput,
  KeyInput,
  StructBehavior,
  StructBehaviorContext,
  StructBehaviorParamsContext,
} from './types.js';

/** Where an occurrence comes from: the scope of the run that caused it (its origin) and the chain's depth. */
export interface Source {
  readonly scope: RunScope;
  readonly depth: number;
}

/** A change made outside any run: the host's (the UI theme, a port). */
export const HostSource: Source = { scope: { origin: 'host' }, depth: 0 };
/** A person's gesture (a pointer, a key): what the pointer events are emitted with. */
export const PersonScope: RunScope = { origin: 'person' };
const PersonSource: Source = { scope: PersonScope, depth: 0 };

export function sourceOf(scope: RunScope | undefined): Source {
  if (scope === PersonScope) return PersonSource;
  return scope ? { scope, depth: typeof scope.depth === 'number' ? scope.depth : 0 } : HostSource;
}

/** Both at once: the scope that may do less, the deeper depth (what a later run of either takes). */
function narrowest(a: Source | undefined, b: Source): Source {
  if (!a) return b;
  const scope = narrower(b.scope, a.scope) ? b.scope : a.scope;
  return { scope, depth: Math.max(a.depth, b.depth) };
}

/** A layer of a behavior's settings: its on/off and the params it changes. */
export interface BehaviorLayer {
  readonly enabled?: boolean;
  readonly params?: object;
}

type Fn = (v: any) => any;

interface StateSub {
  readonly entry: Entry;
  readonly state: ReadonlyState<unknown>;
  readonly fn: Fn;
  last: unknown;
}

interface Live {
  readonly ctl: AbortController;
  handle?: BehaviorHandle<any>;
  readonly events: [kind: string, fn: Fn][];
  readonly states: StateSub[];
  readonly gestures: [pattern: string, fn: Fn][];
  readonly keys: [scope: string, fn: Fn][];
  readonly offs: (() => void)[];
  /** The trigger being delivered now: the origin and depth of the runs its handler starts. */
  current: Source | undefined;
  /** The narrowest trigger it was given: what a run started later (after an await, a debounce) takes. */
  seen: Source;
}

interface Entry {
  behavior: StructBehavior<any>;
  readonly owner: string;
  defaults: { readonly enabled: boolean; readonly params: object };
  /** Params from the engine not read yet (plugin › Behaviors › Composed): read on `params` or when switched on. */
  lazy?: { readonly ctx: StructBehaviorParamsContext; readonly patch: BehaviorLayer };
  resolving?: Promise<void>;
  host: BehaviorLayer;
  person: BehaviorLayer;
  state: 'on' | 'off' | 'failed';
  issue?: StructIssue;
  last?: { readonly command: string; readonly outcome: StructResult };
  live?: Live;
}

export interface BehaviorRegistryOptions {
  readonly models: StructModels;
  readonly commands: () => StructCommandManager;
  report(issue: StructIssue): void;
  /** `config.behaviors.maxDepth`. */
  readonly maxDepth: number;
  /** The scope of a change made now (the narrowest run in flight), and whether the open group holds it. */
  ambient(): Ambient | undefined;
  /** An id that is a command though not registered now (a generated one, EC-10): `hasCommand` says yes. */
  accepts?(id: string): boolean;
  /** Work settle waits for: a behavior's params read from the engine. */
  track?(work: Promise<unknown>): void;
}

/** The person's kept layers (`settings` under `behaviors.<id>`, plugin › Behaviors › Layers). */
export interface KeptLayers {
  read(): Readonly<Record<string, unknown>>;
  write(id: string, layer: BehaviorLayer | undefined): void;
  listen(fn: () => void): () => void;
}

const plain = (v: unknown): v is Record<string, unknown> => !!v && typeof v === 'object' && !Array.isArray(v);

/**
 * `patch` over `base` key by key; a table (an object param) by entry, an entry's `undefined` removing it from the
 * layer, so the layer below shows again (plugin › Behaviors › Params).
 */
export function mergeParams(base: object, patch: object | undefined): object {
  if (!patch) return base;
  const out: Record<string, unknown> = { ...base };
  for (const [k, v] of Object.entries(patch)) {
    if (v === undefined) continue;
    const b = out[k];
    out[k] = plain(v) && (plain(b) || b === undefined) ? byEntry(plain(b) ? b : {}, v) : v;
  }
  return out;
}

function byEntry(base: Record<string, unknown>, patch: Record<string, unknown>): Record<string, unknown> {
  const out = { ...base, ...patch };
  for (const [k, v] of Object.entries(patch)) if (v === undefined) delete out[k];
  return out;
}

/**
 * A layer's problem under the behavior's params, as `checkArgs` says it (`params.<name>`), then the behavior's own
 * `check` (what a `Value` param holds: a table's entries).
 */
export function paramsProblem(behavior: StructBehavior<any>, params: unknown) {
  if (!plain(params)) return { field: 'params', message: '"params" takes an object.', allowed: ['an object'] };
  return checkArgs(behavior.params as PD.Params, params, 'params.') ?? behavior.check?.(params);
}

const Aborted: StructResult = { ok: false, code: 'aborted', message: 'The behavior was switched off' };

function matches(pattern: string, name: string) {
  return (
    pattern === '*' ||
    pattern === name ||
    (pattern.startsWith('*.') && name.endsWith(pattern.slice(1))) ||
    (pattern.endsWith('.*') && name.startsWith(pattern.slice(0, -1)))
  );
}

export class BehaviorRegistry {
  readonly #o: BehaviorRegistryOptions;
  readonly #entries = new Map<string, Entry>();
  readonly #model = new State<readonly BehaviorInfo[]>([]);
  /** Per kind: the listeners as a list replaced on change (a delivery keeps the one it started with), and the live set. */
  readonly #listeners = new Map<string, { list: Fn[]; live: Set<Fn> }>();
  /** The kinds whose listener threw and is being said: never told it again, and a throw meanwhile not said. */
  readonly #throwing = new Set<string>();
  #kept: KeptLayers | undefined;
  #unkept: (() => void) | undefined;
  #held = false;
  #queue: [kind: string, event: unknown, source: Source][] = [];
  /** A group's state changes, each with the narrowest scope it changed in. */
  readonly #pending = new Map<StateSub, Source>();
  readonly #said = new Set<string>();

  constructor(options: BehaviorRegistryOptions) {
    this.#o = options;
  }

  /** `plugin.models.behaviors`. */
  get model(): ReadonlyState<readonly BehaviorInfo[]> {
    return this.#model.asReadonly;
  }

  list(): readonly BehaviorInfo[] {
    return this.#model.value;
  }

  has(id: string): boolean {
    return this.#entries.has(id);
  }

  get(id: string): StructBehavior<any> | undefined {
    return this.#entries.get(id)?.behavior;
  }

  enabled(id: string): boolean {
    const e = this.#entries.get(id);
    return !!e && this.#enabled(e);
  }

  /** The person's layers: read now (each checked, a bad one dropped) and re-read when another tab writes them. */
  keep(kept: KeptLayers): void {
    this.#kept = kept;
    this.#unkept = kept.listen(() => {
      for (const e of this.#entries.values()) {
        const before = JSON.stringify(e.person);
        if (!e.lazy) e.person = this.#keptLayer(e.behavior);
        // another tab's write: the person's
        if (JSON.stringify(e.person) !== before) this.#apply(e, PersonSource, true);
      }
      this.#publish();
    });
  }

  /**
   * Adds a behavior with the composition's patch (`overrides[id]`, or a host's params at register), then the person's
   * kept layer, and registers it when on. A duplicate id throws `struct.behavior.duplicate-id`.
   */
  add(
    behavior: StructBehavior<any>,
    owner: string,
    patch: BehaviorLayer = {},
    source: Source = HostSource,
    paramsContext?: StructBehaviorParamsContext,
  ): void {
    const lazy = typeof behavior.params === 'function';
    if (lazy && !paramsContext) {
      const code = 'struct.behavior.invalid';
      throw codedError(
        code,
        codeMessage(code, { id: behavior.id, problem: 'its params are a built-in’s, from the engine' }),
      );
    }
    if (this.#entries.has(behavior.id)) {
      const code = 'struct.behavior.duplicate-id';
      const other = this.#entries.get(behavior.id)!.owner;
      throw codedError(code, codeMessage(code, { id: behavior.id, owner: other }), undefined, undefined, {
        id: behavior.id,
        owners: [other, owner],
      });
    }
    const params = lazy
      ? (patch.params ?? {})
      : mergeParams(PD.getDefaultValues(behavior.params as PD.Params), patch.params);
    const entry: Entry = {
      behavior,
      owner,
      defaults: { enabled: patch.enabled ?? behavior.enabled ?? true, params },
      host: {},
      // the person's layer read with the params
      person: lazy ? {} : this.#keptLayer(behavior),
      state: 'off',
      ...(lazy ? { lazy: { ctx: paramsContext!, patch } } : {}),
    };
    this.#entries.set(behavior.id, entry);
    if (this.#enabled(entry)) this.#on(entry, source);
    this.#publish();
  }

  /**
   * The behavior with its params read (plugin › Behaviors › Composed): from the engine once, at the first ask (its
   * params, its switch on); a failure lists it `failed` with `struct.behavior.params-failed`, said once, and rejects.
   */
  async resolve(id: string): Promise<StructBehavior<any>> {
    const e = this.#entry(id);
    const lazy = e.lazy;
    if (!lazy) return e.behavior;
    if (!e.resolving) {
      e.resolving = (async () => {
        const params = (await (e.behavior.params as (c: unknown) => PD.Params)(lazy.ctx)) as PD.Params;
        const b = { ...e.behavior, params };
        const problem = lazy.patch.params && paramsProblem(b, lazy.patch.params);
        if (problem) throw new Error(problem.message);
        e.behavior = b;
        e.defaults = { ...e.defaults, params: mergeParams(PD.getDefaultValues(params), lazy.patch.params) };
        e.lazy = undefined;
        e.person = this.#keptLayer(b);
      })().catch((err: unknown) => {
        const code = 'struct.behavior.params-failed';
        e.resolving = undefined;
        e.state = 'failed';
        e.issue = { code, severity: 'warning', message: codeMessage(code, { id, message: String(err) }), source: id };
        this.#o.report(e.issue);
        this.#publish();
        throw err;
      });
      this.#o.track?.(e.resolving.catch(() => {}));
    }
    await e.resolving;
    return e.behavior;
  }

  /** New params in a layer (the host's for the run, the person's kept), checked before by the caller. */
  update(id: string, params: object, layer: 'host' | 'person', source: Source): boolean {
    const e = this.#entry(id);
    const before = this.#params(e);
    const now = e[layer];
    this.#setLayer(e, layer, { ...now, params: mergeParams(now.params ?? {}, params) });
    const changed = JSON.stringify(before) !== JSON.stringify(this.#params(e));
    this.#apply(e, source, changed);
    this.#publish();
    return changed;
  }

  /** On or off in a layer; on again registers a failed one. Off keeps it listed with its params. */
  setEnabled(id: string, on: boolean, layer: 'host' | 'person', source: Source): boolean {
    const e = this.#entry(id);
    const was = e.state;
    this.#setLayer(e, layer, { ...e[layer], enabled: on });
    if (on && e.state === 'failed') e.state = 'off';
    this.#apply(e, source);
    this.#publish();
    return e.state !== was;
  }

  /** Removes it: unregistered and no longer listed; a kept preference stays for the next start. */
  remove(id: string): void {
    const e = this.#entry(id);
    this.#off(e);
    this.#entries.delete(id);
    this.#publish();
  }

  /** Forgets the person's layer (kept no more): back to the host's, else the composition's. */
  reset(id: string | undefined, source: Source): void {
    for (const e of id === undefined ? [...this.#entries.values()] : [this.#entry(id)]) {
      const before = JSON.stringify(this.#params(e));
      this.#setLayer(e, 'person', {});
      if (e.state === 'failed') e.state = 'off';
      this.#apply(e, source, JSON.stringify(this.#params(e)) !== before);
    }
    this.#publish();
  }

  // --- Delivery ----------------------------------------------------------------------------------------------------

  /** Whether anyone would hear an occurrence of `kind`: an event object is made only then (allocates nothing). */
  wants(kind: string): boolean {
    if (this.#listeners.get(kind)?.live.size) return true;
    return this.#behaviorsWant(kind);
  }

  /** A host listener of `kind` threw: said in the log, the others still hear (EC-383). */
  threw(kind: string, e: unknown): void {
    // a report's own `issue` and `log` occurrences reach listeners too: a throw while one is said is not said again,
    // and the kind that threw does not hear the report of it (else a throwing `issue` listener recurses)
    if (this.#throwing.size) return;
    this.#throwing.add(kind);
    try {
      const code = 'struct.behavior.listener-threw';
      this.#o.report({ code, severity: 'error', message: codeMessage(code, { kind, message: messageOf(e) }) });
    } finally {
      this.#throwing.delete(kind);
    }
  }

  /** A host's listener: hears each occurrence after the behaviors, or as it comes inside a group. */
  listen(kind: string, fn: (e: unknown) => void): () => void {
    let l = this.#listeners.get(kind);
    if (!l) this.#listeners.set(kind, (l = { list: [], live: new Set() }));
    const entry = l;
    if (!entry.live.has(fn)) {
      entry.live.add(fn);
      entry.list = [...entry.list, fn];
    }
    return () => {
      if (!entry.live.delete(fn)) return;
      entry.list = entry.list.filter((f) => f !== fn);
    };
  }

  /**
   * An occurrence: to the behaviors in registration order, then the host's listeners. A group's own (`held`) reach the
   * behaviors when it commits (EC-391); any other's, a beside run's, at once.
   */
  emit(kind: string, event: unknown, scope: RunScope | undefined, held = false): void {
    if (this.#behaviorsWant(kind)) {
      const source = sourceOf(scope);
      if (held && this.#held) this.#queue.push([kind, event, source]);
      else this.#deliver(kind, event, source);
    }
    const l = this.#listeners.get(kind);
    if (!l || this.#throwing.has(kind)) return;
    // the list present at the start (replaced, never changed, on listen and unlisten: no copy here): one added
    // meanwhile waits for the next occurrence, one removed meanwhile is skipped
    const list = l.list;
    for (let i = 0; i < list.length; i++) {
      const fn = list[i];
      if (!l.live.has(fn)) continue;
      try {
        fn(event);
      } catch (e) {
        this.threw(kind, e);
      }
    }
  }

  /** A group started: its own occurrences are held from the behaviors. */
  groupBegin(): void {
    this.#held = true;
  }

  /**
   * It ended: committed, what it held is delivered in order, a state once with its value now and the narrowest scope
   * it changed in; rolled back, nothing.
   */
  groupEnd(committed: boolean): void {
    if (!this.#held) return;
    this.#held = false;
    const queue = this.#queue;
    const pending = [...this.#pending];
    this.#queue = [];
    this.#pending.clear();
    if (!committed) {
      for (const [s] of pending) s.last = s.state.value;
      return;
    }
    for (const [kind, event, source] of queue) this.#deliver(kind, event, source);
    for (const [s, source] of pending) this.#changed(s, source);
  }

  /** A gesture: every gesture behavior whose pattern matches runs; two that take it are reported once (EC-383). */
  gesture(input: GestureInput): string[] {
    const name = `${input.surface}.${input.gesture}`;
    const taken: [id: string, command: string][] = [];
    for (const e of [...this.#entries.values()]) {
      const live = e.live;
      for (const [pattern, fn] of live?.gestures ?? []) {
        if (!matches(pattern, name) || e.live !== live) continue;
        const command = this.#call(e, PersonSource, () => fn(input));
        if (typeof command === 'string') taken.push([e.behavior.id, command]);
      }
    }
    if (taken.length > 1)
      this.#once('struct.behavior.conflict', { what: name, ids: taken.map(([id]) => id).join(', ') });
    return taken.map(([, c]) => c);
  }

  /** A key: the nearest scope first (its own, `global`, `*`); the first taker wins, the shadowed reported once. */
  key(input: KeyInput): string | undefined {
    const order = [input.scope, 'global', '*'];
    const handlers: [Entry, Live, Fn, number][] = [];
    for (const e of this.#entries.values())
      for (const [scope, fn] of e.live?.keys ?? []) {
        const rank = order.indexOf(scope);
        if (rank >= 0) handlers.push([e, e.live!, fn, rank]);
      }
    handlers.sort((a, b) => a[3] - b[3]);
    for (let i = 0; i < handlers.length; i++) {
      const [e, live, fn] = handlers[i];
      if (e.live !== live) continue;
      const command = this.#call(e, PersonSource, () => fn(input));
      if (typeof command !== 'string') continue;
      for (const [other] of handlers.slice(i + 1))
        if (other !== e)
          this.#once('struct.behavior.shadowed', { key: input.key, id: other.behavior.id, by: e.behavior.id });
      return command;
    }
    return undefined;
  }

  dispose(): void {
    for (const e of [...this.#entries.values()].reverse()) this.#off(e);
    this.#unkept?.();
    this.#listeners.clear();
    this.#queue = [];
    this.#pending.clear();
  }

  // --- Inside ------------------------------------------------------------------------------------------------------

  #behaviorsWant(kind: string): boolean {
    for (const e of this.#entries.values()) {
      const events = e.live?.events;
      if (events) for (let i = 0; i < events.length; i++) if (events[i][0] === kind) return true;
    }
    return false;
  }

  #entry(id: string): Entry {
    const e = this.#entries.get(id);
    if (e) return e;
    const code = 'struct.behavior.unknown';
    throw codedError(code, codeMessage(code, { id }), undefined, undefined, { field: 'id' });
  }

  #enabled(e: Entry): boolean {
    return e.person.enabled ?? e.host.enabled ?? e.defaults.enabled;
  }

  #params(e: Entry): object {
    return mergeParams(mergeParams(e.defaults.params, e.host.params), e.person.params);
  }

  #setLayer(e: Entry, layer: 'host' | 'person', value: BehaviorLayer) {
    e[layer] = value;
    if (layer === 'person') this.#kept?.write(e.behavior.id, Object.keys(value).length ? value : undefined);
  }

  /** The person's kept layer, checked against the params: one that no longer fits is dropped (EC-388). */
  #keptLayer(behavior: StructBehavior<any>): BehaviorLayer {
    const kept = this.#kept?.read()[behavior.id];
    if (kept === undefined) return {};
    const layer = kept as BehaviorLayer;
    const problem = !plain(kept)
      ? { message: 'not an object' }
      : layer.enabled !== undefined && typeof layer.enabled !== 'boolean'
        ? { message: '"enabled" takes true or false' }
        : layer.params !== undefined
          ? paramsProblem(behavior, layer.params)
          : undefined;
    if (!problem) return layer;
    this.#o.report({
      code: 'struct.settings.dropped',
      severity: 'info',
      message: `The kept settings of "${behavior.id}" no longer fit (${problem.message}); the defaults are used`,
    });
    this.#kept?.write(behavior.id, undefined);
    return {};
  }

  /** On or off as its layers say now; on, `tell` gives the handle its params now. */
  #apply(e: Entry, source: Source, tell = false) {
    const on = this.#enabled(e);
    if (on && e.state === 'off') this.#on(e, source);
    else if (!on && e.state === 'on') {
      this.#off(e);
      e.state = 'off';
    } else if (tell && on && e.live?.handle) {
      const live = e.live;
      this.#call(e, source, () => live.handle!.update(this.#params(e)));
    }
  }

  #on(e: Entry, source: Source) {
    if (e.lazy) {
      // its params first: registered once read, if still on
      void this.resolve(e.behavior.id).then(
        () => {
          if (this.#entries.get(e.behavior.id) !== e) return;
          this.#apply(e, source);
          this.#publish();
        },
        () => {},
      );
      return;
    }
    const live: Live = {
      ctl: new AbortController(),
      events: [],
      states: [],
      gestures: [],
      keys: [],
      offs: [],
      current: undefined,
      seen: source,
    };
    e.live = live;
    e.state = 'on';
    e.issue = undefined;
    const handle = this.#call(e, source, () => e.behavior.register(this.#context(e, live), this.#params(e)));
    if (e.live === live) live.handle = handle;
  }

  /** Ends what it opened, then its runs (aborted through its signal), then its own `unregister`. */
  #off(e: Entry) {
    const live = e.live;
    if (!live) return;
    e.live = undefined;
    for (const off of live.offs) off();
    for (const s of live.states) this.#pending.delete(s);
    live.ctl.abort();
    try {
      live.handle?.unregister();
    } catch {
      // it is gone either way
    }
  }

  /**
   * Runs one of its functions with `source` as its trigger: the runs it starts now carry it, a later one the narrowest
   * it was given. A throw unregisters it, listed `failed` (EC-382).
   */
  #call<T>(e: Entry, source: Source, fn: () => T): T | undefined {
    const live = e.live;
    if (!live) return undefined;
    const outer = live.current;
    live.current = source;
    live.seen = narrowest(live.seen, source);
    try {
      return fn();
    } catch (err) {
      const own = isCodedError(err) && err.code.startsWith('struct.behavior.');
      const code = (own ? err.code : 'struct.behavior.threw') as StructCode;
      const message = own
        ? messageOf(err)
        : codeMessage('struct.behavior.threw', { id: e.behavior.id, message: messageOf(err) });
      this.#off(e);
      e.state = 'failed';
      e.issue = { code, severity: 'error', message, source: e.behavior.id };
      this.#o.report(e.issue);
      this.#publish();
      return undefined;
    } finally {
      live.current = outer;
    }
  }

  /** An occurrence to each behavior that opened `kind`, in registration order; past the depth bound, none (EC-387). */
  #deliver(kind: string, event: unknown, source: Source) {
    let deep: string[] | undefined;
    for (const e of [...this.#entries.values()]) {
      const live = e.live;
      for (const [k, fn] of live?.events ?? []) {
        if (k !== kind || e.live !== live) continue;
        if (source.depth >= this.#o.maxDepth) (deep ??= []).push(e.behavior.id);
        else this.#call(e, source, () => fn(event));
      }
    }
    if (deep) this.#depth(deep, source);
  }

  #changed(s: StateSub, source: Source) {
    const v = s.state.value;
    if (Object.is(v, s.last)) return;
    s.last = v;
    const e = s.entry;
    if (!e.live?.states.includes(s)) return;
    if (source.depth >= this.#o.maxDepth) this.#depth([e.behavior.id], source);
    else this.#call(e, source, () => s.fn(v));
  }

  /** The occurrences whose chain hit the bound: said once each, however many behaviors it reached (EC-387). */
  readonly #deepSaid = new WeakSet<RunScope>();

  #depth(ids: readonly string[], source: Source) {
    // one issue a chain: two behaviors reached by the same change at the bound (a ping and a pong) are one stop, not
    // two (the log keeps issues with different text apart)
    if (this.#deepSaid.has(source.scope)) return;
    this.#deepSaid.add(source.scope);
    const code = 'struct.behavior.depth';
    this.#o.report({
      code,
      severity: 'warning',
      message: codeMessage(code, { depth: this.#o.maxDepth, ids: ids.join(', ') }),
    });
  }

  #once(code: StructCode & `struct.behavior.${string}`, values: Record<string, string>) {
    const key = `${code}|${Object.values(values).join('|')}`;
    if (this.#said.has(key)) return;
    this.#said.add(key);
    this.#o.report({ code, severity: 'warning', message: codeMessage(code as 'struct.behavior.conflict', values) });
  }

  #context(e: Entry, live: Live): StructBehaviorContext {
    const id = e.behavior.id;
    const declared = (kind: 'event' | 'state' | 'gesture' | 'key', name: string) => {
      const open = e.behavior.triggers.some((t) => {
        const v = (t as Record<string, string>)[kind];
        return v === name || ((kind === 'gesture' || kind === 'key') && v === '*');
      });
      if (!open) {
        const code = 'struct.behavior.undeclared-trigger';
        throw codedError(code, codeMessage(code, { id, trigger: `${kind} ${name}` }));
      }
      return e.live === live;
    };
    // its trigger's origin and one deeper: the one being delivered now, else the narrowest it was given (never the
    // last one: a link's handler that awaits still runs as the link after a gesture reached it, plugin › Behaviors ›
    // Origin)
    const runOptions = (options: { signal?: AbortSignal } | undefined) => {
      const { scope, depth } = live.current ?? live.seen;
      return {
        ...options,
        signal: AbortSignal.any(options?.signal ? [live.ctl.signal, options.signal] : [live.ctl.signal]),
        origin: scope.origin,
        scope: { ...scope, depth: depth + 1 },
      };
    };
    const done = (command: string) => (outcome: StructResult) => {
      e.last = { command, outcome };
      this.#publishOne(e);
      return outcome;
    };
    return {
      id,
      models: this.#o.models,
      signal: live.ctl.signal,
      event: (kind: string, fn: Fn) => {
        if (declared('event', kind)) live.events.push([kind, fn]);
      },
      state: (model, select, fn) => {
        if (!declared('state', model)) return;
        const state = select(this.#o.models) as ReadonlyState<unknown>;
        const sub: StateSub = { entry: e, state, fn, last: state.value };
        live.states.push(sub);
        live.offs.push(
          state.listen(() => {
            // a group's change waits for its commit, with the narrowest scope it changed in; any other goes now
            const ambient = this.#o.ambient();
            const source = sourceOf(ambient?.scope);
            if (ambient?.held && this.#held) this.#pending.set(sub, narrowest(this.#pending.get(sub), source));
            else this.#changed(sub, source);
          }),
        );
        // a state replays: it has a value now (EC-385)
        (fn as Fn)(state.value);
      },
      gesture: (pattern, fn) => {
        if (declared('gesture', pattern)) live.gestures.push([pattern, fn]);
      },
      key: (scope, fn) => {
        if (declared('key', scope)) live.keys.push([scope, fn]);
      },
      run: ((command: string, args?: object, options?: { signal?: AbortSignal }) =>
        e.live === live
          ? this.#o.commands().run(command, args, runOptions(options)).then(done(command))
          : Promise.resolve(Aborted)) as StructBehaviorContext['run'],
      group: ((label, fn, hooks, options) => {
        const { signal, origin, scope } = runOptions(options);
        return this.#o.commands().group(label, fn, hooks, { ...options, signal, origin, scope });
      }) as StructBehaviorContext['group'],
      report: (issue) => this.#o.report({ source: id, ...issue }),
      hasCommand: (command) =>
        this.#o.commands().commands.value.some((c) => c.id === command) || !!this.#o.accepts?.(command),
    };
  }

  /** What a behavior does per trigger now, for Help (plugin › Behaviors › Explained): a host's that throws says nothing. */
  explain(id: string): readonly { trigger: string; label: string }[] | undefined {
    const e = this.#entries.get(id);
    try {
      return e && e.behavior.explain?.(this.#params(e));
    } catch {
      return undefined;
    }
  }

  #info(e: Entry): BehaviorInfo {
    const b = e.behavior;
    return {
      id: b.id,
      label: b.label,
      ...(b.description ? { description: b.description } : {}),
      category: b.category ?? e.owner,
      owner: e.owner,
      triggers: b.triggers,
      enabled: this.#enabled(e),
      params: this.#params(e),
      defaults: e.defaults,
      state: e.state,
      ...(e.issue ? { issue: e.issue } : {}),
      ...(e.last ? { last: e.last } : {}),
    };
  }

  #publish() {
    this.#model.set([...this.#entries.values()].map((e) => this.#info(e)));
  }

  /** One entry's row new (its last run): the others kept as they are. */
  #publishOne(e: Entry) {
    const list = this.#model.value;
    const i = list.findIndex((b) => b.id === e.behavior.id);
    if (i < 0 || this.#entries.get(e.behavior.id) !== e) return;
    const next = list.slice();
    next[i] = { ...list[i], ...(e.last ? { last: e.last } : {}) };
    this.#model.set(next);
  }
}

function messageOf(e: unknown) {
  return e instanceof Error ? e.message : String(e);
}

/**
 * The composed behaviors added in order (plugin › Behaviors › Composed): one whose override's params its params refuse
 * fails creation; a built-in's params from the engine are read at the first ask, never here.
 */
export function addComposed(
  registry: BehaviorRegistry,
  list: readonly { behavior: StructBehavior<any>; owner: string; patch: BehaviorLayer }[],
  isExtension: (owner: string) => boolean,
  ctx: StructBehaviorParamsContext,
): void {
  for (const { behavior, owner, patch } of list) {
    const lazy = typeof behavior.params === 'function' && !isExtension(owner);
    const problem = patch.params && !lazy ? paramsProblem(behavior, patch.params) : undefined;
    if (problem) {
      const code = 'struct.compose.invalid-options';
      const { field, allowed } = problem;
      throw codedError(code, codeMessage(code, { id: behavior.id, problem: problem.message }), undefined, undefined, {
        field,
        allowed,
      });
    }
    registry.add(behavior, owner, patch, undefined, lazy ? ctx : undefined);
  }
}
