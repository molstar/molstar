/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The extension host (plugin › Extensions): lazy stubs loaded on first use, checked against the stub and the call
// replayed; an activation all or nothing; the engine reached through `engine` and `engineHook` with a registrar that
// undoes; session kinds and v5 translators per extension; mounting on a running plugin, returning the removal. Loaded
// by the plugin only when its composition has extensions, or at the first `mount`.

import { State } from '@molstar/core/reactive';
import type { PluginContext } from '@molstar/plugin/context';
import type { CommandDefinition, RunOutcome } from '@molstar/ui/commands/types';
import type { BehaviorRegistry } from '../behaviors/registry.js';
import type { MenuHost } from '../commands/menu-host.js';
import type { StructCommandManager } from '../commands/table.js';
import type { StructCommand, StructCommandContext, StructModels } from '../commands/types.js';
import { overriddenBehavior } from '../compose.js';
import type { StructPluginConfig } from '../config.js';
import { formatsOf } from '../features/data-loads/index.js';
import { codeMessage, type StructCatalogCode } from '../reporting/codes.js';
import { codedError, isCodedError } from '../reporting/errors.js';
import type { StructIssue } from '../reporting/log.js';
import {
  isLazy,
  type LazyStructExtension,
  type SequenceTrackProvider,
  type StructExtension,
  type StructExtensionContext,
} from '../spec.js';
import type { LabelProvider } from '../models/hover-labels.js';
import { engineRegistration, registerEngine } from './registrar.js';
import { SessionContributions } from './session.js';
import { commandProblem, loadFailed, replayDefinition, type StubCommand, stubCommand, stubProblem } from './stub.js';
import type { ExtensionInfo, ExtensionLoadResult, StructExtensions } from './types.js';

type Def = CommandDefinition<StructCommandContext>;
type Undo = () => void | Promise<void>;

/** What the host is given of the plugin (its internals; never public). */
export interface ExtensionHostPorts {
  readonly engine: PluginContext;
  readonly models: StructModels;
  /** `plugin.models.ext`: an extension's models by its id. */
  readonly ext: Record<string, Readonly<Record<string, object>>>;
  readonly commands: StructCommandManager;
  /** The manager's run itself (no stub in front): what a stub's run replays through. */
  run(id: string, args: object, options: object): Promise<RunOutcome>;
  /** A command as the manager's definition, its override applied (`undefined`: the override left it out). */
  define(command: StructCommand, owner: string): Def | undefined;
  /** A command with its override applied, as it runs (`undefined`: the override left it out). */
  patch(command: StructCommand, owner: string): StructCommand | undefined;
  /** The narrow context of an extension, its own behaviors' owner its id. */
  context(ext: StructExtension): StructExtensionContext;
  readonly behaviors: BehaviorRegistry;
  /** The spec's overrides by id (a lazy part's behaviors' applied when it loads). */
  readonly overrides: Readonly<Record<string, null | object | undefined>>;
  readonly menu: MenuHost;
  /** The composed config: what the format registry (the data-loads feature's, when composed) is found by. */
  readonly config: StructPluginConfig;
  /** `plugin.extensions.list`'s state, written here. */
  readonly list: State<readonly ExtensionInfo[]>;
  report(issue: StructIssue): void;
  /** A load as a task in `models.tasks`. */
  task<T>(label: string, work: () => Promise<T>): Promise<T>;
  /** The parts composed at creation, by id: a mount of one of these ids fails. */
  readonly composed: ReadonlySet<string>;
  /** The loaded lazy parts' sequence tracks by id: what their stubs' tracks draw (plugin › Sequence › Tracks). */
  readonly tracks?: Map<string, SequenceTrackProvider>;
  /** The loaded lazy parts' label lines by id: what their stubs' labels read (plugin › Interaction › Labels). */
  readonly labels?: Map<string, LabelProvider>;
}

interface Entry {
  readonly id: string;
  readonly title: string;
  readonly stub?: LazyStructExtension;
  readonly mounted: boolean;
  state: ExtensionInfo['state'];
  error?: { code: string; message: string };
  readonly proxies: Map<string, StubCommand>;
  /** A loaded lazy part's commands, their overrides applied: what a stub's own first run runs in place. */
  readonly commands: Map<string, StructCommand>;
  /** What a mounted one needs: a removal of one of these waits for it to go first. */
  readonly depends: readonly string[];
  /** Undoes the stub's registrations (proxies, declared kinds and formats). */
  undeclare?: () => Promise<void>;
  loading?: Promise<ExtensionLoadResult>;
  /** Undoes the activation. */
  deactivate?: () => Promise<void>;
}

/** Errors a bundler gives for a chunk that is gone (a deploy since the page loaded). */
const StaleChunk =
  /Failed to fetch dynamically imported module|error loading dynamically imported module|Importing a module script failed/i;

/** What an extension's part the host does not apply at run time names (said once, a warning). */
const NotApplied = ['settings', 'labels', 'tools', 'presets', 'loadActions'] as const;

export class ExtensionHost implements StructExtensions {
  readonly #ports: ExtensionHostPorts;
  readonly #entries = new Map<string, Entry>();
  /** The extensions' session parts (plugin › Session › Extensions): the session feature reads them through its port. */
  readonly session = new SessionContributions();
  /** Ids a mount is activating: a second mount of one is refused until the first ends. */
  readonly #pending = new Set<string>();
  #disposed = false;

  constructor(ports: ExtensionHostPorts) {
    this.#ports = ports;
  }

  get list() {
    return this.#ports.list.asReadonly;
  }

  /**
   * At creation (plugin › Lifecycle): each lazy part's stub declared (its commands as proxies, its session kinds); each
   * eager extension's `engineHook` run and its session part added (its `engine` entries are in the engine spec).
   */
  async compose(lazy: readonly LazyStructExtension[], eager: readonly StructExtension[]): Promise<void> {
    for (const ext of eager) {
      const undo: Undo[] = [];
      try {
        await this.#hook(ext, undo, false);
        undo.push(this.session.add(ext.id, ext.session));
      } catch (e) {
        await runUndo(undo);
        throw failure(ext.id, e);
      }
      this.#set(
        {
          id: ext.id,
          title: ext.title,
          mounted: false,
          state: 'loaded',
          proxies: new Map(),
          commands: new Map(),
          depends: [],
        },
        undo,
      );
    }
    for (const stub of lazy) this.#declare(stub, false);
    this.#publish();
  }

  /** Whether `id` is an extension the host knows (composed or mounted). */
  has(id: string): boolean {
    return this.#entries.has(id);
  }

  /** The lazy owner of a stub command not loaded yet: a run of it loads that first. */
  stubOwner(commandId: string): string | undefined {
    for (const e of this.#entries.values()) {
      const p = e.proxies.get(commandId);
      if (p && !p.loaded) return e.id;
    }
    return undefined;
  }

  load(id: string): Promise<ExtensionLoadResult> {
    const e = this.#entries.get(id);
    if (!e)
      return Promise.resolve({
        ok: false,
        code: 'struct.extension.unknown',
        message: codeMessage('struct.extension.unknown', { id }),
      });
    if (e.state === 'loaded') return Promise.resolve({ ok: true });
    if (this.#disposed) return Promise.resolve(disposedResult());
    e.loading ??= this.#load(e).finally(() => {
      e.loading = undefined;
    });
    return e.loading;
  }

  async mount(extension: StructExtension | LazyStructExtension): Promise<() => Promise<void>> {
    if (this.#disposed) throw codedError('struct.plugin.disposed', codeMessage('struct.plugin.disposed'));
    const id = extension.id;
    if (this.#ports.composed.has(id) || this.#entries.has(id) || this.#pending.has(id))
      throw codedError(
        'struct.compose.duplicate-id',
        codeMessage('struct.compose.duplicate-id', { id }),
        undefined,
        undefined,
        { id },
      );
    if (!isLazy(extension))
      for (const d of extension.depends ?? [])
        if (!this.#ports.composed.has(d) && this.#entries.get(d)?.state !== 'loaded') {
          const code = 'struct.compose.missing-dependency';
          throw codedError(code, codeMessage(code, { id, dependency: d }), undefined, undefined, { id, needs: d });
        }
    if (isLazy(extension)) {
      this.#declare(extension, true);
    } else {
      // the id is taken from here: a second mount of it is refused while this one activates
      this.#pending.add(id);
      try {
        const undo = await this.#activate(extension, undefined).catch((e) => {
          throw failure(id, e);
        });
        if (this.#disposed) {
          await runUndo(undo);
          throw disposedError();
        }
        const entry: Entry = {
          id,
          title: extension.title,
          mounted: true,
          state: 'loaded',
          proxies: new Map(),
          commands: new Map(),
          depends: extension.depends ?? [],
        };
        this.#set(entry, undo);
      } finally {
        this.#pending.delete(id);
      }
    }
    this.#publish();
    let removed = false;
    return async () => {
      if (removed) return;
      // a mounted extension another one needs goes after it: its removal is refused until then
      const by = [...this.#entries.values()].find((e) => e.depends.includes(id));
      if (by) {
        const code = 'struct.extension.in-use';
        throw codedError(code, codeMessage(code, { id, by: by.id }), undefined, undefined, { id, by: by.id });
      }
      removed = true;
      await this.#remove(id);
    };
  }

  async dispose(): Promise<void> {
    this.#disposed = true;
    for (const id of [...this.#entries.keys()].reverse()) await this.#remove(id);
  }

  // --- internals -----------------------------------------------------------------------------------------------

  #set(entry: Entry, undo: Undo[]) {
    entry.deactivate = () => runUndo(undo);
    this.#entries.set(entry.id, entry);
  }

  #publish() {
    this.#ports.list.set(
      [...this.#entries.values()].map((e) => ({
        id: e.id,
        title: e.title,
        lazy: !!e.stub,
        mounted: e.mounted,
        state: e.state,
        ...(e.error ? { error: e.error } : {}),
      })),
    );
  }

  /**
   * A stub declared, all or nothing: its commands registered as proxies (an override's `null` leaves one out), its
   * kinds known, a mounted one's formats listed `lazy`.
   */
  #declare(stub: LazyStructExtension, mounted: boolean) {
    const p = this.#ports;
    const entry: Entry = {
      id: stub.id,
      title: stub.title,
      stub,
      mounted,
      state: 'stub',
      proxies: new Map(),
      commands: new Map(),
      depends: [],
    };
    const undo: Undo[] = [];
    try {
      for (const c of stub.stub.commands ?? []) {
        const [def] = this.#stubDefinition(stub, entry, c);
        if (def) entry.proxies.set(c.id, stubCommand(def));
      }
      undo.push(p.commands.register([...entry.proxies.values()].map((x) => x.definition)));
      undo.push(this.session.declare(stub.id, stub.stub.session));
      if (mounted && stub.stub.formats?.length) {
        const formats = formatsOf(p.config);
        if (formats) undo.push(formats.add(stub.id, stub.stub.formats, true));
      }
    } catch (e) {
      void runUndo(undo);
      throw e;
    }
    entry.undeclare = () => runUndo(undo);
    this.#entries.set(stub.id, entry);
  }

  /**
   * A stub command's definition: with a declared `effect`, the runner's own (its lane), whose run loads the part and
   * runs the loaded command in place (one run, one outcome, the caller's signal); without, one that replays.
   */
  #stubDefinition(
    stub: LazyStructExtension,
    entry: Entry,
    c: NonNullable<LazyStructExtension['stub']['commands']>[number],
  ): [Def] | [] {
    const p = this.#ports;
    const load = () => this.load(stub.id);
    if (c.effect) {
      const def = p.define(
        {
          ...c,
          effect: c.effect,
          run: async (args, ctx, signal, options) => {
            const r = await load();
            if (!r.ok) throw loadFailed(r);
            // cancelled while it loaded: nothing runs
            if (signal.aborted) throw new Error('cancelled');
            const loaded = entry.commands.get(c.id);
            if (!loaded) throw loadFailed({ code: 'struct.extension.stub-mismatch', message: `No ${c.id}` });
            const refused = await loaded.check?.(args as never, ctx);
            if (refused) throw new Error(typeof refused === 'string' ? refused : refused.message);
            return loaded.run(args as never, ctx, signal, options);
          },
        } as StructCommand,
        stub.id,
      );
      return def ? [def] : [];
    }
    const listed = p.define({ ...c, effect: 'view', run: async () => ({}) } as StructCommand, stub.id);
    if (!listed) return [];
    return [
      replayDefinition(
        { ...c, title: listed.title, ...(listed.shortcut !== undefined ? { shortcut: listed.shortcut } : {}) },
        load,
        (id, args, options) => p.run(id, args, options),
      ),
    ];
  }

  async #load(e: Entry): Promise<ExtensionLoadResult> {
    const stub = e.stub!;
    e.state = 'loading';
    e.error = undefined;
    this.#publish();
    try {
      const undo = await this.#ports.task(`Loading ${stub.title}`, async () => {
        const ext = await stub.load();
        const gone = () => this.#disposed || this.#entries.get(e.id) !== e;
        // disposed, or unmounted, while it loaded or activated: what it did goes at once
        const goneError = () => (this.#disposed ? disposedError() : unmountedError(e.id));
        if (gone()) throw goneError();
        const done = await this.#activate(ext, e);
        if (gone()) {
          await runUndo(done);
          throw goneError();
        }
        return done;
      });
      e.state = 'loaded';
      e.deactivate = () => runUndo(undo);
      this.#publish();
      return { ok: true };
    } catch (err) {
      // all or nothing (EC-220): the stub stays, a later use retries
      const f = this.#disposed ? disposedError() : failure(stub.id, err);
      const code = f.code as StructCatalogCode;
      e.state = 'failed';
      e.error = { code, message: f.message };
      this.#publish();
      this.#ports.report({
        code: f.code as StructIssue['code'],
        severity: 'error',
        message: f.message,
        source: stub.id,
      });
      return { ok: false, code, message: f.message };
    }
  }

  /** `engine` (lazy and mounted: through the registrar) and `engineHook`, all undone with `undo`. */
  async #hook(ext: StructExtension, undo: Undo[], entries: boolean) {
    if (!entries && !ext.engineHook) return;
    const p = this.#ports;
    const reg = engineRegistration(p.engine);
    undo.push(() => reg.undo());
    if (entries) registerEngine(reg.registrar, ext.engine);
    const off = await ext.engineHook?.({ engine: p.engine, registrar: reg.registrar, models: p.models });
    if (off) reg.registrar.add(off);
    await reg.settled();
  }

  /**
   * An extension made active, all or nothing (plugin › Extensions › Lazy): checked first (against its stub when lazy;
   * its read seam refused), then its engine part and hook, models, commands, menu, `init`, behaviors, formats and
   * session part. A throw anywhere undoes what was done, in reverse, and rethrows. Resolves with the undo list.
   */
  async #activate(ext: StructExtension, lazy: Entry | undefined): Promise<Undo[]> {
    const p = this.#ports;
    const id = ext.id;
    if (ext.assets || ext.readPolicy) {
      const code = 'struct.compose.policy-not-built-in';
      throw codedError(code, codeMessage(code, { id }), undefined, undefined, { id });
    }
    const mismatch = (problem: string | undefined) => {
      if (!problem) return;
      const code = 'struct.extension.stub-mismatch';
      throw codedError(code, codeMessage(code, { id, problem }), undefined, undefined, { id });
    };
    // what it declares is checked before anything changes; its commands once made
    if (lazy) mismatch(stubProblem(lazy.stub!, ext));
    // last of all: the format list read again once the engine's readers it registered are gone
    const undo: Undo[] = [() => formatsOf(p.config)?.refresh()];
    try {
      const ctx = p.context(ext);
      await this.#hook(ext, undo, true);
      if (ext.models) {
        p.ext[id] = ext.models(ctx);
        undo.push(() => {
          delete p.ext[id];
        });
      }
      const commands = ext.commands?.(ctx) ?? [];
      if (lazy) mismatch(commandProblem(lazy.stub!, commands));
      const defs: Def[] = [];
      for (const c of commands) {
        const def = p.define(c, id);
        if (!def) continue;
        const patched = lazy && p.patch(c, id);
        if (patched) {
          lazy.commands.set(c.id, patched);
          undo.push(() => {
            lazy.commands.delete(c.id);
          });
        }
        const proxy = lazy?.proxies.get(c.id);
        if (proxy) {
          proxy.bind(def);
          undo.push(() => proxy.bind(undefined));
        } else defs.push(def);
      }
      if (defs.length) {
        const taken = new Set(p.commands.commands.value.map((c) => c.id));
        const twice = defs.find((d) => taken.has(d.id));
        if (twice) {
          const code = 'struct.compose.duplicate-command';
          throw codedError(code, codeMessage(code, { id: twice.id, a: 'another part', b: id }), undefined, undefined, {
            id: twice.id,
          });
        }
        undo.push(p.commands.register(defs));
      }
      p.menu.add([ext]);
      undo.push(() => p.menu.remove(id));
      // a lazy part's tracks: its stub's tracks draw them from here (declared, checked by `stubProblem`)
      if (lazy && p.tracks)
        for (const t of ext.sequenceTracks ?? []) {
          p.tracks.set(t.id, t);
          undo.push(() => {
            if (p.tracks!.get(t.id) === t) p.tracks!.delete(t.id);
          });
        }
      // a lazy part's label lines: its stub's labels read them from here (declared, checked by `stubProblem`)
      if (lazy && p.labels)
        for (const l of ext.labels ?? []) {
          p.labels.set(l.id, l);
          undo.push(() => {
            if (p.labels!.get(l.id) === l) p.labels!.delete(l.id);
          });
        }
      // its own behaviors, and those its `init` registers, go with it: undone after `init`'s disposal, even when `init`
      // throws half way
      undo.push(() => {
        for (const b of p.behaviors.list()) if (b.owner === id) p.behaviors.remove(b.id);
      });
      const disposal = await ext.init?.(ctx);
      if (disposal) undo.push(disposal);
      for (const b of ext.behaviors ?? []) {
        const composed = overriddenBehavior(b, id, p.overrides[b.id]);
        if (composed) p.behaviors.add(composed.behavior, id, composed.patch);
      }
      const formats = formatsOf(p.config);
      if (formats && lazy) undo.push(formats.markLoaded(id));
      else if (formats && ext.formats?.length) undo.push(formats.add(id, ext.formats, false));
      undo.push(this.session.add(id, ext.session));
      // a lazy part's labels are its stub's (applied above)
      const skipped = NotApplied.filter((k) => ext[k] !== undefined && !(lazy && k === 'labels'));
      if (skipped.length) {
        const code = 'struct.extension.not-applied';
        p.report({
          code,
          severity: 'warning',
          message: codeMessage(code, { id, parts: skipped.join(', ') }),
          source: id,
        });
      }
      return undo;
    } catch (e) {
      await runUndo(undo);
      throw e;
    }
  }

  async #remove(id: string) {
    const e = this.#entries.get(id);
    if (!e) return;
    // a load in flight is not waited for: it finds the entry gone and undoes what it did
    this.#entries.delete(id);
    await e.deactivate?.();
    await e.undeclare?.();
    this.#publish();
  }
}

async function runUndo(undo: Undo[]) {
  for (let i = undo.length - 1; i >= 0; i--) {
    try {
      await undo[i]();
    } catch {
      // the rest still goes
    }
  }
  undo.length = 0;
}

function unmountedError(id: string) {
  return codedError('struct.extension.unmounted', codeMessage('struct.extension.unmounted', { id }));
}

function disposedError() {
  return codedError('struct.plugin.disposed', codeMessage('struct.plugin.disposed'));
}

function disposedResult(): ExtensionLoadResult {
  return { ok: false, code: 'struct.plugin.disposed', message: codeMessage('struct.plugin.disposed') };
}

/** A load's failure as one coded error: a gone chunk says to reload, a coded one passes, else `<id> could not load`. */
function failure(id: string, e: unknown): { code: string; message: string } & Error {
  const message = e instanceof Error ? e.message : String(e);
  if (StaleChunk.test(message)) {
    const code = 'struct.extension.stale';
    return codedError(code, codeMessage(code, { id }), message, e, { id });
  }
  if (
    isCodedError(e) &&
    (e.code.startsWith('struct.extension.') ||
      e.code.startsWith('struct.compose.') ||
      e.code === 'struct.plugin.disposed')
  )
    return e;
  const code = 'struct.extension.failed';
  return codedError(code, codeMessage(code, { id, message }), message, e, { id });
}
