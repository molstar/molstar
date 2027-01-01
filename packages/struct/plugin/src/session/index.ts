/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The `session` feature (plugin › Session): `session.save` (output: a file of the session tree, or its archive),
// `session.open` (one undo step, for a session, its archive or a v5 file), `session.clear` (one undo step, asks
// first), `session.keep-light` (the restore slot: a tree without held files, safe), `plugin.models.session` (the
// placeholders, the last open's report). What saving and opening run is `session/io.ts`, loaded when they first run.

import { type ReadonlyState, State } from '@molstar/core/reactive';
import type { StateTransformer } from '@molstar/core/state';
import { StateTransform } from '@molstar/core/state';
import { Asset } from '@molstar/core/util/assets';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { PluginContext } from '@molstar/engine/context';
import type { Cmd } from '../commands/table.js';
import { PluginsOwn, type StructCommand } from '../commands/types.js';
import type { StructPluginConfig } from '../config.js';
import { optional } from '../models/scene-edit.js';
import { codeMessage } from '../reporting/codes.js';
import { codedError } from '../reporting/errors.js';
import type { StructIssue } from '../reporting/log.js';
import { historyMark } from '../features/core/index.js';
import { cellRefs, loadEvent, madeSince, sceneEmpty } from '../load/made.js';
import type { StructFormat } from '../load/types.js';
import { storesOf } from '../features/settings/index.js';
import type { StructFeature, StructFeatureContext } from '../spec.js';
import type { Placeholder } from './read.js';
import { builtInTransformers } from './transformers.js';
import type {
  SavedFile,
  SessionKind,
  V5Translator,
  SessionLevel,
  SessionOpenArgs,
  SessionOpenReport,
  SessionSaveArgs,
} from './types.js';
import { SessionLevels } from './types.js';
import type { Node } from '@molstar/core/repr/tree';
import { type CheckpointLevel, notRestoredWords } from '../commands/checkpoint.js';
import { LazySessionSummary, type SessionSummary } from './summary.js';

/** What saving and opening run: loaded at the first save or open (the language, codecs, patches, the archive). */
const io = () => import('./io.js');

const encoder = new TextEncoder();

declare module '../commands/types.js' {
  interface StructModels {
    /** The session of this composition (plugin › Session). */
    readonly session: SessionModel;
  }
}

declare module '../commands/table.js' {
  interface StructCommandTable {
    'session.save': Cmd<SessionSaveArgs, SavedFile>;
    'session.open': Cmd<SessionOpenArgs, SessionOpenReport>;
    'session.clear': Cmd<{ confirm?: boolean }>;
    /** The light restore's slot only (safe, view): what `core.behavior.keep-light` runs. */
    'session.keep-light': Cmd<Record<never, never>, { read: string }>;
  }
}

/** `plugin.models.session`. */
export interface SessionModel {
  /** What the last open could not make, kept and saved back unchanged. */
  readonly placeholders: ReadonlyState<readonly Placeholder[]>;
  /** The last open's report. */
  readonly lastOpen: ReadonlyState<SessionOpenReport | undefined>;
  /** What is loaded, as data and one line; absent while nothing is (plugin › Session, Summary). */
  readonly summary: ReadonlyState<SessionSummary | undefined>;
}

/** The levels a step or a save may include, checked. */
const LevelParam = () => PD.Value<readonly SessionLevel[]>([...SessionLevels]);

export function sessionCommands(ctx: StructFeatureContext, part: SessionPart): StructCommand[] {
  const { engine, config } = ctx;
  const story = () => (ctx.models as Partial<typeof ctx.models>).snapshots;
  // the story over an empty scene: no engine update says that the list changed (plugin › Session › Snapshots)
  const readStory = () => story()?.sync();

  const save: StructCommand<SessionSaveArgs, SavedFile> = {
    id: 'session.save',
    title: 'Save session',
    // written in one go: nothing in it reads the signal
    cancellable: false,
    category: 'Session',
    effect: 'output',
    // never a value half dragged: the open transactions end first (plugin › Persistence)
    awaitsEdits: true,
    // the camera it keeps is the canvas's
    usesCanvas: () => true,
    params: () => ({
      form: optional(
        PD.Select<'archive' | 'tree'>('archive', [
          ['archive', 'Archive'],
          ['tree', 'Tree'],
        ]),
      ),
      include: optional(LevelParam()),
      to: optional(
        PD.Select<'file' | 'storage'>('file', [
          ['file', 'File'],
          ['storage', 'Storage'],
        ]),
      ),
      title: optional(PD.Text('')),
      thumbnail: optional(PD.Text('')),
      durationMs: optional(PD.Numeric(1500, { min: 0, max: 600_000, step: 100 })),
      playOnLoad: optional(PD.Boolean(false)),
    }),
    check: (args: SessionSaveArgs) => {
      const bad = args.include?.find((l) => !SessionLevels.includes(l));
      if (bad !== undefined)
        return { message: `No level "${bad}"`, code: 'struct.session.unknown-level', field: 'include' };
      if (args.to === 'storage')
        return { message: 'Saving to storage is not here yet', code: 'struct.session.unsupported', field: 'to' };
      return undefined;
    },
    async run(args) {
      // v5's image: the view through the one image path, small (none without a view, said in the message)
      const file = await (await io()).saveSession(engine, config, part, args, story()?.title.value);
      for (const i of file.issues) ctx.report(i);
      const has = (code: string) => file.issues.some((i) => i.code === code);
      const said = [
        ...file.issues
          .filter((i) => i.code === 'struct.session.access-key')
          .map((i) => `it holds an address with an access key (${i.source})`),
        ...file.issues
          .filter((i) => i.code === 'struct.session.not-read-again')
          .map((i) => `once opened, it does not read ${i.source}`),
        ...(has('struct.session.password-left-out') ? ['the password of an address was left out'] : []),
        ...(has('struct.session.password-kept') ? ['an address in it may hold a password'] : []),
      ].join('; ');
      return { data: file, message: `Saved ${file.name}${said ? `: ${said}` : ''}` };
    },
  };

  const keepLight: StructCommand = {
    id: 'session.keep-light',
    title: 'Keep the scene for the next visit',
    category: 'Session',
    // writes the restore slot only: nothing of the document, never a step; a link's step keeps it too
    effect: 'view',
    awaitsEdits: true,
    safe: true,
    record: false,
    async run() {
      const stores = storesOf(config);
      if (!stores?.config.keep.restore)
        return { changed: false, message: 'This viewer does not keep the scene between visits' };
      // a tree in JSON, held files left out (they are not kept between visits)
      const json = { ...config, session: { ...config.session, encoding: 'json' as const } };
      const { saveSession } = await io();
      // never a tree half applied: after the lane run or group in flight, read at once (the save reads it first)
      await ctx.runs.idle();
      const read = historyMark(ctx.models.history);
      const file = await saveSession(engine, json, part, { form: 'tree' }, story()?.title.value);
      const kept = await stores.writeRestore(JSON.parse(new TextDecoder().decode(file.bytes)));
      return { changed: kept, message: kept ? 'Kept for the next visit' : 'Not kept', data: { read } };
    },
  };

  const open: StructCommand<SessionOpenArgs, SessionOpenReport> = {
    id: 'session.open',
    title: 'Open session',
    category: 'Session',
    effect: 'commit',
    reshapesScene: true,
    replacesScene: () => true,
    params: () => ({
      file: optional(PD.Value<{ name: string; bytes: Uint8Array } | undefined>(undefined)),
      data: optional(PD.Value<string | Uint8Array | undefined>(undefined)),
      url: optional(PD.Text('')),
      from: optional(
        PD.Select<'storage' | 'server'>('storage', [
          ['storage', 'Storage'],
          ['server', 'Server'],
        ]),
      ),
      id: optional(PD.Text('')),
      confirm: optional(PD.Boolean(false)),
    }),
    check: (args: SessionOpenArgs) => {
      const sources = (['file', 'data', 'url', 'from'] as const).filter((k) => args[k] !== undefined && args[k] !== '');
      if (sources.length !== 1)
        return {
          message: sources.length
            ? `One source, not ${sources.join(' and ')}`
            : 'Nothing to open: a file, data or a URL',
          code: 'struct.session.source',
          field: sources[1] ?? 'file',
        };
      if (args.from !== undefined)
        return {
          message: 'Opening from storage or a server is not here yet',
          code: 'struct.session.unsupported',
          field: 'from',
        };
      return undefined;
    },
    async run(args, runCtx, signal, options) {
      // what it makes, for `loaded` (plugin › Behaviors › Events): read only when something hears it
      const hears = ctx.events.wants('loaded');
      const first = hears && sceneEmpty(engine);
      const before = hears ? cellRefs(engine) : undefined;
      let bytes: Uint8Array;
      if (args.file) bytes = args.file.bytes;
      else if (typeof args.data === 'string') bytes = encoder.encode(args.data);
      else if (args.data) bytes = args.data;
      else {
        // a URL: read through the run's own assets (judged by its scope)
        const assets = runCtx.assets ?? engine.managers.asset;
        const w = await engine.runTask(assets.resolve(Asset.Url(args.url!), 'binary', { signal }));
        bytes = w.data;
        w.dispose();
      }
      // its camera is the canvas's: one being made is waited for, the file read meanwhile
      await ctx.canvasMade(signal);
      const report = await (await io())
        .openSession(engine, config, part, bytes, {
          narrow: ctx.runs.narrow,
          replacing: ctx.runs.replacing,
          commands: new Set(ctx.commands.commands.value.map((c) => c.id)),
          signal,
          file: args.file?.name ?? args.url,
        })
        .finally(readStory);
      story()?.named(report.title);
      for (const i of report.issues) ctx.report(i);
      part.lastOpen.set(report);
      // v5's play on load: the story plays once the open is done (a story of two steps or more, with the story's commands)
      if (report.playOnLoad && engine.managers.snapshot.state.entries.size > 1 && ctx.commands.get('snapshot.play'))
        void ctx.runs.idle().then(() => ctx.commands.run('snapshot.play', {}, PluginsOwn));
      // a session applies its own camera: frame-on-load leaves it (`LoadEvent.camera`)
      if (before) {
        const made = { ...madeSince(engine, before), skipped: [], issues: report.issues };
        const origin = options.scope?.origin ?? options.origin ?? 'person';
        if (made.made.length) ctx.events.emit('loaded', loadEvent(made, { origin, first, camera: true }));
      }
      const { issues } = report;
      const more = issues.length > 1 ? ` (${issues.length - 1} more in the log)` : '';
      const message = !issues.length
        ? 'Opened'
        : report.missing
          ? `Opened without ${notRestoredWords(report.missing)}`
          : `Opened, but not all as saved: ${issues[0].message}${more}`;
      const without = report.missing ? { leftOut: notRestoredWords(report.missing) } : {};
      return { data: report, message, ...without };
    },
  };

  const clear: StructCommand<{ confirm?: boolean }> = {
    id: 'session.clear',
    title: 'Clear session',
    category: 'Session',
    effect: 'commit',
    reshapesScene: true,
    replacesScene: () => true,
    params: () => ({ confirm: optional(PD.Boolean(false)) }),
    check: (args) =>
      args.confirm || isEmpty(engine, part)
        ? undefined
        : {
            message: 'Clearing removes everything loaded: run it with confirm',
            code: 'struct.session.confirm-required',
            field: 'confirm',
          },
    async run(args) {
      if (isEmpty(engine, part)) return { changed: false, message: 'Nothing to clear' };
      if (!args.confirm)
        throw codedError('struct.session.confirm-required', 'Clearing asks first: run it with confirm');
      await ctx.runs.replacing();
      await clearSession(engine, part);
      readStory();
      return { changed: true, message: 'Cleared' };
    },
  };
  return [save, open, clear, keepLight];
}

function isEmpty(engine: PluginContext, part: SessionPart) {
  const state = engine.state.data;
  return (
    state.tree.children.get(StateTransform.RootRef).size === 0 &&
    part.placeholders.value.length === 0 &&
    engine.managers.snapshot.state.entries.size === 0 &&
    part.passthrough.value.length === 0 &&
    // a level as a cleared session has it (none for a list; the default palette) is empty
    part
      .levels()
      .every((l) => !l.session || sameItems(l.session.items(l.checkpoint()), l.session.items(l.session.value([]))))
  );
}

function sameItems(a: readonly { id: string; value: unknown }[], b: readonly { id: string; value: unknown }[]) {
  return a.length === b.length && JSON.stringify(a) === JSON.stringify(b);
}

/** Everything loaded removed, the story and the placeholders with it. */
export async function clearSession(engine: PluginContext, part: SessionPart) {
  const b = engine.build();
  for (const ref of engine.state.data.tree.children.get(StateTransform.RootRef).values()) b.delete(ref);
  await b.commit();
  engine.managers.snapshot.clear();
  part.setPlaceholders([]);
  // the levels a session keeps (the named views, the bands), and what it kept of an absent feature's
  for (const l of part.levels()) {
    if (l.session) await l.restore(l.session.value([]));
    await l.reset?.();
  }
  part.setPassthrough([]);
}

/** One plugin's session part: its language, its placeholders (a checkpoint level: an undone open takes them back). */
export interface SessionPart {
  /**
   * What the language is built from, at the first save or open (`languageOf`): the built-ins' and the active
   * extensions' (plugin › Session › Extensions), built again when `languageRevision` moves.
   */
  readonly transformers: readonly StateTransformer[];
  readonly kinds: readonly SessionKind[];
  /** The active extensions' v5 translators. */
  readonly translators: readonly V5Translator[];
  readonly languageRevision: () => number;
  /** Whether an open leaves this cell in place when it fails (`FeatureSession.keepsFailed`). */
  readonly keepsFailed: (ref: string) => boolean;
  /**
   * Loads the lazy owners of these kinds (or v5 transformer ids) first (EC-140), then, for a kind still nobody's, the
   * features' late transformers (`known`: something here makes or reads it, asked again after each). A failed owner is logged by its load; a failed chunk is the issues returned.
   */
  ensure(ids: Iterable<string>, known: (id: string) => boolean, v5?: boolean): Promise<readonly StructIssue[]>;
  /** What a definition's params read (the engine). */
  readonly context: unknown;
  readonly placeholders: ReadonlyState<readonly Placeholder[]>;
  readonly lastOpen: State<SessionOpenReport | undefined>;
  setPlaceholders(list: readonly Placeholder[]): void;
  readonly revision: () => number;
  /** The checkpoint levels: those with a `session` are written and read in a saved session (plugin › Session, Levels). */
  levels(): readonly CheckpointLevel[];
  /** An opened session's levels whose feature is absent, kept as they were and saved back unchanged (EC-141). */
  readonly passthrough: ReadonlyState<readonly Node[]>;
  setPassthrough(nodes: readonly Node[]): void;
  readonly passthroughRevision: () => number;
  /** The summary, following the scene while read, until the feature's disposal. */
  readonly summary: LazySessionSummary;
}

function sessionPart(ctx: StructFeatureContext): SessionPart {
  const transformers = [...builtInTransformers()];
  const kinds: SessionKind[] = [];
  const translators: V5Translator[] = [];
  const late = ctx.composed.flatMap((f) => (f.session?.late ? [{ title: f.title, late: f.session.late }] : []));
  for (const f of ctx.composed) {
    transformers.push(...(f.session?.transformers ?? []));
    kinds.push(...(f.session?.kinds ?? []));
    translators.push(...(f.session?.translate ?? []));
  }
  const ext = () => ctx.extensions.session;
  const placeholders = new State<readonly Placeholder[]>([]);
  let revision = 0;
  const passthrough = new State<readonly Node[]>([]);
  let passthroughRevision = 0;
  // the formats registered now, never a list of them beside: a format whose reader makes a cell brings its kind
  const formats = ctx.engine.dataFormats;
  let formatsSeen = formats.options;
  let formatsRevision = 0;
  const all = () => [
    ...transformers,
    ...formats.list.flatMap(({ provider }) => provider.transformers ?? []),
    ...late.flatMap((l) => l.late.loaded(ctx) ?? []),
    ...(ext()?.transformers() ?? []),
  ];
  return {
    get transformers() {
      return all();
    },
    get kinds() {
      return [...kinds, ...(ext()?.kinds() ?? [])];
    },
    get translators() {
      return [...translators, ...(ext()?.translators() ?? [])];
    },
    languageRevision() {
      // (the registry makes `options` again at each change)
      if (formats.options !== formatsSeen) {
        formatsSeen = formats.options;
        formatsRevision++;
      }
      return (ext()?.revision ?? 0) + formatsRevision + late.filter((l) => l.late.loaded(ctx)).length;
    },
    keepsFailed: (ref) => ctx.composed.some((f) => f.session?.keepsFailed?.(ref)),
    async ensure(ids, known, v5) {
      const wanted = [...ids];
      for (const owner of ext()?.owners(wanted, v5) ?? []) await ctx.extensions.load(owner);
      const issues: StructIssue[] = [];
      const likely = (l: (typeof late)[number]) => wanted.some((id) => l.late.likely?.(id));
      for (const l of [...late.filter(likely), ...late.filter((l) => !likely(l))]) {
        if (l.late.loaded(ctx)) continue;
        if (wanted.every((id) => id.startsWith('property:') || known(id))) break;
        try {
          await l.late.load(ctx);
        } catch (e) {
          // the rest of the session opens; its cells are placeholders, and opening it again tries again
          const code = 'struct.session.late-failed';
          const why = e instanceof Error ? e.message : String(e);
          const message = codeMessage(code, { title: l.title, why });
          issues.push({ code, severity: 'warning', message, source: 'session' });
        }
      }
      return issues;
    },
    context: ctx.engine,
    placeholders: placeholders.asReadonly,
    lastOpen: new State<SessionOpenReport | undefined>(undefined),
    setPlaceholders(list) {
      if (list === placeholders.value || (list.length === 0 && placeholders.value.length === 0)) return;
      placeholders.set(list);
      revision++;
    },
    revision: () => revision,
    levels: () => ctx.checkpoint.list(),
    passthrough: passthrough.asReadonly,
    setPassthrough(nodes) {
      if (nodes.length === 0 && passthrough.value.length === 0) return;
      passthrough.set(nodes);
      passthroughRevision++;
    },
    passthroughRevision: () => passthroughRevision,
    summary: new LazySessionSummary(ctx.models.scene),
  };
}

/** Each plugin's part, by its composed config (made by `models`, read by `commands` and `init`). */
const Parts = new WeakMap<StructPluginConfig, SessionPart>();

/** A plugin's session part, by its config; none without the `session` feature. */
export const sessionPartOf = (config: StructPluginConfig): SessionPart | undefined => Parts.get(config);

/** The session's files (plugin › Loading › Formats): opened through `session.open`, the v5 forms translated. */
export const SessionFormats: readonly StructFormat[] = [
  {
    id: 'molsj',
    label: 'Mol* session',
    category: 'session',
    extensions: ['molsj'],
    binary: false,
    command: 'session.open',
  },
  {
    id: 'molsx',
    label: 'Mol* session archive',
    category: 'session',
    extensions: ['molsx'],
    binary: true,
    command: 'session.open',
  },
  {
    id: 'molj',
    label: 'Mol* v5 session',
    category: 'session',
    extensions: ['molj'],
    binary: false,
    command: 'session.open',
  },
  {
    id: 'molx',
    label: 'Mol* v5 session archive',
    category: 'session',
    extensions: ['molx'],
    binary: true,
    command: 'session.open',
  },
];

export const Session: StructFeature = {
  id: 'session',
  title: 'Session',
  depends: ['scene'],
  formats: SessionFormats,
  models(ctx) {
    const part = sessionPart(ctx);
    Parts.set(ctx.config, part);
    const model: SessionModel = {
      placeholders: part.placeholders,
      lastOpen: part.lastOpen.asReadonly,
      summary: part.summary,
    };
    return { session: model };
  },
  commands(ctx) {
    return sessionCommands(ctx, Parts.get(ctx.config)!);
  },
  init(ctx) {
    const part = Parts.get(ctx.config)!;
    const off = ctx.checkpoint.add({
      id: 'placeholders',
      revision: part.revision,
      checkpoint: () => part.placeholders.value,
      restore: (saved) => part.setPlaceholders(saved as readonly Placeholder[]),
    });
    const offPassthrough = ctx.checkpoint.add({
      id: 'session-passthrough',
      revision: part.passthroughRevision,
      checkpoint: () => part.passthrough.value,
      restore: (saved) => part.setPassthrough(saved as readonly Node[]),
    });
    return () => {
      part.summary.dispose();
      offPassthrough();
      off();
      Parts.delete(ctx.config);
    };
  },
};

export type { SessionOpenReport, SavedFile, SessionSummary };
