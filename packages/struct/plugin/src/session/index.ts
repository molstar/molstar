/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The `session` feature (plugin › Session): `session.save` (output: a file of the session tree, or its archive),
// `session.open` (one undo step, for a session, its archive or a v5 file), `session.clear` (one undo step, asks
// first), `plugin.models.session` (the language of this composition, the placeholders, the last open's report).

import { type ReadonlyState, State } from '@molstar/core/reactive';
import type { Node } from '@molstar/core/repr/tree';
import { fromJson } from '@molstar/core/repr/codecs/json';
import { MsgPackCodec } from '@molstar/core/repr/codecs/msgpack';
import { StateTransform } from '@molstar/core/state';
import { Task } from '@molstar/core/task';
import { SyncRuntimeContext } from '@molstar/core/task/execution/synchronous';
import { Asset } from '@molstar/core/util/assets';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { PluginContext } from '@molstar/plugin/context';
import type { Cmd } from '../commands/table.js';
import type { StructCommand } from '../commands/types.js';
import type { StructPluginConfig } from '../config.js';
import { optional } from '../models/scene-edit.js';
import { codedError } from '../reporting/errors.js';
import type { StructIssue } from '../reporting/log.js';
import { checkJsonText, checkRawSize, checkSnapshots, checkTree } from '../security/bounds.js';
import type { SecurityRefusal } from '../security/codes.js';
import { securityPartOf } from '../features/security/index.js';
import type { StructFeature, StructFeatureContext } from '../spec.js';
import { hasLargeColumn, readArchive, SessionEntry, sessionCodecs, sniff, writeArchive } from './codecs.js';
import { applySession, writeSession } from './document.js';
import { buildSessionLanguage, checkSession, type SessionLanguage, SessionVersion } from './language.js';
import { type Placeholder, SessionReader } from './read.js';
import { builtInTransformers } from './transformers.js';
import type {
  SavedFile,
  SessionKind,
  SessionLevel,
  SessionOpenArgs,
  SessionOpenReport,
  SessionSaveArgs,
} from './types.js';
import { SessionLevels } from './types.js';
import { isV5, translateV5 } from './v5.js';
import { SessionWriter } from './write.js';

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
  }
}

/** `plugin.models.session`. */
export interface SessionModel {
  /** The `molstar-session` language of this composition. */
  readonly language: SessionLanguage;
  /** What the last open could not make, kept and saved back unchanged. */
  readonly placeholders: ReadonlyState<readonly Placeholder[]>;
  /** The last open's report. */
  readonly lastOpen: ReadonlyState<SessionOpenReport | undefined>;
}

const decoder = new TextDecoder();

/** A session read from bytes: its tree and its held files, or why it is not one (nothing changes). */
export type ReadSession = { root: Node; held: Map<string, Uint8Array>; issues: StructIssue[] } | { refused: Error };

const refusal = (r: SecurityRefusal) => codedError(r.code, r.message, r.detail);
const notASession = (why: string) => codedError('struct.session.not-a-session', `Not a session: ${why}`);

/**
 * Bytes as a session tree (plugin › Session › Opening, Read): sniffed (a zip, MessagePack, text), bounded before they
 * are decoded (security's bounds), a v5 file translated. Nothing here changes the plugin.
 */
export async function readSession(
  bytes: Uint8Array,
  config: StructPluginConfig,
  options: { transformers?: ReadonlySet<string>; runtime?: Parameters<typeof readArchive>[0] } = {},
): Promise<ReadSession> {
  const bounds = config.security.bounds;
  const raw = checkRawSize(bytes, bounds);
  if (raw) return { refused: refusal(raw) };
  const runtime = options.runtime ?? SyncRuntimeContext;
  const fromV5 = (file: unknown, files?: ReadonlyMap<string, Uint8Array>): ReadSession => {
    const t = translateV5(file, {
      ...(files ? { files } : {}),
      ...(options.transformers ? { transformers: options.transformers } : {}),
      config: config.session,
    });
    return { root: t.session, held: new Map(t.held), issues: [...t.issues] };
  };
  const fromText = (text: string, files?: ReadonlyMap<string, Uint8Array>): ReadSession => {
    const big = checkJsonText(text, bounds, { maxBytes: Math.max(bounds.sessionBytes, bounds.v5JsonBytes) });
    if (big) return { refused: refusal(big) };
    let value: unknown;
    try {
      value = JSON.parse(text);
    } catch {
      return { refused: notASession('the text is not JSON') };
    }
    if (isV5(value)) return fromV5(value, files);
    if ((value as { kind?: unknown })?.kind !== 'session') return { refused: notASession('no session at its root') };
    const decoded = fromJson(value);
    if (!decoded.node) return { refused: notASession(decoded.issues[0]?.message ?? 'unreadable') };
    return { root: decoded.node, held: new Map(files), issues: [] };
  };
  const kind = sniff(bytes);
  if (kind === 'zip') {
    const archive = await readArchive(runtime, bytes, bounds, config.session.maxHeldBytes);
    if ('refused' in archive) return { refused: refusal(archive.refused) };
    const held = new Map<string, Uint8Array>();
    for (const [name, b] of Object.entries(archive.entries)) if (name.startsWith('assets/')) held.set(name.slice(7), b);
    const e = archive.entries;
    if (e[SessionEntry.msgpack]) {
      const decoded = MsgPackCodec.decode(e[SessionEntry.msgpack]);
      if (!decoded.node) return { refused: notASession(decoded.issues[0]?.message ?? 'unreadable') };
      return { root: decoded.node, held, issues: [] };
    }
    if (e[SessionEntry.json]) return fromText(decoder.decode(e[SessionEntry.json]), held);
    // a v5 archive: `state.json`, its assets by v5 id
    if (e['state.json']) return fromText(decoder.decode(e['state.json']), held);
    return { refused: notASession('the archive holds no session') };
  }
  if (kind === 'msgpack') {
    const decoded = MsgPackCodec.decode(bytes);
    if (!decoded.node || decoded.node.kind !== 'session') return { refused: notASession('no session at its root') };
    return { root: decoded.node, held: new Map(), issues: [] };
  }
  return fromText(decoder.decode(bytes));
}

const encoder = new TextEncoder();

function fileName(title: string | undefined, ext: string) {
  const base = (title ?? 'session').replace(/[^\p{L}\p{N}._-]+/gu, '-').replace(/^-+|-+$/g, '') || 'session';
  return `${base}${ext}`;
}

/** The levels a step or a save may include, checked. */
const LevelParam = () => PD.Value<readonly SessionLevel[]>([...SessionLevels]);

export function sessionCommands(ctx: StructFeatureContext, part: SessionPart): StructCommand[] {
  const { engine, config } = ctx;

  const save: StructCommand<SessionSaveArgs, SavedFile> = {
    id: 'session.save',
    title: 'Save session',
    category: 'Session',
    effect: 'output',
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
      const file = await saveSession(engine, config, part, args);
      for (const i of file.issues) ctx.report(i);
      return { data: file, message: `Saved ${file.name}` };
    },
  };

  const open: StructCommand<SessionOpenArgs, SessionOpenReport> = {
    id: 'session.open',
    title: 'Open session',
    category: 'Session',
    effect: 'commit',
    reshapesScene: true,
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
    async run(args, runCtx, signal) {
      let bytes: Uint8Array;
      if (args.file) bytes = args.file.bytes;
      else if (typeof args.data === 'string') bytes = encoder.encode(args.data);
      else if (args.data) bytes = args.data;
      else {
        // a URL: read through the run's own assets (judged by its scope)
        const assets = runCtx.assets ?? engine.managers.asset;
        const w = await engine.runTask(assets.resolve(Asset.Url(args.url!), 'binary'));
        bytes = w.data;
        w.dispose();
      }
      const report = await openSession(engine, config, part, bytes, { signal, file: args.file?.name ?? args.url });
      for (const i of report.issues) ctx.report(i);
      part.lastOpen.set(report);
      const lost = report.issues.length;
      const message = lost
        ? `Opened; ${report.placeholders} part${report.placeholders === 1 ? '' : 's'} could not be made: ${report.issues[0].message}`
        : 'Opened';
      return { data: report, message };
    },
  };

  const clear: StructCommand<{ confirm?: boolean }> = {
    id: 'session.clear',
    title: 'Clear session',
    category: 'Session',
    effect: 'commit',
    reshapesScene: true,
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
      await clearSession(engine, part);
      return { changed: true, message: 'Cleared' };
    },
  };
  return [save, open, clear];
}

function isEmpty(engine: PluginContext, part: SessionPart) {
  const state = engine.state.data;
  return (
    state.tree.children.get(StateTransform.RootRef).size === 0 &&
    part.placeholders.value.length === 0 &&
    engine.managers.snapshot.state.entries.size === 0
  );
}

/** Everything loaded removed, the story and the placeholders with it. */
export async function clearSession(engine: PluginContext, part: SessionPart) {
  const b = engine.build();
  for (const ref of engine.state.data.tree.children.get(StateTransform.RootRef).values()) b.delete(ref);
  await b.commit();
  engine.managers.snapshot.clear();
  part.setPlaceholders([]);
}

export async function saveSession(
  engine: PluginContext,
  config: StructPluginConfig,
  part: SessionPart,
  args: SessionSaveArgs,
): Promise<SavedFile> {
  const w = new SessionWriter(config.session);
  const root = writeSession(engine, w, {
    include: args.include ?? config.session.include,
    ...(args.title ? { title: args.title } : {}),
    placeholders: part.placeholders.value,
    config: config.session,
  });
  await w.done();
  const issues = [...w.issues];
  const held = w.heldBytes;
  const form = args.form ?? (config.session.form === 'auto' ? (held > 0 ? 'archive' : 'tree') : config.session.form);
  const encoding =
    config.session.encoding === 'auto'
      ? hasLargeColumn(root, config.session.inlineMaxBytes)
        ? 'msgpack'
        : 'json'
      : config.session.encoding;
  const tree =
    encoding === 'msgpack' ? sessionCodecs.msgpack.encode(root) : encoder.encode(sessionCodecs.json.encode(root));
  if (form === 'tree') {
    if (held > 0)
      issues.push({
        code: 'struct.session.not-held',
        severity: 'warning',
        message: 'Held files are not in a tree: it reloads what it reads from URLs only; save an archive to keep them',
        source: 'session',
      });
    return { name: fileName(args.title, '.molsj'), bytes: tree, issues };
  }
  if (held > config.session.maxHeldBytes) {
    const largest = [...w.assets.values()]
      .filter((a) => a.bytes)
      .sort((a, b) => b.bytes!.byteLength - a.bytes!.byteLength)
      .slice(0, 3)
      .map((a) => `${String(a.params.name ?? a.id)} (${a.bytes!.byteLength} bytes)`);
    throw codedError(
      'struct.session.too-large',
      `The held files are ${held} bytes, more than ${config.session.maxHeldBytes}: ${largest.join(', ')}; save a tree instead`,
    );
  }
  const bytes = await engine.runTask(
    Task.create('Save session', (runtime) => writeArchive(runtime, tree, encoding, w.assets.values())),
  );
  return { name: fileName(args.title, '.molsx'), bytes, issues };
}

/** Reads, checks and applies a session: everything is checked before anything changes. */
export async function openSession(
  engine: PluginContext,
  config: StructPluginConfig,
  part: SessionPart,
  bytes: Uint8Array,
  options: { signal?: AbortSignal; file?: string } = {},
): Promise<SessionOpenReport> {
  const lang = part.language;
  const read = await readSession(bytes, config, {
    transformers: new Set([...lang.transformers.values()].map((t) => t.id)),
  });
  if ('refused' in read) throw read.refused;
  const { root, held } = read;
  const bounds = config.security.bounds;
  const deep = checkTree(root, bounds, { children: 'children' });
  if (deep) throw refusal(deep);
  const steps = root.children?.find((c) => c.kind === 'snapshots')?.children?.length ?? 0;
  const many = checkSnapshots(steps, bounds);
  if (many) throw refusal(many);
  const version = String(root.params?.version ?? '');
  if (Number.parseInt(version, 10) > Number.parseInt(SessionVersion, 10) || !/^\d+\./.test(version))
    throw codedError(
      'struct.session.newer',
      `A session of version ${version || 'none'}: this viewer reads ${SessionVersion}`,
    );
  // every unknown kind is found before anything changes; any other error refuses the open
  const problems = checkSession(lang, root).filter(
    (i) => i.severity === 'error' && i.code !== 'repr.schema.kind.unknown' && i.code !== 'repr.schema.parent.invalid',
  );
  if (problems.length) {
    const first = problems[0];
    throw codedError('struct.session.invalid', `The session is not valid: ${first.message}`, first.address, undefined, {
      issues: problems.slice(0, 10),
    });
  }
  const reader = new SessionReader(
    root.children?.find((c) => c.kind === 'assets'),
    held,
  );
  // its hosts asked once for the whole file, before anything changes (plugin › Security › Files)
  const security = securityPartOf(config);
  if (security && reader.urls.length) {
    const scope = await security.fileScope(
      reader.urls.map((u) => ({ location: u.url, what: 'file' })),
      { ...(options.file ? { file: options.file } : {}), ...(options.signal ? { signal: options.signal } : {}) },
    );
    if ('cancelled' in scope)
      throw codedError('struct.security.host-unconfirmed', 'Nothing opened: its hosts were not allowed');
  }
  const issues: StructIssue[] = [...read.issues];
  const applied = await applySession(engine, root, lang, reader, (i) => issues.push(i));
  issues.push(...reader.issues);
  part.setPlaceholders(applied.placeholders);
  const placeholders = applied.placeholders.length;
  if (applied.cells === 0 && placeholders > 0)
    throw codedError(
      'struct.session.nothing-made',
      'Nothing in the session could be made: held files live only in the archive form',
      undefined,
      undefined,
      { issues },
    );
  return { opened: true, cells: applied.cells, placeholders, issues };
}

/** One plugin's session part: its language, its placeholders (a checkpoint level: an undone open takes them back). */
export interface SessionPart {
  readonly language: SessionLanguage;
  readonly placeholders: ReadonlyState<readonly Placeholder[]>;
  readonly lastOpen: State<SessionOpenReport | undefined>;
  setPlaceholders(list: readonly Placeholder[]): void;
  readonly revision: () => number;
}

function sessionPart(ctx: StructFeatureContext): SessionPart {
  const transformers = [...builtInTransformers()];
  const kinds: SessionKind[] = [];
  for (const f of ctx.composed) {
    transformers.push(...(f.session?.transformers ?? []));
    kinds.push(...(f.session?.kinds ?? []));
  }
  const placeholders = new State<readonly Placeholder[]>([]);
  let revision = 0;
  return {
    language: buildSessionLanguage(transformers, kinds, ctx.engine),
    placeholders: placeholders.asReadonly,
    lastOpen: new State<SessionOpenReport | undefined>(undefined),
    setPlaceholders(list) {
      if (list === placeholders.value || (list.length === 0 && placeholders.value.length === 0)) return;
      placeholders.set(list);
      revision++;
    },
    revision: () => revision,
  };
}

/** Each plugin's part, by its composed config (made by `models`, read by `commands` and `init`). */
const Parts = new WeakMap<StructPluginConfig, SessionPart>();

export const Session: StructFeature = {
  id: 'session',
  title: 'Session',
  models(ctx) {
    const part = sessionPart(ctx);
    Parts.set(ctx.config, part);
    const model: SessionModel = {
      language: part.language,
      placeholders: part.placeholders,
      lastOpen: part.lastOpen.asReadonly,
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
    return () => {
      off();
      Parts.delete(ctx.config);
    };
  },
};

export { sessionCodecs, translateV5 };
export type { SessionOpenReport, SavedFile };
