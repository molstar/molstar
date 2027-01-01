/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The session's reading and writing (plugin › Session): what `session.save` and `session.open` load when they run
// (the language, the codecs, patches and the archive), apart from the feature so a plugin that never saves carries
// none of it: `readSession`, `saveSession`, `openSession`. A host's converter takes `sessionCodecs` and `translateV5`
// from `@molstar/struct-plugin/session-io`.

import { fromJson } from '@molstar/core/repr/codecs/json';
import { MsgPackCodec } from '@molstar/core/repr/codecs/msgpack';
import { type Node, visitTree } from '@molstar/core/repr/tree';
import type { RunScope } from '../commands/types.js';
import { Task } from '@molstar/core/task';
import { SyncRuntimeContext } from '@molstar/core/task/execution/synchronous';
import type { PluginContext } from '@molstar/engine/context';
import type { StructPluginConfig } from '../config.js';
import { securityPartOf } from '../features/security/index.js';
import { codeMessage } from '../reporting/codes.js';
import { codedError } from '../reporting/errors.js';
import type { StructIssue } from '../reporting/log.js';
import { checkJsonText, checkRawSize, checkSnapshots, checkTree } from '../security/bounds.js';
import type { SecurityRefusal } from '../security/codes.js';
import { keysOf, mayHoldPassword, plainUrls, saidUrls, withoutPasswords } from './addresses.js';
import { hasLargeColumn, readArchive, SessionEntry, sessionCodecs, sniff, writeArchive } from './codecs.js';
import { applySession, writeSession } from './document.js';
import type { SessionPart } from './index.js';
import { archivesPortOf } from './archives.js';
import { framesSize } from './steps.js';
import { looksOf } from './looks.js';
import { buildSessionLanguage, checkSession, type SessionLanguage, SessionVersion } from './language.js';
import { SessionReader } from './read.js';
import type { SavedFile, SessionOpenReport, SessionSaveArgs, V5Translator } from './types.js';
import { isV5, translateV5, v5TransformerIds } from './v5.js';
import { SessionWriter } from './write.js';

export { plainUrls, sessionCodecs, translateV5 };

/** v5's properties nodes' kinds: what names a lazy part's custom property (`engine/properties-nodes.ts`). */
const PropertiesKinds = new Set(['custom-model-properties', 'custom-structure-properties']);

const Languages = new WeakMap<SessionPart, { lang: SessionLanguage; revision: number }>();

/** The composition's language, built at its first use, again after an extension came or went. */
export function languageOf(part: SessionPart): SessionLanguage {
  const revision = part.languageRevision();
  let built = Languages.get(part);
  if (!built || built.revision !== revision) {
    built = { lang: buildSessionLanguage(part.transformers, part.kinds, part.context), revision };
    Languages.set(part, built);
  }
  return built.lang;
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
  options: {
    transformers?: ReadonlySet<string>;
    commands?: ReadonlySet<string>;
    runtime?: Parameters<typeof readArchive>[0];
    /**
     * A v5 file's transformer ids, before it is translated (plugin › Session › Extensions): their lazy owners load
     * first; answers what the translation reads then (the transformers, the translators).
     */
    v5?: (
      ids: ReadonlySet<string>,
    ) => Promise<{ transformers?: ReadonlySet<string>; translators?: readonly V5Translator[] }>;
  } = {},
): Promise<ReadSession> {
  const bounds = config.security.bounds;
  const raw = checkRawSize(bytes, bounds);
  if (raw) return { refused: refusal(raw) };
  const runtime = options.runtime ?? SyncRuntimeContext;
  const fromV5 = async (file: unknown, files?: ReadonlyMap<string, Uint8Array>): Promise<ReadSession> => {
    const now = options.v5 ? await options.v5(v5TransformerIds(file)) : {};
    const transformers = now.transformers ?? options.transformers;
    const t = translateV5(file, {
      ...(files ? { files } : {}),
      ...(transformers ? { transformers } : {}),
      ...(now.translators?.length ? { translators: now.translators } : {}),
      ...(options.commands ? { commands: options.commands } : {}),
      config: config.session,
    });
    return { root: t.session, held: new Map(t.held), issues: [...t.issues] };
  };
  const fromText = async (text: string, files?: ReadonlyMap<string, Uint8Array>): Promise<ReadSession> => {
    const big = checkJsonText(text, bounds, { maxBytes: Math.max(bounds.sessionBytes, bounds.v5JsonBytes) });
    if (big) return { refused: refusal(big) };
    let value: unknown;
    try {
      // not `parseJson`, which reads digits past 2^53 - 1 as a bigint: an engine param is a number, and the session's
      // language types none of them (`any`), so it would reach the engine as one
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
      const big = checkRawSize(e[SessionEntry.msgpack], bounds);
      if (big) return { refused: refusal(big) };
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

/** A thumbnail's bound (v5's image, small: 256 px a side is about 100 kB). */
const ThumbnailMaxBytes = 1_000_000;

const encoder = new TextEncoder();

function fileName(title: string | undefined, ext: string) {
  const base = (title ?? 'session').replace(/[^\p{L}\p{N}._-]+/gu, '-').replace(/^-+|-+$/g, '') || 'session';
  return `${base}${ext}`;
}

/**
 * The cells of the scene that no part of the composition lists for sessions: they are saved, and open as placeholders.
 * Said by the save, while the scene is still there (plugin › Session › Data).
 */
function unlisted(root: Node, part: SessionPart): StructIssue[] {
  const { transformers, openKinds } = languageOf(part);
  // (an earlier open's placeholders were said then)
  const kept = new Set<string | undefined>();
  for (const p of part.placeholders.value) visitTree(p.node, (n) => void kept.add(n.id));
  const kinds = new Set<string>();
  const cells = root.children?.find((c) => c.kind === 'data');
  for (const cell of cells?.children ?? [])
    visitTree(cell, ({ kind, id }) => {
      if (!transformers.has(kind) && !openKinds.has(kind) && !kept.has(id)) kinds.add(kind);
    });
  const code = 'struct.session.unlisted-kind';
  return [...kinds].map((kind) => ({
    code,
    severity: 'warning',
    message: codeMessage(code, { kind }),
    source: 'session',
  }));
}

/** A few names in a line. */
const listed = (names: ReadonlySet<string>) => {
  const all = [...names];
  return all.length > 3 ? `${all.slice(0, 3).join(', ')} and ${all.length - 3} more` : all.join(', ');
};

/** The names of the data given as bytes or files: what a tree leaves out. */
function givenNames(engine: PluginContext): string {
  const names = new Set<string>();
  for (const { transform } of engine.state.data.cells.values()) {
    const p = transform.params as { label?: unknown; file?: { kind?: string; name?: string } | null } | undefined;
    const name = transform.transformer.id === 'ms-plugin.raw-data' ? p?.label : p?.file?.name;
    if (typeof name === 'string' && name) names.add(name);
  }
  return listed(names);
}

/**
 * What the scene read that an open will not (plugin › Session › Opening: its reads are a file's): an address on the
 * private network that the person gave. A host that the open asks about is none.
 */
function notReadAgain(engine: PluginContext, config: StructPluginConfig): string {
  const names = new Set<string>();
  const security = securityPartOf(config);
  if (security)
    for (const { transform } of engine.state.data.cells.values())
      for (const url of transform.params ? security.grants.readBy(transform.params) : []) {
        const j = security.assets?.check(url, 'file');
        if (j && !j.allowed && j.host === undefined && !/^(?:blob|arcp):/.test(url)) names.add(security.names.of(url));
      }
  return listed(names);
}

export async function saveSession(
  engine: PluginContext,
  config: StructPluginConfig,
  part: SessionPart,
  args: SessionSaveArgs,
  /** What its story is called: the session's title where `args` gives none. */
  story?: string,
): Promise<SavedFile> {
  // v5's image: a PNG data URL the caller made, small (checked here, in the chunk: the minimal start carries none of it)
  const t = args.thumbnail;
  if (t !== undefined && (!t.startsWith('data:image/png;base64,') || t.length > ThumbnailMaxBytes))
    throw codedError(
      'struct.session.bad-thumbnail',
      `A thumbnail is a PNG data URL of at most ${ThumbnailMaxBytes} bytes`,
    );
  const entries = engine.managers.snapshot.state.entries.toArray();
  // (before a node is made: a page has no memory for such a tree, and no open reads it)
  const frames = framesSize(entries);
  const { sessionBytes } = config.security.bounds;
  const tooLarge = (what: string, bytes: number) =>
    codedError(
      'struct.session.too-large',
      `The ${what} about ${Math.round(bytes / 1e6)} MB in a session, more than ${Math.round(sessionBytes / 1e6)} MB: keep the story's own file`,
    );
  if (frames > sessionBytes) throw tooLarge("story's animations are", frames);
  await looksOf(engine)?.ready(entries.map((e) => e.snapshot));
  const w = new SessionWriter(config.session);
  const written = writeSession(engine, w, {
    include: args.include ?? config.session.include,
    ...((args.title ?? story) ? { title: args.title ?? story } : {}),
    ...(args.thumbnail ? { thumbnail: args.thumbnail } : {}),
    ...(args.durationMs !== undefined ? { durationMs: args.durationMs } : {}),
    ...(args.playOnLoad ? { playOnLoad: true } : {}),
    placeholders: part.placeholders.value,
    config: config.session,
    levels: part.levels(),
    passthrough: part.passthrough.value,
  });
  await w.done();
  const root = withoutPasswords(written);
  const issues = [...w.issues, ...unlisted(root, part)];
  // (kept: the file is not read without it)
  const key = 'struct.session.access-key';
  const keys = listed(new Set(saidUrls(root).flatMap((url) => keysOf(url).map((k) => `'${k}'`))));
  if (keys) issues.push({ code: key, severity: 'warning', message: codeMessage(key, { keys }), source: keys });
  const left = 'struct.session.password-left-out';
  if (root !== written) issues.push({ code: left, severity: 'warning', message: codeMessage(left), source: 'session' });
  const password = 'struct.session.password-kept';
  if (saidUrls(root).some(mayHoldPassword))
    issues.push({ code: password, severity: 'warning', message: codeMessage(password), source: 'session' });
  const refused = notReadAgain(engine, config);
  if (refused) {
    const code = 'struct.session.not-read-again';
    issues.push({ code, severity: 'warning', message: codeMessage(code, { names: refused }), source: refused });
  }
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
  // (the steps with it: no open reads more)
  if (tree.byteLength > sessionBytes) throw tooLarge('session is', tree.byteLength);
  if (form === 'tree') {
    if (held > 0)
      issues.push({
        code: 'struct.session.not-held',
        severity: 'warning',
        message: 'Held files are not in a tree: it reloads what it reads from URLs only; save an archive to keep them',
        source: givenNames(engine) || 'session',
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
  options: {
    signal?: AbortSignal;
    file?: string;
    /** The lane run's reads judged in the file's scope while the open builds (`runs.narrow`). */
    narrow?: <T>(scope: RunScope, work: () => Promise<T>) => Promise<T>;
    /** Told once all is read, before the scene changes (`runs.replacing`). */
    replacing?: () => Promise<void>;
    /** The registered command ids (a v5 file's links checked against them). */
    commands?: ReadonlySet<string>;
  } = {},
): Promise<SessionOpenReport> {
  const transformerIds = () => new Set<string>([...languageOf(part).transformers.values()].map((t) => t.id));
  // (the root is no cell of the composition's)
  const knownV5 = (id: string) =>
    id === 'build-in.root' || transformerIds().has(id) || part.translators.some((t) => t.v5 === id);
  const lateIssues: StructIssue[] = [];
  const read = await readSession(bytes, config, {
    ...(options.commands ? { commands: options.commands } : {}),
    // the lazy owners of its transformers load first (EC-140), then it is translated with their translators
    v5: async (ids) => {
      lateIssues.push(...(await part.ensure(ids, knownV5, true)));
      return { transformers: transformerIds(), translators: part.translators };
    },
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
  // then, a session refused by its bounds or version loading nothing, the lazy owners of its kinds load (EC-140); a
  // kind no one owns is a placeholder
  const kinds = new Set<string>();
  visitTree(root, (n) => {
    kinds.add(n.kind);
    // a properties node's properties: a lazy part's registers them (`property:<name>`, plugin › Session › Extensions)
    const properties = PropertiesKinds.has(n.kind)
      ? (n.params as { properties?: object } | undefined)?.properties
      : undefined;
    if (properties && typeof properties === 'object')
      for (const name of Object.keys(properties)) kinds.add(`property:${name}`);
  });
  // (a v5 file's, asked for by its transformers above, is said once)
  const levels = new Set(part.levels().map((l) => l.session?.kind));
  const known = (kind: string) => levels.has(kind) || Object.hasOwn(languageOf(part).language.kinds, kind);
  if (!lateIssues.length) lateIssues.push(...(await part.ensure(kinds, known)));
  const lang = languageOf(part);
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
    bounds,
  );
  // the archives its steps and cells are of: open as they were, for as long as something names them
  const { archived } = reader;
  const closeArchives = archived.size ? await archivesPortOf(engine)?.hold(archived) : undefined;
  try {
    // its hosts asked once for the whole file, before anything changes (plugin › Security › Files)
    // every read the open causes is judged as the file's (plugin › Security › Files): the URL assets and the plain URLs
    const security = securityPartOf(config);
    const locations = [...reader.urls.map((u) => u.url), ...plainUrls(root)];
    let scope: RunScope = { origin: 'file' };
    if (security && locations.length) {
      scope = await security.fileScope(
        [...new Set(locations)].map((location) => ({ location, what: 'file' })),
        { ...(options.file ? { file: options.file } : {}), ...(options.signal ? { signal: options.signal } : {}) },
      );
    }
    const issues: StructIssue[] = [...read.issues, ...lateIssues];
    const apply = () =>
      applySession(engine, root, lang, reader, (i) => issues.push(i), part.levels(), part.keepsFailed);
    await options.replacing?.();
    const applied = await (options.narrow ? options.narrow(scope, apply) : apply());
    issues.push(...reader.issues);
    part.setPlaceholders(applied.placeholders);
    part.setPassthrough(applied.passthrough);
    const placeholders = applied.placeholders.length;
    if (applied.isNothingMade)
      throw codedError(
        'struct.session.nothing-made',
        `Nothing in the session could be made: ${[...issues, ...reader.issues].find((i) => i.severity !== 'info')?.message ?? 'every cell is a placeholder'}`,
        undefined,
        undefined,
        { issues },
      );
    return {
      opened: true,
      cells: applied.cells,
      placeholders,
      ...(applied.failed ? { failed: applied.failed } : {}),
      ...(applied.missing.length ? { missing: applied.missing } : {}),
      issues,
      ...(applied.playOnLoad ? { playOnLoad: true } : {}),
      ...(applied.title ? { title: applied.title } : {}),
    };
  } finally {
    closeArchives?.();
  }
}
