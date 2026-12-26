/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The files dispatcher (plugin › Loading › Opening files): a gesture's files sorted by the format registry before
// anything loads (each by its name, else its first bytes: only those are read), then run in the load's group, one
// file read at a time: the session first (it replaces the scene), then MolViewSpec, then the data files, then
// SeqViewSpec (linked to what loaded before it), then scripts to their format's command, one step for the gesture. What a session or a MolViewSpec makes it announces itself (`loaded`); the data files' event is the
// dispatcher's.

import { Task } from '@molstar/core/task';
import { Sniffable } from '@molstar/core/util/sniffable';
import { gzipDeclaredSize, isGzip, ungzip } from '@molstar/core/util/zip/zip';
import type { StructGroupScope } from '../commands/table.js';
import type { StructPluginConfig } from '../config.js';
import { codeMessage } from '../reporting/codes.js';
import type { StructIssue } from '../reporting/log.js';
import { checkFileSize, fileBytes, fileHead, type LoadContext, loadSource, openWith } from './pipeline.js';
import { type FormatRegistry, withBringer } from './registry.js';
import type {
  LoadFile,
  LoadFilesResult,
  LoadResult,
  ReadParams,
  RegisteredFormat,
  StructureLoadOptions,
} from './types.js';

type Opened = LoadFilesResult['opened'][number]['as'];

/** What a gesture's files become, sorted before anything loads; each file is read when it loads. */
export interface FilesPlan {
  readonly session?: { readonly file: LoadFile; readonly format: RegisteredFormat };
  readonly mvs: readonly { readonly file: LoadFile; readonly format: RegisteredFormat }[];
  readonly data: readonly { readonly file: LoadFile; readonly format: RegisteredFormat }[];
  /** SeqViewSpec files (`data.load-svs` composed): after the data, so they link to what the gesture loaded. */
  readonly svs?: readonly { readonly file: LoadFile; readonly format: RegisteredFormat }[];
  /** Scripts whose format's command is composed (an extension's: the console's `script.open`): last, each to it. */
  readonly scripts?: readonly { readonly file: LoadFile; readonly format: RegisteredFormat }[];
  readonly opened: LoadFilesResult['opened'];
  readonly issues: readonly StructIssue[];
}

/**
 * The sorting: each file detected (its name, else its first bytes, its size checked first); the first session opens,
 * the others are said (EC-56); MolViewSpec files merge into one load (`config.files.mvsMultiple`); a SeqViewSpec
 * opens through `data.load-svs` when the sequence feature is composed; a script through its format's command when that
 * is composed (the console's, which runs nothing: EC-289), else it is said; an unknown file is an
 * issue and the rest still load (EC-55); nothing loadable at all fails as the first unknown.
 */
export async function planFiles(
  formats: FormatRegistry,
  files: readonly LoadFile[],
  format: string | undefined,
  config: StructPluginConfig,
  has: (command: string) => boolean,
): Promise<FilesPlan> {
  const sessions: { file: LoadFile; format: RegisteredFormat }[] = [];
  const mvs: { file: LoadFile; format: RegisteredFormat }[] = [];
  const data: { file: LoadFile; format: RegisteredFormat }[] = [];
  const svs: { file: LoadFile; format: RegisteredFormat }[] = [];
  const scripts: { file: LoadFile; format: RegisteredFormat }[] = [];
  const opened: { name: string; as: Opened }[] = [];
  const issues: StructIssue[] = [];
  let failed: unknown;
  for (const given of files) {
    const { name } = given;
    let file = given;
    let f: RegisteredFormat;
    try {
      file = await inflated(given, config.security.bounds.dataFileBytes);
      const asked = format && format !== 'auto' ? { format } : {};
      const byName = Object.keys(asked).length ? undefined : formats.detectByName(name);
      f =
        byName ??
        formats.detect({
          ...asked,
          name,
          head: await fileHead(file, Sniffable.HeaderBytes, config.security.bounds.dataFileBytes),
        });
    } catch (e) {
      if ((e as { code?: string }).code === 'struct.security.bound-exceeded') throw e;
      const said = await withBringer(e);
      failed ??= said;
      opened.push({ name, as: 'unknown' });
      const message = (said as Error).message;
      issues.push({ code: 'struct.data.unknown-format', severity: 'error', message, source: name });
      continue;
    }
    const command = f.command && has(f.command) ? f.command : undefined;
    if (f.category === 'session' && command) {
      sessions.push({ file, format: f });
      opened.push({ name, as: 'session' });
    } else if (f.category === 'mvs' && command) {
      mvs.push({ file, format: f });
      opened.push({ name, as: 'mvs' });
    } else if (f.category === 'svs' && command) {
      svs.push({ file, format: f });
      opened.push({ name, as: 'svs' });
    } else if (f.category === 'script' && command) {
      scripts.push({ file, format: f });
      opened.push({ name, as: 'script' });
    } else if (f.command || f.category === 'svs' || f.category === 'script') {
      opened.push({ name, as: f.category === 'svs' || f.category === 'script' ? f.category : 'unknown' });
      const code = 'struct.data.unsupported-file';
      issues.push({ code, severity: 'warning', message: codeMessage(code, { name, format: f.label }), source: name });
    } else {
      data.push({ file, format: f });
      opened.push({ name, as: 'data' });
    }
  }
  if (sessions.length > 1) {
    const code = 'struct.data.sessions-dropped';
    issues.push({ code, severity: 'warning', message: codeMessage(code, { name: sessions[0].file.name }) });
  }
  if (mvs.length > 1 && config.files.mvsMultiple === 'first') {
    const code = 'struct.data.mvs-dropped';
    const message = codeMessage(code, { name: mvs[0].file.name, count: mvs.length - 1 });
    issues.push({ code, severity: 'warning', message });
    mvs.splice(1);
  }
  if (!sessions.length && !mvs.length && !data.length && !svs.length && !scripts.length) {
    if (failed) throw failed;
    throw formats.unknown(files.map((f) => `"${f.name}"`).join(', '));
  }
  return { ...(sessions.length ? { session: sessions[0] } : {}), mvs, data, svs, scripts, opened, issues };
}

/** A gzipped file inflated, named without its `.gz`, as one read by its address is; any other as it is. */
async function inflated(file: LoadFile, maxBytes: number): Promise<LoadFile> {
  if (!/\.gz$/i.test(file.name)) return file;
  const { name, bytes } = await fileBytes(file, maxBytes);
  if (!isGzip(bytes)) return file;
  // (said by the bound's own refusal; a stream that lies about its size is stopped at the bound)
  checkFileSize(name, gzipDeclaredSize(bytes), maxBytes);
  const read = Task.create('Inflate', (ctx) => ungzip(ctx, bytes as Uint8Array<ArrayBuffer>, undefined, { maxBytes }));
  return { name: name.replace(/\.gz$/i, ''), bytes: await read.run() };
}

/**
 * The plan run in the load's group: the session first, then MolViewSpec (the later files' steps appended), then data,
 * then SeqViewSpec (linked to what loaded before it).
 */
export async function runFiles(
  ctx: LoadContext,
  scope: StructGroupScope,
  plan: FilesPlan,
  options: StructureLoadOptions & ReadParams,
): Promise<LoadFilesResult> {
  let out: LoadFilesResult = { made: [], structures: [], skipped: [], issues: plan.issues, opened: plan.opened };
  const add = (r: LoadResult) => {
    out = {
      ...out,
      made: [...out.made, ...r.made],
      structures: [...out.structures, ...r.structures],
      skipped: [...out.skipped, ...r.skipped],
      issues: [...out.issues, ...r.issues],
    };
  };
  if (plan.session) add(await openWith(ctx, scope, plan.session.format, { file: plan.session.file }, undefined));
  for (let i = 0; i < plan.mvs.length; i++) {
    const { file, format } = plan.mvs[i];
    // the later files' steps appended to the first's
    add(await openWith(ctx, scope, format, { file }, undefined, i > 0 ? { snapshots: 'append' } : undefined));
  }
  for (const { file, format } of plan.data)
    add(await loadSource(ctx, scope, { file }, { ...options, format: format.id }));
  for (const { file, format } of plan.svs ?? []) add(await openWith(ctx, scope, format, { file }, undefined));
  for (const { file, format } of plan.scripts ?? []) add(await openWith(ctx, scope, format, { file }, undefined));
  return out;
}
