/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The files dispatcher (plugin › Loading › Opening files): a gesture's files sorted by the format registry before
// anything loads, then run in the load's group: the session first (it replaces the scene), then MolViewSpec, then the
// data files, one step for the gesture.

import { Sniffable } from '@molstar/core/util/sniffable';
import type { StructGroupScope } from '../commands/table.js';
import { codeMessage } from '../reporting/codes.js';
import { codedError } from '../reporting/errors.js';
import type { StructIssue } from '../reporting/log.js';
import { cellRefs, fileBytes, type LoadContext, loadSource, madeSince } from './pipeline.js';
import type { FormatRegistry } from './registry.js';
import type { LoadFile, LoadFilesResult, LoadResult, RegisteredFormat, StructureLoadOptions } from './types.js';

type Opened = LoadFilesResult['opened'][number]['as'];

/** What a gesture's files become, sorted before anything loads. */
export interface FilesPlan {
  readonly session?: { readonly name: string; readonly bytes: Uint8Array };
  readonly mvs: readonly { readonly name: string; readonly bytes: Uint8Array }[];
  readonly data: readonly { readonly file: LoadFile; readonly format: RegisteredFormat }[];
  readonly opened: LoadFilesResult['opened'];
  readonly issues: readonly StructIssue[];
}

/**
 * The sorting: each file detected (its name, else its first bytes); the first session opens, the others are said
 * (EC-56); MolViewSpec files merge into one load (`config.files.mvsMultiple`); a SeqViewSpec or a script is not here
 * yet; an unknown file is an issue and the rest still load (EC-55); nothing loadable at all fails as the first unknown.
 */
export async function planFiles(
  formats: FormatRegistry,
  files: readonly LoadFile[],
  format: string | undefined,
  mvsMultiple: 'merge' | 'first',
  has: (command: string) => boolean,
): Promise<FilesPlan> {
  const sessions: { name: string; bytes: Uint8Array }[] = [];
  const mvs: { name: string; bytes: Uint8Array }[] = [];
  const data: { file: LoadFile; format: RegisteredFormat }[] = [];
  const opened: { name: string; as: Opened }[] = [];
  const issues: StructIssue[] = [];
  let failed: unknown;
  for (const file of files) {
    const { name, bytes } = await fileBytes(file);
    let f: RegisteredFormat;
    try {
      f = formats.detect({ ...(format ? { format } : {}), name, head: bytes.subarray(0, Sniffable.HeaderBytes) });
    } catch (e) {
      failed ??= e;
      opened.push({ name, as: 'unknown' });
      issues.push({
        code: 'struct.data.unknown-format',
        severity: 'error',
        message: (e as Error).message,
        source: name,
      });
      continue;
    }
    const command = f.command && has(f.command) ? f.command : undefined;
    if (f.category === 'session' && command) {
      sessions.push({ name, bytes });
      opened.push({ name, as: 'session' });
    } else if (f.category === 'mvs' && command) {
      mvs.push({ name, bytes });
      opened.push({ name, as: 'mvs' });
    } else if (f.command || f.category === 'svs' || f.category === 'script') {
      opened.push({ name, as: f.category === 'svs' || f.category === 'script' ? f.category : 'unknown' });
      const code = 'struct.data.unsupported-file';
      issues.push({ code, severity: 'warning', message: codeMessage(code, { name, format: f.label }), source: name });
    } else {
      data.push({ file: { name, bytes }, format: f });
      opened.push({ name, as: 'data' });
    }
  }
  if (sessions.length > 1) {
    const code = 'struct.data.sessions-dropped';
    issues.push({ code, severity: 'warning', message: codeMessage(code, { name: sessions[0].name }) });
  }
  if (mvs.length > 1 && mvsMultiple === 'first') {
    const code = 'struct.data.mvs-dropped';
    issues.push({
      code,
      severity: 'warning',
      message: codeMessage(code, { name: mvs[0].name, count: mvs.length - 1 }),
    });
    mvs.splice(1);
  }
  if (!sessions.length && !mvs.length && !data.length) {
    if (failed) throw failed;
    throw formats.unknown(files.map((f) => `"${f.name}"`).join(', '));
  }
  return { ...(sessions.length ? { session: sessions[0] } : {}), mvs, data, opened, issues };
}

/** The plan run in the load's group: the session first, then MolViewSpec (the later files' steps appended), then data. */
export async function runFiles(
  ctx: LoadContext,
  scope: StructGroupScope,
  plan: FilesPlan,
  options: StructureLoadOptions,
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
  const ran = async (id: string, args: object) => {
    const before = cellRefs(ctx.engine);
    const r = await scope.run(id, args);
    if (!r.ok) throw codedError(r.detail?.code ?? 'struct.data.load-failed', r.message);
    add({ ...madeSince(ctx.engine, before), skipped: [], issues: [] });
  };
  if (plan.session) await ran('session.open', { file: plan.session });
  for (let i = 0; i < plan.mvs.length; i++)
    await ran('data.load-mvs', { file: plan.mvs[i], ...(i > 0 ? { snapshots: 'append' } : {}) });
  for (const { file, format } of plan.data)
    add(await loadSource(ctx, scope, { file }, { ...options, format: format.id }));
  return out;
}
