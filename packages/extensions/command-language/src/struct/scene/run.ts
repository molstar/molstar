/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { StructPlugin, StructRunById } from '@molstar/struct-plugin';
import type { RunOptions, Script, ScriptResult, ScriptView } from '../scripts.js';
import { CommandLanguageLoaded, commandLanguageModels, type ScriptRunValue } from '../plugin.js';
import type { ScriptRunArgs } from '../stub.js';
import { Invalid, hintOf, inTurn, issuesOf, lineAt, pageFolder, readGiven } from './given.js';

// `run(view, script)` (_spec §12): a text's commands on what a view shows, once: one step, its answers and its images
// given to the page.

const failed = (code: string, message: string): ScriptResult => ({
  ok: false,
  issues: [{ code, message }],
  outputs: [],
  files: [],
});

const disposed = () => failed('struct.mount.disposed', 'The view was disposed before this ran');

/** The language added to a view that shows something else, once. */
const Added = new WeakMap<StructPlugin, Promise<unknown>>();
function addLanguage(plugin: StructPlugin): Promise<unknown> | undefined {
  if (commandLanguageModels(plugin.models)) return undefined;
  let added = Added.get(plugin);
  if (!added) {
    added = plugin.extensions.mount(CommandLanguageLoaded);
    Added.set(plugin, added);
    added.catch(() => Added.delete(plugin));
  }
  return added;
}

let runs = 0;

export async function runOn(view: ScriptView, script: Script, options: RunOptions): Promise<ScriptResult> {
  try {
    await view.ready;
    const plugin = await view.plugin;
    if (!plugin) return disposed();
    return await inTurn(plugin, () => runNow(plugin, script, options));
  } catch (e) {
    const { code = Invalid, message } = e as { code?: string; message: string };
    return failed(code, message);
  }
}

async function runNow(plugin: StructPlugin, script: Script, options: RunOptions): Promise<ScriptResult> {
  const { language, text, words } = script;
  let removeWords: (() => void) | undefined;
  try {
    await addLanguage(plugin);
    const files = await readGiven(script.files ?? []);
    if (words) removeWords = await plugin.targets.addWords(`command-language.run-${++runs}`, words);
    const args: ScriptRunArgs = { dialect: language, source: text, files, folder: pageFolder(), download: false };
    const run = plugin.commands.run as unknown as StructRunById;
    const { readAs = 'file', signal } = options;
    const r = await run('script.run', args, {
      origin: 'host',
      scope: { origin: readAs },
      ...(signal ? { signal } : {}),
    });
    const value = (r.ok ? r.value : r.detail?.data) as ScriptRunValue | undefined;
    const outputs = (value?.outputs ?? []).map(({ at, ...o }) => ({ ...o, line: lineAt(text, at.from) }));
    // (a view disposed ends a run as one cancelled does: only it reads nothing after)
    if (!r.ok && /\bAborted\.$/.test(r.message) && !signal?.aborted) {
      const after = await run('script.names', {}, { origin: 'host', quiet: true });
      if (!after.ok) return disposed();
    }
    if (!r.ok) return { ok: false, issues: issuesOf(r, text), outputs, files: [] };
    const issues = outputs.filter((o) => o.kind === 'warning').map((o) => hintOf(o.line, o.text));
    const images = value?.files ?? [];
    return { ok: true, issues, outputs, files: images.map((f) => new File([f.bytes as BlobPart], f.name, f)) };
  } finally {
    removeWords?.();
  }
}
