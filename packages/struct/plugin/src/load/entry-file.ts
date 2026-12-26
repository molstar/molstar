/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What a document of a page needs of the loads (plugin › Loading › A scene in a page): the file of a database's entry,
// and the scene's structure a document's node became.

import { Asset } from '@molstar/core/util/assets';
import type { StructPlugin, StructPluginInternals } from '../plugin-types.js';
import { EngineTransformers } from '../models/scene-kinds.js';
import type { Ref } from '../models/scene-types.js';
import { codeMessage } from '../reporting/codes.js';
import { codedError } from '../reporting/errors.js';
import { entryLocation, entryNotFound } from './entries.js';

/** A file as a MolViewSpec document names it. */
export interface EntryFileAddress {
  readonly url: string;
  /** `bcif`, or its source's (`mmcif`, `pdb`). */
  readonly format: string;
  /** The database's name. */
  readonly from: string;
}

const engineOf = (plugin: StructPlugin) => (plugin as StructPluginInternals).host.engine;
const failed = (message: string) => {
  const code = 'struct.data.load-failed';
  return codedError(code, codeMessage(code, { message }));
};

/**
 * The file of an entry, by `config.data.entries` as `data.load-entry` finds it. AlphaFold DB's address is in an index,
 * read here; the file itself is not.
 */
export async function entryFile(
  plugin: StructPlugin,
  entry: { readonly id: string; readonly source: string },
  signal?: AbortSignal,
): Promise<EntryFileAddress> {
  const { config } = plugin;
  const source = Object.hasOwn(config.data.entries, entry.source) ? config.data.entries[entry.source] : undefined;
  if (!source)
    throw failed(`no source '${entry.source}'; there is ${Object.keys(config.data.entries).sort().join(', ')}`);
  const at = entryLocation(source, entry.id, {}, config.data.providers.pdb)!;
  const format = at.binary && source.format === 'mmcif' ? 'bcif' : source.format;
  const from = source.label;
  if (!at.index) return { url: at.url, format, from };
  const engine = engineOf(plugin);
  let held: { readonly data: unknown; dispose(): void };
  try {
    held = await engine.runTask(engine.managers.asset.resolve(Asset.Url(at.url), 'json', { signal }));
  } catch (e) {
    if (signal?.aborted) throw e;
    const isMissing = /status code 404/.test((e as Error).message);
    throw failed(isMissing ? `no entry '${entry.id}' in ${from}` : `${from} did not answer for '${entry.id}'`);
  }
  try {
    const found = Array.isArray(held.data) ? (held.data[0] as Record<string, unknown> | undefined)?.[at.index] : '';
    if (typeof found === 'string' && found) return { url: found, format, from };
  } finally {
    held.dispose();
  }
  throw failed(`no entry '${entry.id}' in ${from}`);
}

/** Why a PDB entry's file is not there, and where else it may be. */
export const entryMissing = (plugin: StructPlugin, id: string) =>
  entryNotFound(plugin.config.data.entries, id, {}, plugin.config.data.providers.pdb, undefined).message;

/**
 * The scene's structure made of a document's `structure` node, by the node's `ref`: its name is on the last cell made of
 * the node, a transform where the document moves it.
 */
export function structureOfNode(plugin: StructPlugin, nodeRef: string): Ref | undefined {
  const tag = `mvs-ref:${nodeRef}`;
  const { cells } = engineOf(plugin).state.data;
  for (const cell of cells.values()) {
    if (!cell.obj || !cell.transform.tags?.includes(tag)) continue;
    for (let at: typeof cell | undefined = cell; at; at = cells.get(at.transform.parent)) {
      if (at.transform.transformer.id === EngineTransformers.structureFromModel) return at.transform.ref;
      if (at.transform.parent === at.transform.ref) break;
    }
  }
  return undefined;
}
