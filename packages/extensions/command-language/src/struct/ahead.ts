/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { PreparedRun, StructCommandContext, StructExtensionContext } from '@molstar/struct-plugin';
import { entryLocation, holdFiles } from '@molstar/struct-plugin/extension';
import type { Command } from '../language/ir.js';
import { Engines } from './running.js';

// What a text loads, read before its run waits for the lane (_spec §11.1): nothing else waits for a download. The run
// then reads the held bytes; what could not be read it asks for itself, and says why in the load's words.

/** The address a load reads; none: a file given, or an entry whose address is in an index. */
function addressOf(ctx: StructExtensionContext, c: Command): string | undefined {
  if (c.kind !== 'load') return undefined;
  if ('url' in c.from) return c.from.url;
  if (!('entry' in c.from)) return undefined;
  const { entries, providers } = ctx.config.data;
  const source = entries[c.from.entry.db];
  const at = source && entryLocation(source, c.from.entry.id, {}, providers.pdb);
  return at?.index ? undefined : at?.url;
}

/** `assets`: the run's own, which its read scope judges. */
export async function readAhead(
  ctx: StructExtensionContext,
  { assets }: StructCommandContext,
  commands: readonly Command[],
  signal: AbortSignal,
): Promise<PreparedRun | undefined> {
  const engine = Engines.get(ctx.models);
  const urls = new Set(commands.map((c) => addressOf(ctx, c)).filter((url) => url !== undefined));
  if (!engine || !assets || !urls.size) return undefined;
  const held = holdFiles(engine as never, assets, urls);
  const stop = () => held.drop(new Set());
  signal.addEventListener('abort', stop, { once: true });
  if (signal.aborted) stop();
  await held.done;
  signal.removeEventListener('abort', stop);
  return held;
}
