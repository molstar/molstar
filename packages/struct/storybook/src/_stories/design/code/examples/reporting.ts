/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The the reporting design's code mocks: a host cancels a long load; a host routes errors to its own reporting.
// `../api/index.js` stands for `@molstar/struct-plugin`.

import { filter } from '@molstar/core/reactive';
import type { StructPlugin } from '../api/index.js';

declare const url: string;
declare function myReport(code: string | undefined, message: string): void;

export async function exampleReporting(plugin: StructPlugin) {
  // A host cancels a long load after 10 s.
  const ac = new AbortController();
  setTimeout(() => ac.abort(), 10_000);
  const r = await plugin.commands.run('data.load-url', { url }, { signal: ac.signal });
  if (!r.ok && r.code === 'aborted') console.log('cancelled; nothing changed');
  else if (!r.ok) console.error(r.detail?.code, r.message, r.hint);

  // A host routes errors to its own reporting.
  plugin.events.log.pipe(filter((e) => e.kind === 'error')).subscribe((e) => myReport(e.code, e.text));
}
