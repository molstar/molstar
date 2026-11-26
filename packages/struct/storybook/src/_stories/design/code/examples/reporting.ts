/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The the reporting design's code mocks: a host cancels a long load; a host routes errors to its own reporting.
// Imports are the package's; `../api/index.js` holds only what it lacks (the viewer, `loci`, stock formats).

import { filter } from '@molstar/core/reactive';
import type { Task } from '@molstar/core/task';
import { type StructPlugin } from '@molstar/struct-plugin';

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

// A host's own work as a task: shown in the status column, cancellable, never a history step.
export async function exampleRunTask(plugin: StructPlugin, rows: readonly string[], analysis: Task<number>) {
  const controller = new AbortController();
  // An async function: its progress and its signal from the task's context.
  const counted = await plugin.runTask(
    'Counting contacts',
    async (ctx) => {
      let n = 0;
      for (let i = 0; i < rows.length; i++) {
        if (ctx.signal.aborted) break;
        if (rows[i].includes('HETATM')) n++;
        if (i % 1000 === 0) ctx.progress({ current: i, max: rows.length });
      }
      return n;
    },
    { signal: controller.signal },
  );
  // A @molstar/core Task, as v5's runTask took one: its runtime context's progress is the task's.
  const score = await plugin.runTask(analysis);
  return { counted, score };
}
