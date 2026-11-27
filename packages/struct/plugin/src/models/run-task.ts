/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `plugin.runTask`'s work (plugin › Reporting › Tasks), a chunk of its own: the task is listed when it is asked for,
// its work runs here. A core `Task` runs in an observed context whose abort the task's signal requests (at once, with
// or without a progress update); its progress tree's root is the task's. An abort rejects with `struct.task.aborted`,
// never logged; a failure is logged (`struct.task.failed`) and rejects with its error.

import { Task } from '@molstar/core/task';
import { CreateObservableCtx, ExecuteInContext } from '@molstar/core/task/execution/observable';
import { codeMessage } from '../reporting/codes.js';
import { codedError } from '../reporting/errors.js';
import type { StructTasks, TaskContext, TaskProgress } from './tasks.js';

type Host = ReturnType<StructTasks['host']>;

export async function runTaskWork<T>(
  host: Host,
  label: string,
  what: Task<T> | ((ctx: TaskContext) => Promise<T>),
): Promise<T> {
  const { signal } = host;
  const aborted = () => codedError('struct.task.aborted', codeMessage('struct.task.aborted', { label }));
  let off: (() => void) | undefined;
  try {
    if (signal.aborted) throw aborted();
    if (typeof what === 'function') return await what({ id: host.id, progress: host.progress, signal });
    const ctx = CreateObservableCtx(
      what,
      (p) => {
        const n = p.root.progress;
        host.progress(
          n.isIndeterminate ? 'indeterminate' : ({ current: n.current, max: n.max, label: n.message } as TaskProgress),
        );
      },
      0,
    );
    const onAbort = () => (ctx as unknown as { info: { tryAbort(r?: string): void } }).info.tryAbort('Cancelled');
    signal.addEventListener('abort', onAbort, { once: true });
    off = () => signal.removeEventListener('abort', onAbort);
    return await ExecuteInContext(ctx, what);
  } catch (e) {
    // an abort rejects as `aborted`, never logged as an error
    if (signal.aborted || Task.isAbort(e)) throw aborted();
    const code = 'struct.task.failed';
    host.report({
      code,
      severity: 'error',
      message: codeMessage(code, { label, message: e instanceof Error ? e.message : String(e) }),
    });
    throw e;
  } finally {
    off?.();
    host.end();
  }
}
