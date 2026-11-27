/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The running tasks as a list (status §2): an app's view of what runs (History's head). A module of its own, apart
// from the status line, so an app's start does not load it; written with the runtime's `jsx` (a `.ts` module: the
// package's wildcard export).

import { derive } from '@molstar/core/reactive';
import { Button } from '../components/button/button.js';
import { Icon } from '../components/icon/icon.js';
import { For, Show } from '../dom/index.js';
import { jsx } from '../dom/jsx-runtime.js';
import { ViewEmpty, ViewRow } from '../shell/view-frame.js';
import { DefaultStatusLabels, type StatusLabels } from './status-line.js';
import type { StatusModel } from './status-model.js';

/** The tasks view's words beside the status line's (`cancel`, `progress`). */
export interface TaskListLabels extends StatusLabels {
  /** A task whose progress is not known. */
  running: string;
  /** The list's accessible name, and what it says with nothing running. */
  tasks: string;
  noTasks: string;
}

export const DefaultTaskListLabels: TaskListLabels = {
  ...DefaultStatusLabels,
  running: 'Running',
  tasks: 'Running tasks',
  noTasks: 'Nothing is running.',
};

/**
 * Every running task and its parts, a level in (`taskTree`), each its label, its progress and its Cancel (the model's
 * `cancelTask`: its own abort, else its task's). Rows are made once per id. Nothing running: `labels.noTasks`.
 */
export function TaskList(props: { status: StatusModel; labels?: Partial<TaskListLabels>; class?: string }): Node {
  const { status } = props;
  const l = { ...DefaultTaskListLabels, ...props.labels };
  return jsx('div', {
    class: props.class,
    style: 'display: flex; flex-direction: column; min-width: 0;',
    children: [
      jsx(Show, {
        when: derive(status.taskTree, (t) => t.length === 0),
        children: () => jsx(ViewEmpty, { children: l.noTasks }),
      }),
      jsx('div', {
        role: 'list',
        'aria-label': l.tasks,
        children: jsx(For, {
          each: status.taskTree,
          by: (r: { id: string; level: number }) => `${r.id}|${r.level}`,
          children: (r: { id: string; level: number }) => taskRow(status, r.id, r.level, l),
        }),
      }),
    ],
  });
}

/** The abort that stops a task (status §1): its own, else its nearest ancestor's (a part stops with its task). */
function abortOf(status: StatusModel, id: string): (() => void) | undefined {
  for (let t = status.task(id).value; t; t = t.parent === undefined ? undefined : status.task(t.parent).value)
    if (t.abort) return t.abort;
  return undefined;
}

/** Cancels a task (its own abort, else its task's); false when none can stop it. */
export function cancelTask(status: StatusModel, id: string): boolean {
  const abort = abortOf(status, id);
  abort?.();
  return !!abort;
}

function taskRow(status: StatusModel, id: string, level: number, l: TaskListLabels): Node {
  const task = status.task(id);
  const label = derive(task, (t) => t?.label ?? '');
  const description = derive(task, (t) =>
    t?.progress === undefined ? l.running : l.progress(Math.round(t.progress * 100)),
  );
  const cancelable = derive(task, () => !!abortOf(status, id));
  return jsx(ViewRow, {
    role: 'listitem',
    level,
    icon: 'loader-circle',
    label,
    description,
    'data-task-row': id,
    trailing: jsx(Button, {
      variant: 'ghost',
      size: 'xs',
      rowState: true,
      icon: jsx(Icon, { name: 'x' }),
      title: derive(label, (x) => l.cancel(x)),
      disabled: derive(cancelable, (c) => !c),
      onClick: () => void cancelTask(status, id),
    }),
  });
}
