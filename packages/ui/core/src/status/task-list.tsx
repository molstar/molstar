/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The running tasks as a list (status §2): an app's view of what runs (History's head). A module of its own, apart
// from the status line, so an app's start does not load it.

import { derive } from '@molstar/core/reactive';
import { Button } from '../components/button/button.js';
import { Icon } from '../components/icon/icon.js';
import { deepActiveElement, effect, For, frames, on, setAttr, Show } from '../dom/index.js';
import { ViewEmpty } from '../components/view/blocks.js';
import { ViewRow } from '../components/view/row.js';
import { keepFocus } from './focus.js';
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

/**
 * Every running task and its parts, a level in (`taskTree`), each its label, its progress and its Cancel
 * (`cancelTask`: its own abort, else its task's). Rows are made once per id. Nothing running: `labels.noTasks`. The task
 * a pill's press asked for (`StatusModel.showTask`) is brought into view with the focus on its row; Escape there gives
 * the focus back.
 */
export function TaskList(props: {
  status: StatusModel;
  labels?: Partial<TaskListLabels>;
  class?: string;
  /** Where the focus goes when the row that has it ends; none: another row, if one runs. */
  returnFocus?(): HTMLElement | null | undefined;
}) {
  const { status } = props;
  let root: HTMLElement | undefined;
  let back: { readonly id: string; readonly to?: () => boolean } | undefined;
  let tries = 0;
  const rowOf = (id: string) =>
    [...(root?.querySelectorAll<HTMLElement>('[data-task-row]') ?? [])].find((r) => r.dataset.taskRow === id);
  // once it is drawn (a view that loads, a panel that opens: the next frames)
  const take = frames(() => {
    const asked = status.asked.value;
    if (!asked) return;
    const row = rowOf(asked.id);
    row?.focus({ preventScroll: true });
    if (row && deepActiveElement(row.ownerDocument) === row) {
      row.scrollIntoView?.({ block: 'nearest' });
      back = { id: asked.id, to: asked.back };
      status.tookTask();
    } else if (--tries > 0) take.request();
  });
  effect(status.asked, (asked) => {
    tries = 60;
    if (asked) take.request();
  });
  const listen = (el: HTMLElement) => {
    root = el;
    on<KeyboardEvent>(el, 'keydown', (e) => {
      const row = (e.target as Element).closest<HTMLElement>('[data-task-row]');
      if (e.key !== 'Escape' || e.defaultPrevented || !row || row.dataset.taskRow !== back?.id) return;
      // one it cannot give back is the app's Escape
      if (back?.to?.()) e.preventDefault();
      back = undefined;
    });
  };
  const next = () => props.returnFocus?.() ?? root?.querySelector<HTMLElement>('[data-task-row]');
  const l = { ...DefaultTaskListLabels, ...props.labels };
  return (
    <div class={props.class} style="display: flex; flex-direction: column; min-width: 0;" ref={listen}>
      <Show when={derive(status.taskTree, (t) => t.length === 0)}>{() => <ViewEmpty>{l.noTasks}</ViewEmpty>}</Show>
      <div role="list" aria-label={l.tasks}>
        <For each={status.taskTree} by={(r) => `${r.id}|${r.level}`}>
          {(r) => <TaskRow status={status} id={r.id} level={r.level} labels={l} next={next} />}
        </For>
      </div>
    </div>
  );
}

function TaskRow(props: {
  status: StatusModel;
  id: string;
  level: number;
  labels: TaskListLabels;
  next(): HTMLElement | null | undefined;
}) {
  const { status, id, labels: l } = props;
  const task = status.task(id);
  const label = derive(task, (t) => t?.label ?? '');
  const description = derive(
    task,
    (t) => t?.detail ?? (t?.progress === undefined ? l.running : l.progress(Math.round(t.progress * 100))),
  );
  // its own abort or an ancestor's: the whole list, so a task above gaining or losing its abort is told
  const cancelable = derive(status.tasks, () => !!abortOf(status, id));
  const row = (
    <ViewRow
      role="listitem"
      level={props.level}
      icon="loader-circle"
      label={label}
      description={description}
      data-task-row={id}
      trailing={
        <Button
          variant="ghost"
          size="xs"
          rowState
          icon={<Icon name="x" />}
          title={derive(label, (x) => l.cancel(x))}
          disabled={derive(cancelable, (c) => !c)}
          onClick={() => void cancelTask(status, id)}
        />
      }
    />
  ) as HTMLElement;
  setAttr(row, 'tabindex', '-1');
  keepFocus(row, props.next);
  return row;
}
