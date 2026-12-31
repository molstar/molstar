/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { createStructViewerHost } from '@molstar/struct-viewer/host';
import { type Task, Tasks } from './tasks.js';

const Data = '../../../data/examples';
/** Where a task's structure is: files here, as well the addresses of an archive. */
export const fileOf = (entry: string) => `${Data}/${entry}.bcif`;

/** What the page does is told from what a person did, in the viewer's History. */
const AsPage = { origin: 'host' } as const;

const byId = (id: string) => document.getElementById(id)!;

/** A page of a course: the questions at the side, the whole viewer to answer them in. */
export async function start(file: (entry: string) => string = fileOf) {
  // #region practical-viewer
  const viewer = await createStructViewerHost('viewer', {
    options: { panel: 'collapsed', theme: 'light' },
    loads: [{ kind: 'url', url: file(Tasks[0].entry) }],
  });
  // #endregion

  // #region practical-open
  /** A task's structure in place of the one before, and of what was made with it. */
  const open = async (task: Task) => {
    await viewer.plugin.commands.run('session.clear', { confirm: true }, AsPage);
    await viewer.load({ kind: 'url', url: file(task.entry) });
  };
  // #endregion

  // #region practical-answer
  /** The answer in the picture, by the commands that the viewer's own buttons run. */
  const answer = async ({ look, distances = [] }: Task) => {
    const { run } = viewer.plugin.commands;
    await run('focus.set', { target: look }, AsPage);
    for (const targets of distances) await run('measurement.add', { kind: 'distance', targets: [...targets] }, AsPage);
  };
  // #endregion

  let current = Tasks[0];
  // one thing after another, however fast the buttons are pressed
  let last: Promise<unknown> = viewer.loaded;
  const next = (what: () => Promise<unknown>) => (last = last.then(what, what));

  const show = (task: Task) => {
    current = task;
    for (const [i, button] of [...byId('tasks').children].entries())
      button.setAttribute('aria-pressed', `${Tasks[i] === task}`);
    for (const part of ['about', 'question', 'hint', 'answer'] as const) byId(part).textContent = task[part];
    byId('answer').hidden = true;
    byId('show').hidden = false;
    byId('own').setAttribute('href', `https://molstar.org/struct-viewer/beta/?pdb=${task.entry}`);
  };
  byId('tasks').replaceChildren(
    ...Tasks.map((task) => {
      const button = document.createElement('button');
      button.type = 'button';
      button.textContent = task.title;
      button.addEventListener('click', () => {
        if (task === current) return;
        show(task);
        void next(() => open(task));
      });
      return button;
    }),
  );
  byId('show').addEventListener('click', () => {
    byId('answer').hidden = false;
    byId('show').hidden = true;
    const task = current;
    void next(() => answer(task));
  });
  show(current);
  await viewer.loaded;
  return [{ viewer, settled: () => last, dispose: () => viewer.dispose() }] as const;
}
