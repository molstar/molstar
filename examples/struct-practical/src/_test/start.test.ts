/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// @vitest-environment jsdom

import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { afterEach, expect, it, vi } from 'vitest';
import { start } from '../start.js';
import { Tasks } from '../tasks.js';

// The page of the practical with no graphics (jsdom): each task's structure in place of the one before, and its answer
// said by commands that find their places in it.

const read = (path: string) => readFileSync(resolve(import.meta.dirname, path));
let made: { dispose(): unknown } | undefined;
afterEach(async () => {
  await made?.dispose();
  document.body.innerHTML = '';
});

it('a task: its structure, its question, its answer in the picture', async () => {
  document.body.innerHTML = /<body[^>]*>([\s\S]*)<script/.exec(read('../index.html').toString())![1];
  vi.stubGlobal('fetch', async (url: string | Request) => {
    const name = `${typeof url === 'string' ? url : url.url}`.split('/').pop();
    return new Response(read(`../../../../data/examples/${name}`));
  });
  const [page] = await start((entry) => `${location.origin}/${entry}.bcif`);
  made = page;
  const { plugin } = page.viewer;
  const buttons = [...document.querySelectorAll<HTMLButtonElement>('#tasks button')];
  expect(buttons.map((b) => b.textContent)).toEqual(Tasks.map((t) => t.title));
  const answer = document.getElementById('answer')!;
  for (const [i, task] of Tasks.entries()) {
    buttons[i].click();
    await page.settled();
    expect(plugin.models.scene.resolveStructures().refs).toHaveLength(1);
    expect(document.getElementById('question')!.textContent).toBe(task.question);
    expect(answer.hidden).toBe(true);
    document.getElementById('show')!.click();
    await page.settled();
    expect(answer.hidden).toBe(false);
    expect(plugin.models.focus.current.value).toBeDefined();
    // (a distance is not drawn with no graphics: that its atoms are there)
    for (const target of (task.distances ?? []).flat())
      expect((await plugin.commands.run('selection.set', { target })).ok, target).toBe(true);
  }
});
