// @vitest-environment jsdom
// @module-tag medium

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { afterEach, beforeEach, expect, it, vi } from 'vitest';
import { start } from '../start.js';

// The example on its own page, with no graphics (jsdom): the panel in the page's sidebar, its answers.

const read = (path: string) => readFileSync(resolve(import.meta.dirname, path));
const File = `${location.origin}/1cbs_full.bcif`;
// the panel's parts load when it asks for them: over the second `waitFor` gives by itself on a busy machine
const until = (test: () => void) => vi.waitFor(test, { timeout: 60_000 });
let made: readonly { dispose(): unknown }[] = [];
let sheet: HTMLStyleElement;
beforeEach(() => {
  const html = read('../index.html').toString();
  // beside what the head has: the worker's next files share it
  sheet = document.head.appendChild(document.createElement('style'));
  sheet.textContent = /<style>([\s\S]*)<\/style>/.exec(html)![1];
  document.body.innerHTML = /<body[^>]*>([\s\S]*)<script/.exec(html)![1];
  Element.prototype.scrollIntoView = () => {}; // jsdom has none
  vi.stubGlobal('fetch', async () => new Response(read('../../../../data/examples/1cbs_full.bcif')));
});
afterEach(async () => {
  for (const m of made) await m.dispose();
  sheet.remove();
  document.body.innerHTML = '';
});

it('Export in the sidebar with the page’s own section, answering at its foot; it goes with the plugin', async () => {
  const copied = vi.fn(async () => {});
  Object.defineProperty(navigator, 'clipboard', { configurable: true, value: { writeText: copied } });
  const [figure] = await start(File);
  made = [figure];
  const sidebar = document.querySelector<HTMLElement>('#export')!;
  const sections = () => [...sidebar.querySelectorAll<HTMLElement>('[data-section]')];
  await until(() => expect(sections().map((s) => s.dataset.section)).toEqual(['figures.caption', 'image', 'camera']));
  // the size the page says, at the journal's resolution
  expect(sidebar.textContent).toContain('2126 × 1417');
  await until(() => expect(sidebar.querySelector('.copy')).not.toBeNull());
  sidebar.querySelector<HTMLElement>('.copy')!.click();
  await until(() => expect(sidebar.textContent).toContain('Copied the caption'));
  expect(copied).toHaveBeenCalledWith(
    expect.stringMatching(/^Figure 2\. Retinoic acid .* close around it\. With it bound, .* nucleus\.$/),
  );
  // the selector of the example's CSS finds the panel; what it takes of the page's colors is a browser's to show
  const root = document.querySelector('#export [data-struct-viewer]')!;
  document.querySelector<HTMLElement>('#theme')!.click();
  expect(root.getAttribute('data-msui-theme')).toBe('light');
  expect(document.querySelector<HTMLElement>('.page')!.dataset.page).toBe('dark');
  await figure.dispose();
  await until(() => expect(sidebar.childElementCount).toBe(0));
});
