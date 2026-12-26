// @vitest-environment jsdom
// @module-tag medium

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { densityServerCif } from '@molstar/struct-plugin/testing';
import { afterEach, beforeEach, expect, it, vi } from 'vitest';
import { start } from '../start.js';

// The example on its own page, with no graphics (jsdom) and a map made here: one value in the viewer's slider and the page.

const read = (path: string) => readFileSync(resolve(import.meta.dirname, path));
let made: readonly { dispose(): unknown }[] = [];
let isDown = false;
beforeEach(() => {
  const html = read('../index.html').toString();
  document.head.innerHTML = /<style>[\s\S]*<\/style>/.exec(html)![0];
  document.body.innerHTML = /<body[^>]*>([\s\S]*)<script/.exec(html)![1];
  vi.stubGlobal('fetch', async (url: string | Request) => {
    if (!String(url instanceof Request ? url.url : url).includes('densities'))
      return new Response(read('../../../../data/examples/1cbs_full.bcif'));
    if (isDown) throw new Error('down');
    return new Response(densityServerCif({ n: 9 }) as BodyInit);
  });
});
afterEach(async () => {
  for (const m of made) await m.dispose();
  isDown = false;
  document.head.innerHTML = document.body.innerHTML = '';
});
const at = <T extends HTMLElement>(selector: string) => document.querySelector<T>(selector)!;

it('the slider, a verdict at its level, the level again; the page’s own color input', async () => {
  const [review] = await start(`${location.origin}/1cbs_full.bcif`, 'light', `${location.origin}/densities/box`);
  made = [review];
  expect(review.failed).toBeUndefined();
  const range = await vi.waitFor(() => {
    const input = at<HTMLInputElement>('#level input[type=range]');
    expect(input.value).toBe('1.5');
    return input;
  });
  expect(at('#meaning').textContent).toBe('The usual range to judge a fit in.');
  at('.verdicts button').click();
  range.value = '0.5';
  for (const type of ['input', 'change']) range.dispatchEvent(new Event(type, { bubbles: true }));
  await vi.waitFor(() => expect(review.level.value.value).toBe(0.5));
  expect(at('#meaning').textContent).toMatch(/^Low/);
  expect(at('#log').textContent).toBe('Yesat 1.50 σ');
  at('#log button').click();
  await vi.waitFor(() => expect(range.value).toBe('1.5'));
  const color = at<HTMLInputElement>('#ligand-color');
  color.value = '#ff8800';
  for (const type of ['input', 'change']) color.dispatchEvent(new Event(type));
  const ligand = review.plugin.value('ligand', 'color');
  await vi.waitFor(() => expect(ligand.value.value).toBe('#ff8800'));
});

it('without the density: the page says why, the slider waits', async () => {
  isDown = true;
  const [review] = await start(`${location.origin}/1cbs_full.bcif`, 'light', `${location.origin}/densities/box`);
  made = [review];
  expect(at('#failed').textContent).not.toBe('');
  await vi.waitFor(() => expect(at<HTMLFieldSetElement>('#level fieldset').disabled).toBe(true));
  expect(at<HTMLButtonElement>('.verdicts button').disabled).toBe(true);
});
