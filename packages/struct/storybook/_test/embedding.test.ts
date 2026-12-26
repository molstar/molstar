// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import canvas from '@molstar/struct-canvas-example/src/embed.ts?raw';
import html from '@molstar/struct-react-panel-example/src/index.html?raw';
import panel from '@molstar/struct-react-panel-example/src/panel.tsx?raw';
import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { expect, it } from 'vitest';
import { codeOf, pageOf } from '../src/_stories/embedding/host-page.js';

// What the Embedding stories take from the examples' files; that each example works is its own test.

// (a stylesheet's import is empty in Vitest)
const look = readFileSync(resolve(import.meta.dirname, '../../../../examples/struct-own-look/src/look.css'), 'utf8');

it('the code shown is the file without its header, its own comments kept', () => {
  expect(codeOf(canvas)).toMatch(/^import \{ createStructCanvas \}/);
  expect(codeOf(canvas)).toContain('/** A canvas in the element');
  expect(codeOf(panel)).toMatch(/^import \{ useEffect/);
  expect(codeOf(look)).toMatch(/^\/\* The viewer's root/);
});

it('the page drawn is the example’s, with its styles, without its script, one section of it where asked', () => {
  const page = pageOf({ html, section: 'react' });
  expect(page.querySelector('style')?.textContent).toContain('.page');
  expect(page.querySelector('script')).toBeNull();
  expect(page.querySelector('#react')).not.toBeNull();
  expect(page.querySelector('#view')).toBeNull();
});
