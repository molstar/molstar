/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { State } from '@molstar/core/reactive';
import { createElement } from 'react';
import { renderToString } from 'react-dom/server';
import { expect, it, vi } from 'vitest';
import { Slider } from '../../components/field/slider.js';
import { UiElementHost, UiPart, useReactive } from '../index.js';

// On a server (no document): the entry loads, a part is its host, nothing of it rendered (react §5).

it('loads and renders without a document', () => {
  expect(typeof document).toBe('undefined');
  const error = vi.spyOn(console, 'error').mockImplementation(() => {});
  const name = new State('one');
  const Page = () =>
    createElement(
      'main',
      null,
      useReactive(name),
      createElement(UiPart, { part: Slider as never, props: {}, className: 'wide' }),
      createElement(UiPart, { part: Slider as never, props: {}, children: 'later' as never }),
      createElement(UiElementHost, { tag: 'msui-card', className: 'card' }),
    );
  expect(renderToString(createElement(Page))).toBe(
    '<main>one<div class="wide"></div><div><div style="display:contents"></div></div><msui-card class="card"></msui-card></main>',
  );
  expect(error).not.toHaveBeenCalled();
});
