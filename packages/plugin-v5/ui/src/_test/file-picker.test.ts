/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Zuolin Cheng <zuolin8@vt.edu>
 */

// @vitest-environment jsdom

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { createElement } from 'react';
import { renderToStaticMarkup } from 'react-dom/server';
import { afterEach, expect, it, vi } from 'vitest';
import { FileControl, FileListControl } from '../controls/parameters.js';

afterEach(() => vi.unstubAllGlobals());

it.each([
  ['iPhone Safari', '(iPhone; CPU iPhone OS 17_0) AppleWebKit/605.1.15 Version/17.0 Mobile Safari/604.1', 5, false],
  [
    'iPad Safari with a desktop UA',
    '(Macintosh; Intel Mac OS X) AppleWebKit/605.1.15 Version/17.0 Safari/605.1.15',
    5,
    false,
  ],
  ['macOS Safari', '(Macintosh; Intel Mac OS X) AppleWebKit/605.1.15 Version/17.0 Safari/605.1.15', 0, true],
  ['iPhone Chrome', '(iPhone; CPU iPhone OS 17_0) AppleWebKit/605.1.15 CriOS/140.0 Mobile Safari/604.1', 5, true],
] as const)('%s uses the expected picker filter', (_, userAgent, maxTouchPoints, filtered) => {
  vi.stubGlobal('navigator', { userAgent, maxTouchPoints });
  const accept = '.pdb,.gro,.xtc';
  const props = { name: 'file', onChange: () => {}, value: null };
  const single = renderToStaticMarkup(createElement(FileControl, { ...props, param: PD.File({ accept }) }));
  const multiple = renderToStaticMarkup(createElement(FileListControl, { ...props, param: PD.FileList({ accept }) }));
  for (const markup of [single, multiple]) {
    const host = document.createElement('div');
    host.innerHTML = markup;
    expect(host.querySelector('input')?.getAttribute('accept')).toBe(filtered ? accept : null);
  }
});
