/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import * as single from '../single.js';

describe('the single-file entry (viewer › The app)', () => {
  it('exports the composition a page runs with no build step', () => {
    expect(Object.keys(single).sort()).toEqual([
      'appPluginSpec',
      'appPorts',
      'appViewerParts',
      'appViewerSpec',
      'composeApp',
      'createViewer',
      'defineElement',
    ]);
  });
});
