// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import path from 'node:path';
import { afterEach, describe, expect, it } from 'vitest';
import { flush } from '../../dom/index.js';
import { findView } from '../layout.js';
import { mountDocked } from './dock-geometry.js';
import type { Mounted } from './fixture.js';

// Every docked part draws its hairline on its side toward the main area, whichever edge it is at (docking Defaults): the
// node says the side (`data-toward`), `shell.module.css` draws it.

let mounted: Mounted | undefined;
afterEach(() => {
  mounted?.dispose();
  mounted = undefined;
});

describe('the docked groups’ hairline', () => {
  const side = (m: Mounted, ref: string) =>
    m.groupNode(findView(m.shell.layout.value, ref)!.group.id)?.getAttribute('data-toward');

  it('toward the main area: the left column’s on its right, the right column’s on its left, a bottom group’s on its top', () => {
    const m = (mounted = mountDocked());
    expect(side(m, 'files')).toBe('right');
    expect(side(m, 'notes')).toBe('left');
    m.shell.move('outline', { kind: 'edge', home: 'bottom' });
    flush();
    expect(side(m, 'outline')).toBe('top');
    // the rail's column is unchanged
    expect(side(m, 'notes')).toBe('left');
  });

  it('is drawn by the stylesheet on that side', () => {
    const css = readFileSync(path.resolve(import.meta.dirname, '..', '_generated', 'shell.module.css.ts'), 'utf8');
    for (const [toward, inset] of [
      ['right', 'inset -1px 0 0'],
      ['top', 'inset 0 1px 0'],
      ['bottom', 'inset 0 -1px 0'],
    ]) {
      expect(css).toMatch(new RegExp(`\\[data-toward="${toward}"\\] > &[^}]*--msui-hairline: ${inset}`));
    }
  });
});
