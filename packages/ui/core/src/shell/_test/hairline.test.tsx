// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import path from 'node:path';
import { afterEach, describe, expect, it } from 'vitest';
import { flush } from '../../dom/index.js';
import { applyGeneratedSheet } from '../../testing/sheet.js';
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

  it('is drawn by the stylesheet on that side: the group’s hairline is the inset shadow on the node’s side', () => {
    const remove = applyGeneratedSheet(path.resolve(import.meta.dirname, '..', '_generated', 'shell.module.css.ts'));
    try {
      const m = (mounted = mountDocked());
      m.shell.move('outline', { kind: 'edge', home: 'bottom' });
      m.shell.move('properties', { kind: 'split', node: 'main', side: 'top' });
      flush();
      const hairline = (ref: string) => {
        const node = m.groupNode(findView(m.shell.layout.value, ref)!.group.id)!;
        return getComputedStyle(node.firstElementChild!).getPropertyValue('--msui-hairline');
      };
      expect(hairline('notes')).toMatch(/^inset 1px 0 0\b/);
      expect(hairline('outline')).toMatch(/^inset 0 1px 0\b/);
      expect(hairline('files')).toMatch(/^inset -1px 0 0\b/);
      // a group docked above the main area: its hairline under it
      expect(side(m, 'properties')).toBe('bottom');
      expect(hairline('properties')).toMatch(/^inset 0 ?-1px 0\b/);
    } finally {
      remove();
    }
  });
});

describe('right to left', () => {
  it('the main area’s panes stay at the sides the model says: a row of them is laid left to right', () => {
    const remove = applyGeneratedSheet(path.resolve(import.meta.dirname, '..', '_generated', 'shell.module.css.ts'));
    try {
      const m = (mounted = mountDocked());
      m.root.dir = 'rtl';
      m.shell.move('outline', { kind: 'region', side: 'right' });
      flush();
      const row = m.root.querySelector('.msui-shell-region [data-dir="row"]:has([data-pane])')!;
      expect(getComputedStyle(row).flexDirection).toBe('row-reverse');
    } finally {
      remove();
    }
  });
});
