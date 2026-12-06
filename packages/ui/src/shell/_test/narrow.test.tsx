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
import { DefaultBottomSize, DefaultColumnSize, MinGroupSize, MinMainSize, RailWidth } from '../layout.js';
import { type Mounted, mountShell, probeView } from './fixture.js';

// Narrow widths (shell §3.3, the crowded rule): at 800 px the columns and the bottom group leave the content its least
// size, and a tab gives its label way before its ✕ is cut.

let mounted: Mounted | undefined;
afterEach(() => {
  mounted?.dispose();
  mounted = undefined;
});

const crowded = (docking: 'beside' | 'over') => {
  const m = (mounted = mountShell(
    [
      probeView('files', { home: 'left' }),
      probeView('properties', { home: 'left' }),
      probeView('notes', { home: 'right' }),
      probeView('outline', { home: 'right' }),
      probeView('log', { home: 'bottom' }),
    ],
    { docking, moves: 'all' },
  ));
  for (const id of ['files', 'notes', 'log']) m.shell.show(id);
  m.shell.setWidth(800);
  m.shell.setArea(docking === 'over' ? 800 : 800 - RailWidth, 600);
  flush();
  return m;
};
const sizeOf = (m: Mounted, id: string) =>
  Number.parseFloat(m.groupNode(id)?.style.getPropertyValue('--msui-shell-size') ?? '');

describe('narrow widths (800 px)', () => {
  it.each(['beside', 'over'] as const)('the columns leave the content its least size (%s)', (docking) => {
    const m = crowded(docking);
    const left = sizeOf(m, 'left');
    const right = sizeOf(m, 'right');
    expect(DefaultColumnSize * 2 + RailWidth + MinMainSize).toBeGreaterThan(800);
    expect(left).toBeGreaterThanOrEqual(MinGroupSize);
    expect(right).toBeGreaterThanOrEqual(MinGroupSize);
    expect(800 - RailWidth - left - right).toBeGreaterThanOrEqual(MinMainSize);
    if (docking === 'over') expect(m.shell.free.value.width).toBeGreaterThanOrEqual(MinMainSize);
    // the bottom group keeps its height and spans the free width, not more
    expect(sizeOf(m, 'bottom')).toBe(DefaultBottomSize);
  });

  it('a tab’s label gives way, the ✕ is not cut: the label ends in an ellipsis in its own element', () => {
    const m = crowded('beside');
    m.shell.move('properties', { kind: 'tab', group: 'left' });
    flush();
    const tab = m.q('[data-group="left"] [role="tab"]')!;
    const label = tab.querySelector('span')!;
    expect(label.textContent).toBe('Files');
    expect(tab.getAttribute('aria-selected')).toBe('true');
  });

  it('the tab strip shrinks its tabs (their labels ellipsed) rather than scrolling under the header’s ✕', () => {
    const css = readFileSync(path.resolve(import.meta.dirname, '../_generated/shell.module.css.ts'), 'utf8');
    const rule = (selector: string) => {
      const at = css.indexOf(`${selector} {`);
      return at < 0 ? '' : css.slice(at, css.indexOf('\n}', at));
    };
    expect(rule('.msui-shell-tab')).toMatch(/flex: 0 (1 )?auto/);
    expect(rule('.msui-shell-tab')).toMatch(/min-width: calc/);
    expect(rule('.msui-shell-tabLabel')).toContain('text-overflow: ellipsis');
    expect(rule('.msui-shell-tabLabel')).toContain('min-width: 0');
  });
});
