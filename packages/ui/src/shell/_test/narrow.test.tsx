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
import {
  DefaultBottomSize,
  DefaultColumnSize,
  edgeOf,
  findView,
  MinGroupSize,
  MinMainSize,
  RailWidth,
} from '../layout.js';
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

  it('a shortened label names itself in a tooltip (it is marked as overflow-aware)', () => {
    const m = crowded('beside');
    m.shell.move('properties', { kind: 'tab', group: 'left' });
    flush();
    const label = m.q('[data-group="left"] [role="tab"] span')!;
    expect(label.hasAttribute('data-tip-overflow')).toBe(true);
  });

  it('the tab strip shrinks its tabs, the ellipsis on the label, the ✕ and the fold button keep their size', () => {
    const css = readFileSync(path.resolve(import.meta.dirname, '../_generated/shell.module.css.ts'), 'utf8');
    const view = readFileSync(path.resolve(import.meta.dirname, '../_generated/view.module.css.ts'), 'utf8');
    const rule = (text: string, selector: string) => {
      const at = text.indexOf(`${selector} {`);
      return at < 0 ? '' : text.slice(at, text.indexOf('\n}', at));
    };
    const tab = rule(css, '.msui-shell-tab');
    expect(tab).toMatch(/flex: 0 (1 )?auto/);
    expect(tab).toMatch(/min-width: calc/);
    const label = rule(css, '.msui-shell-tabLabel');
    for (const decl of ['text-overflow: ellipsis', 'overflow: hidden', 'min-width: 0']) expect(label).toContain(decl);
    // the ✕ and the fold button are header buttons that never shrink; the strip is what gives way
    expect(rule(view, '.msui-shell-view-headerButton')).toContain('flex: none');
    expect(rule(css, '.msui-shell-tabs')).toMatch(/flex: 1/);
    expect(rule(css, '.msui-shell-tabs')).toContain('min-width: 0');
    // a badge sits inside its tab, and the tab's least width has room for it
    expect(tab).toMatch(/&:has\( ?> \[data-badge\]\) \{\s*min-width: calc\([^;]*--msui-shell-badge/);
    expect(tab).toMatch(/& > \[data-badge\] \{\s*top: var\(--msui-space-1\);\s*right: var\(--msui-space-1\)/);
  });

  it.each(['beside', 'over'] as const)(
    'three columns: the right one folds into the rail, the content keeps its least (%s)',
    (docking) => {
      const m = crowded(docking);
      m.shell.setWidth(1440);
      m.shell.move('outline', { kind: 'split', node: 'main', side: 'right' }, { by: 'person' });
      flush();
      expect((edgeOf(m.shell.layout.value, 'right') as { fold?: unknown }).fold).toBeUndefined();
      m.shell.setWidth(800);
      flush();
      // folded as the person's fold: its node not drawn, Notes a button in the rail
      expect(m.shell.layout.value.root.kind === 'split' && edgeOf(m.shell.layout.value, 'right')).toMatchObject({
        fold: { by: 'person' },
      });
      expect(m.q('[data-node="right"]')?.getAttribute('data-shown')).toBe('false');
      expect(sizeOf(m, 'g3')).toBe(findView(m.shell.layout.value, 'outline')!.group.size);
      expect(m.railButton('Notes')).not.toBeNull();
      const l = m.shell.layout.value;
      const left = (edgeOf(l, 'left') as { size: number }).size;
      const outline = findView(l, 'outline')!.group.size!;
      expect(800 - RailWidth - left - outline).toBeGreaterThanOrEqual(MinMainSize);
      expect(sizeOf(m, 'left')).toBe(left);
    },
  );
});
