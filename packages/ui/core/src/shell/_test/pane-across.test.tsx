/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A pane as long as its content across its side (shell §2.1): a view that asks (`region.across: 'content'`) has its
// pane laid out at its content's length at its side's start (`data-across`, the axis), only alone along its side and
// not while maximized; the length the person keeps (its bar: a drag, the arrows, a double-click fits again) is one undo
// step, kept with the layout.

import { afterEach, describe, expect, it } from 'vitest';
import { flush } from '../../dom/index.js';
import { findView, MinAcrossSize, validateLayout } from '../layout.js';
import { type Mounted, mountShell, probeView } from './fixture.js';

let m: Mounted | undefined;
afterEach(() => {
  m?.dispose();
  m = undefined;
  document.body.innerHTML = '';
});

const views = () => [
  probeView('home', { place: 'head', order: 0 }),
  probeView('plot', { home: 'stage', region: { side: 'right', across: 'content' } }),
  probeView('table', { home: 'stage', region: { side: 'right' } }),
];
const node = (ref: string) => m!.q(`[data-msui-view="${ref}"]`)?.closest<HTMLElement>('[data-pane]') ?? null;
const groupOf = (ref: string) => findView(m!.shell.layout.value, ref)!.group.id;

describe('a pane as long as its content', () => {
  it('beside the content at the right its height fits, at the bottom its width; a view that does not ask, none', () => {
    m = mountShell(views());
    m.shell.place('plot', 'beside', 'right');
    flush();
    expect(node('plot')!.dataset.across).toBe('height');
    m.shell.place('plot', 'beside', 'bottom');
    flush();
    expect(node('plot')!.dataset.across).toBe('width');
    m.shell.place('table', 'beside', 'left');
    flush();
    expect(node('table')!.hasAttribute('data-across')).toBe(false);
  });

  it('none while it shares its side (a split below it), nor while it is maximized', () => {
    m = mountShell(views());
    m.shell.place('plot', 'beside', 'right');
    flush();
    m.shell.split('table', 'bottom', 'plot');
    flush();
    expect(node('plot')!.hasAttribute('data-across')).toBe(false);
    m.shell.close('table');
    m.shell.place('plot', 'beside', 'right');
    flush();
    expect(node('plot')!.dataset.across).toBe('height');
    m.shell.maximize('plot');
    flush();
    expect(node('plot')!.hasAttribute('data-across')).toBe(false);
  });

  it('a kept length: one undo step, its least a header and a row; a double-click on its bar fits again; saved', () => {
    m = mountShell(views());
    m.shell.place('plot', 'beside', 'right');
    flush();
    const s = m.shell;
    s.resizeAcross(groupOf('plot'), 300, { by: 'person' });
    flush();
    expect(node('plot')!.style.getPropertyValue('--msui-shell-across')).toBe('300px');
    expect(validateLayout(JSON.parse(JSON.stringify(s.save())))).toBeDefined();
    expect(findView(validateLayout(JSON.parse(JSON.stringify(s.save())))!, 'plot')!.group.across).toBe(300);
    expect(s.undoLayout()).toBe(true);
    expect(findView(s.layout.value, 'plot')!.group.across).toBeUndefined();
    s.resizeAcross(groupOf('plot'), 10, { by: 'person' });
    expect(findView(s.layout.value, 'plot')!.group.across).toBe(MinAcrossSize);
    flush();
    const bar = node('plot')!.querySelector<HTMLElement>('[role="separator"][aria-orientation="horizontal"]')!;
    bar.dispatchEvent(new MouseEvent('dblclick', { bubbles: true }));
    flush();
    expect(findView(s.layout.value, 'plot')!.group.across).toBeUndefined();
    expect(node('plot')!.style.getPropertyValue('--msui-shell-across')).toBe('');
  });
});
