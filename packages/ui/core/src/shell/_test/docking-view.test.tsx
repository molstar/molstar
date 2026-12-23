/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Docking `over` drawn (shell §2.1): the main area fills the layout's box on the ground under the docked parts, its
// place in the tree an empty slot; the docked tree takes no pointer except its parts; the main area's own layers follow
// the free rectangle. jsdom lays nothing out: the boxes are the DOM's places and the rules the stylesheet's text, each
// rule's selector checked against the DOM it is meant for.

import { readFileSync } from 'node:fs';
import path from 'node:path';
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { flush } from '../../dom/index.js';
import type { ShellOptions } from '../shell-model.js';
import { type Mounted, mountShell, probeView, stubResizeObserver } from './fixture.js';

const css = ['shell', 'windows', 'layers', 'rail']
  .map((s) => readFileSync(path.resolve(import.meta.dirname, '..', '_generated', `${s}.module.css.ts`), 'utf8'))
  .join('\n');

/** The declarations of the block that opens with `head {` (up to its closing brace, nested blocks included). */
function block(head: string): string {
  const at = css.indexOf(`${head} {`);
  if (at < 0) return '';
  let depth = 0;
  for (let i = css.indexOf('{', at); i < css.length; i++) {
    if (css[i] === '{') depth++;
    else if (css[i] === '}' && --depth === 0) return css.slice(at, i + 1);
  }
  return '';
}

let m: Mounted | undefined;
beforeEach(() => {
  vi.stubGlobal('matchMedia', () => ({ matches: false, addEventListener() {}, removeEventListener() {} }));
});
afterEach(() => {
  m?.dispose();
  m = undefined;
});

function mount(options: ShellOptions = {}) {
  m = mountShell(
    [
      probeView('files', { home: 'left' }),
      probeView('properties'),
      probeView('outline'),
      probeView('notes', { home: 'bottom' }),
    ],
    { sizes: { left: 200, right: 220, bottom: 120 }, ...options },
  );
  m.shell.show('properties');
  flush();
  return m;
}

const shellRoot = (m: Mounted) => m.q('[data-msui-shell]')!;

describe('docking beside', () => {
  it('draws the main area as the docked tree’s leaf, as before', () => {
    const m = mount();
    expect(shellRoot(m).hasAttribute('data-docking')).toBe(false);
    expect(m.main().parentElement!.matches('[data-node="main"]')).toBe(true);
    expect(m.q('[data-msui-main-slot]')).toBeNull();
    expect(m.q('.msui-shell-ground')).toBeNull();
    expect(m.main().style.getPropertyValue('--msui-shell-free-left')).toBe('');
  });
});

describe('docking over', () => {
  it('the main area fills the layout’s box on the ground; its place in the tree is an empty slot', () => {
    const m = mount({ docking: 'over' });
    const root = shellRoot(m);
    expect(root.getAttribute('data-docking')).toBe('over');
    const ground = m.main().parentElement!;
    expect(ground.matches('.msui-shell-shell[data-docking="over"] > .msui-shell-layout > .msui-shell-ground')).toBe(
      true,
    );
    // the ground first: the parts after it paint over it
    expect(ground.parentElement!.firstElementChild).toBe(ground);
    const slot = m.q('[data-node="main"] > [data-msui-main-slot]')!;
    expect(slot.childElementCount).toBe(0);
    expect(slot.contains(m.main())).toBe(false);
    // the ground fills the layout's box, the main area fills the ground and paints the stage's colour
    const g = block('.msui-shell-ground');
    expect(g).toContain('position: absolute');
    expect(g).toContain('inset: 0');
    expect(block('.msui-shell-main')).toContain('background: var(--msui-stage-color, transparent)');
    expect(block('.msui-shell-main')).toContain('flex: auto');
  });

  it('the main area keeps its box across a fold; the free rectangle’s insets follow on it', () => {
    const m = mount({ docking: 'over' });
    const main = m.main();
    const ground = main.parentElement;
    const at = (side: string) => main.style.getPropertyValue(`--msui-shell-free-${side}`);
    expect([at('top'), at('right'), at('bottom'), at('left')]).toEqual(['0px', '260px', '120px', '200px']);
    m.shell.fold('left');
    flush();
    expect(at('left')).toBe('28px');
    expect(m.main()).toBe(main);
    expect(main.parentElement).toBe(ground);
    m.shell.unfold('left');
    flush();
    expect(at('left')).toBe('200px');
  });

  it('right to left, its insets are on the sides the docked columns lie', async () => {
    const observer = stubResizeObserver();
    const m = mount({ docking: 'over' });
    shellRoot(m).dir = 'rtl';
    observer.resize(m.main(), { width: 1000, height: 600 });
    flush();
    const at = (side: string) => m.main().style.getPropertyValue(`--msui-shell-free-${side}`);
    expect([at('top'), at('right'), at('bottom'), at('left')]).toEqual(['0px', '200px', '120px', '260px']);
    expect(m.shell.free.value).toEqual({ x: 260, y: 0, width: 540, height: 480 });
    // the page's direction changed, its size not
    shellRoot(m).dir = 'ltr';
    await Promise.resolve();
    expect(m.shell.free.value).toEqual({ x: 200, y: 0, width: 540, height: 480 });
  });

  it('the docked tree takes no pointer except its parts; the edge and the rail take it', () => {
    const m = mount({ docking: 'over' });
    const over = block('.msui-shell-shell[data-docking="over"] > .msui-shell-layout');
    const dock = over.slice(over.indexOf('& > .msui-shell-dock {'));
    expect(dock).toMatch(/^& > \.msui-shell-dock \{\s*pointer-events: none;/);
    expect(dock).toMatch(/& \.msui-shell-group, & \.msui-shell-splitter \{\s*pointer-events: auto;/);
    expect(block('.msui-shell-layers-card')).toContain('pointer-events: auto');
    const layout = '.msui-shell-shell[data-docking="over"] > .msui-shell-layout';
    expect(m.q(`${layout} > .msui-shell-dock`)).not.toBeNull();
    expect(m.qa(`${layout} > .msui-shell-dock .msui-shell-group`).length).toBeGreaterThanOrEqual(3);
    expect(m.q(`${layout} > .msui-shell-dock .msui-shell-splitter`)).not.toBeNull();
    // the slot passes the pointer through, the ground takes it
    expect(block('.msui-shell-mainSlot')).toContain('pointer-events: none');
    expect(block('.msui-shell-ground')).toContain('pointer-events: auto');
    // the rail beside the tree, raised over the ground (it is positioned, after the ground)
    expect(m.q(`${layout} > .msui-shell-rail-rail`)).not.toBeNull();
    expect(over).toMatch(/& > \.msui-shell-edge \{\s*position: relative;/);
    expect(block('.msui-shell-rail-rail')).toContain('position: relative');
  });

  it('the windows rise over the parts; the content’s own layers stay under them; the main area’s chrome in the free rectangle', () => {
    const m = mount({ docking: 'over' });
    const main = block('.msui-shell-shell[data-docking="over"] > .msui-shell-layout').slice(
      block('.msui-shell-shell[data-docking="over"] > .msui-shell-layout').indexOf('& > .msui-shell-ground'),
    );
    expect(main).toContain('container-type: normal');
    expect(main).toMatch(/& > \.msui-shell-region \{\s*z-index: 0;/);
    expect(main).toMatch(/& > \.msui-shell-over \{\s*inset: auto var\(--msui-shell-free-right, 0\)/);
    for (const over of ['.msui-shell-layers-page', '.msui-shell-windows-maximized'])
      expect(block(over)).toMatch(/inset: var\(--msui-shell-free-top\)/);
    const inMain = '.msui-shell-ground > .msui-shell-main';
    expect(m.q(`${inMain} > .msui-shell-region`)).not.toBeNull();
    expect(m.q(`${inMain} > .msui-shell-windows-layer`)).not.toBeNull();
    expect(block('.msui-shell-windows-layer')).toContain('z-index: 3');
  });

  it('the region’s panes lie in the free rectangle: a split pane never under a column or the rail', () => {
    const m = mount({ docking: 'over' });
    m.shell.split('outline', 'right', 'content', 160);
    flush();
    const region = m.q('.msui-shell-ground > .msui-shell-main > .msui-shell-region')!;
    // the content on a ground filling the main area; the tree over it, inset by the free rectangle
    const ground = region.querySelector(':scope > .msui-shell-regionGround')!;
    const tree = region.querySelector(':scope > .msui-shell-regionTree')!;
    expect(ground.querySelector('[data-app-main]')).not.toBeNull();
    expect(tree.querySelector('[data-app-main]')).toBeNull();
    expect(block('.msui-shell-regionGround')).toMatch(/position: absolute;\s*inset: 0;/);
    expect(block('.msui-shell-regionTree')).toMatch(
      /inset: max\(0px, var\(--msui-shell-free-top, 0px\) - var\(--msui-shell-push-top, 0px\)\)/,
    );
    expect(block('.msui-shell-regionTree')).toMatch(/pointer-events: none;/);
    expect(block('.msui-shell-regionTree')).toMatch(
      /& \.msui-shell-group, & \.msui-shell-splitter \{\s*pointer-events: auto;/,
    );
    // the pane in the tree, beside the content's slot (its share: contentRect)
    const pane = tree.querySelector('[data-pane]:not([data-pane="content"])')!;
    expect(pane.querySelector('[data-msui-view="outline"]')).not.toBeNull();
    const slot = tree.querySelector('[data-pane="content"] > [data-msui-content-slot]')!;
    expect(slot.childElementCount).toBe(0);
    const free = m.shell.free.value;
    expect(m.shell.contentRect.value).toEqual({ ...free, width: free.width - 160 });
    // a press on the content makes it the active pane, as its leaf did
    m.shell.setActivePane('outline');
    m.q('[data-app-main]')!.dispatchEvent(new PointerEvent('pointerdown', { bubbles: true }));
    expect(m.shell.activePane.value).toBe('content');
  });

  it('a maximized pane fills the free rectangle, its header never under the left column; the content away', () => {
    const m = mount({ docking: 'over' });
    m.shell.split('outline', 'right', 'content', 160);
    flush();
    m.shell.maximize('outline');
    flush();
    const ground = m.q('.msui-shell-regionGround')!;
    expect(ground.hasAttribute('hidden')).toBe(true);
    const tree = m.q('.msui-shell-regionTree')!;
    const header = tree.querySelector('[data-msui-view="outline"]')!;
    expect(header.closest('[hidden]')).toBeNull();
    expect(m.main().style.getPropertyValue('--msui-shell-free-left')).toBe('200px');
    m.shell.maximize(undefined);
    flush();
    expect(ground.hasAttribute('hidden')).toBe(false);
  });

  it('compact draws the main area as before (nothing docked over it)', () => {
    const m = mount({ docking: 'over', mode: 'compact' });
    expect(m.q('.msui-shell-ground')).toBeNull();
    expect(m.shell.freeInsets.value).toEqual({ top: 0, right: 0, bottom: 0, left: 0 });
  });
});
