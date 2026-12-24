/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The quick allocation tier (`test:perf`) of the free rectangle (shell §2.1, Docking). A drag's frame over a shell in
// `over` (the hit test and the overlay's writes, as `dock-drag.quick.ts`), the free rectangle read each frame: 0 B warm,
// the free rectangle the same object (the drag writes no layout). A splitter's frame, which writes the layout: the free
// rectangle follows the edge it moves, its share the two new values only (its insets and its rectangle, about 110 B
// over the layout write's own bytes, measured beside it: `(layout only)`); reading the tree makes nothing. The same
// frame with a band open: the same bytes whether its ref is a view's id or an instance's (`id#key`), which the band
// cap and a group giving way read on every write.

import { quickCase } from '@molstar/test-harness/quick';
import { expect, it } from 'vitest';
import { DockOverlay, type DockOverlayParts } from '../dock-overlay.js';
import { type DockBoxes, dockTargets } from '../dock-targets.js';
import { findView, type Rect, railGroup } from '../layout.js';
import { ShellModel, type ShellViewDef } from '../shell-model.js';
import { standardParts } from '../standard-parts.js';

const R = (x: number, y: number, width: number, height: number): Rect => ({ x, y, width, height });

/** Writes, counted (so nothing is optimized away). */
let writes = 0;
const style = () => ({
  set left(_: string) {
    writes++;
  },
  set top(_: string) {
    writes++;
  },
  set width(_: string) {
    writes++;
  },
  set height(_: string) {
    writes++;
  },
  set transition(_: string) {
    writes++;
  },
  setProperty: () => {
    writes++;
  },
  removeProperty: () => {
    writes++;
  },
});
const el = (): HTMLElement =>
  ({
    hidden: true,
    className: '',
    innerHTML: '',
    title: '',
    textContent: '',
    offsetWidth: 0,
    style: style(),
    setAttribute: () => {
      writes++;
    },
    removeAttribute: () => {
      writes++;
    },
    replaceChildren: () => {},
    ownerDocument: { createElement: () => el() },
  }) as unknown as HTMLElement;

it('frame in over', ({ task }) => {
  const shell = new ShellModel({ parts: standardParts(), moves: 'all', docking: 'over' });
  shell.setArea(1000, 600);
  const view = (id: string, extra: Partial<ShellViewDef> = {}): ShellViewDef => ({
    id,
    title: id,
    icon: 'file',
    render: { mount: () => () => {} } as unknown as ShellViewDef['render'],
    ...extra,
  });
  shell.registerViews([
    view('files', { home: 'left' }),
    view('notes'),
    view('outline'),
    view('log', { home: 'bottom' }),
  ]);
  shell.show('notes');
  const l = shell.layout.value;
  const left = findView(l, 'files')!.group.id;
  const free = shell.free.value;
  expect(free.x).toBeGreaterThan(0);
  // the shell's box is the main area in `over`; the parts over its margins
  const boxes: DockBoxes = {
    shell: R(0, 0, 1000, 600),
    main: R(0, 0, 1000, 600),
    content: R(0, 0, 1000, 600),
    groups: [
      { id: left, box: R(0, 0, 340, 600) },
      { id: railGroup(l)!.id, box: R(620, 0, 340, 600) },
    ],
    rail: { box: R(960, 0, 40, 600), tabs: [R(960, 8, 40, 32), R(960, 40, 40, 32)], refs: ['notes', 'outline'] },
  };
  const zones = dockTargets(l, { kind: 'view', ref: 'outline' }, boxes, { title: (r) => r });
  const parts: DockOverlayParts = { root: el(), marks: el(), preview: el(), pill: el(), ghost: el() };
  const overlay = new DockOverlay(parts);
  overlay.begin({
    zones,
    origin: { x: 0, y: 0 },
    outlines: boxes.groups.map((g) => g.box),
    main: boxes.main,
    windowSize: { width: 360, height: 320 },
    windowLabel: 'Window',
    floatOutside: true,
  });
  let read = 0;
  const step = (i: number) => {
    const k = overlay.frame((i * 37) % 1020, (i * 53) % 620);
    const f = shell.free.value;
    read += f.x + shell.freeInsets.value.right;
    return k;
  };
  quickCase(task, 'free: drag frame in over', step);
  expect(shell.free.value).toBe(free);
  expect(read).toBeGreaterThan(0);
  expect(writes).toBeGreaterThan(0);
});

/** A shell in `over`, its left column open: what a splitter drag resizes. */
function overShell(readFree: boolean, band?: 'plain' | 'instance') {
  const shell = new ShellModel({ parts: standardParts(), docking: 'over', sizes: { left: 240 } });
  shell.setArea(1000, 600);
  const render = { mount: () => () => {} } as unknown as ShellViewDef['render'];
  shell.registerViews([{ id: 'files', title: 'files', icon: 'file', home: 'left', render }]);
  if (band) {
    shell.registerViews([
      { id: 'track', title: 'track', icon: 'file', home: 'band', region: { size: 40 }, render },
      { id: 'plot', title: 'plot', icon: 'file', home: 'band', instances: 'many', region: { size: 40 }, render },
    ]);
    if (band === 'plain') shell.show('track');
    else shell.show('plot', { key: 'a' });
    expect(shell.bands.of(band === 'plain' ? 'track' : 'plot#a')?.folded).toBeFalsy();
  }
  const left = findView(shell.layout.value, 'files')!.group.id;
  // a reader of the free rectangle (an app's camera): it follows every change
  let seen = 0;
  if (readFree) shell.free.subscribe((f) => (seen += f.x));
  return { shell, left, seen: () => seen };
}

it('splitter frame in over', ({ task }) => {
  // A splitter drag writes the layout every frame (the frame lane's write): the free rectangle follows the edge it
  // moves, its other edges unchanged. Measured with and without a reader of `free`: the difference is its share.
  const bare = overShell(false);
  const step0 = (i: number) => bare.shell.resize(bare.left, 240 + (i % 64));
  quickCase(task, 'free: splitter frame in over (layout only)', step0);
  const { shell, left, seen } = overShell(true);
  const at = shell.free.value;
  const step = (i: number) => shell.resize(left, 240 + (i % 64));
  quickCase(task, 'free: splitter frame in over', step);
  const f = shell.free.value;
  expect(f.y).toBe(at.y);
  expect(f.height).toBe(at.height);
  expect(f.x + f.width).toBe(at.x + at.width);
  expect(seen()).toBeGreaterThan(0);
});

it('splitter frame in over, a band', ({ task }) => {
  // The band cap and a group giving way read the open bands' views on every layout write (shell §2.1, A cap per edge):
  // an instance's ref (`id#key`) read without a copy of its id, so its frame costs what a view's band's does.
  const bytes = (['plain', 'instance'] as const).map((band) => {
    const { shell, left } = overShell(false, band);
    const step = (i: number) => shell.resize(left, 240 + (i % 64));
    const name = band === 'plain' ? 'a band' : 'an instance band';
    return quickCase(task, `free: splitter frame in over, ${name} (layout only)`, step).r.bytesPerStep;
  });
  // 0 B over the view's band (the shared tier's 4 B a step of noise)
  expect(Math.abs(bytes[1] - bytes[0])).toBeLessThanOrEqual(4);
});

it('a write that moves no pane, the panes’ rectangles read', ({ task }) => {
  // A window dragged over a region of three panes (a layout write a frame): `paneRects` followed costs nothing over the
  // same frame without a reader, its map the same object (shell §2.1, The panes' rectangles).
  const measured = [false, true].map((read) => {
    const shell = new ShellModel({ parts: standardParts(), moves: 'all' });
    shell.setArea(1000, 600);
    const render = { mount: () => () => {} } as unknown as ShellViewDef['render'];
    shell.registerViews(['plot', 'table', 'notes'].map((id) => ({ id, title: id, icon: 'file', render })));
    shell.split('plot', 'right', 'content', 300);
    shell.split('table', 'bottom', 'plot', 200);
    shell.float('notes');
    let told = 0;
    if (read) shell.paneRects.subscribe(() => told++);
    const before = shell.paneRects.value;
    const window = findView(shell.layout.value, 'notes')!.group.id;
    const rects = Array.from({ length: 64 }, (_, i) => R(i, i, 300, 200));
    const step = (i: number) => shell.setWindowRect(window, rects[i % 64]);
    const name = read ? 'paneRects read' : 'layout only';
    const { bytesPerStep } = quickCase(task, `panes: window frame over three panes (${name})`, step).r;
    expect(shell.paneRects.value).toBe(before);
    expect(told).toBe(read ? 1 : 0);
    return bytesPerStep;
  });
  expect(Math.abs(measured[1] - measured[0])).toBeLessThanOrEqual(4);
});
