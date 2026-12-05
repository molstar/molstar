/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The quick allocation tier (`test:perf`) of the free rectangle (shell §2.1, Docking): a drag's frame over a shell in
// `over` (the hit test and the overlay's writes, as `dock-drag.quick.ts`), the free rectangle and its insets read each
// frame, allocates nothing warm; the drag writes no layout, so the free rectangle stays the same object.

import { quickCase } from '@molstar/test-harness/quick';
import { expect, it } from 'vitest';
import { DockOverlay, type DockOverlayParts } from '../dock-overlay.js';
import { type DockBoxes, dockTargets } from '../dock-targets.js';
import { findView, type Rect, railGroup } from '../layout.js';
import { ShellModel, type ShellViewDef } from '../shell-model.js';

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
  const shell = new ShellModel({ moves: 'all', docking: 'over' });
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
