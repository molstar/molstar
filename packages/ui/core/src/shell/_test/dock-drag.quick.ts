/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The quick allocation tier (`test:perf`) of the drag (shell §3.10, docking Consequences: performance): a drag's frame,
// the hit test over the zones made at its start and the overlay's writes (the ghost's transform; the guides, the preview
// and the pill when the target changes), allocates nothing warm. The pointer crosses groups, guides, strips, edges and
// the content, a window at the pointer included. The overlay's elements are stand-ins (a DOM's style writes are the
// browser's, not this code's).

import { quickCase } from '@molstar/test-harness/quick';
import { expect, it } from 'vitest';
import { DockOverlay, type DockOverlayParts, DockWindowMove } from '../dock-overlay.js';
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

it('frame', ({ task }) => {
  const shell = new ShellModel({ parts: standardParts(), moves: 'all' });
  const view = (id: string, extra: Partial<ShellViewDef> = {}): ShellViewDef => ({
    id,
    title: id,
    icon: 'file',
    render: { mount: () => () => {} } as unknown as ShellViewDef['render'],
    ...extra,
  });
  shell.registerViews([
    view('files', { home: 'left' }),
    view('properties', { home: 'left' }),
    view('notes'),
    view('outline'),
  ]);
  const l = shell.layout.value;
  const left = findView(l, 'files')!.group.id;
  const boxes: DockBoxes = {
    shell: R(0, 0, 1000, 600),
    main: R(240, 0, 380, 600),
    content: R(240, 0, 380, 600),
    groups: [
      {
        id: left,
        box: R(0, 0, 240, 600),
        strip: { box: R(0, 0, 240, 32), tabs: [R(0, 0, 90, 32), R(90, 0, 90, 32)], refs: ['files', 'properties'] },
      },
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
  // A walk over the shell: groups, their guides and edges, the strip, the edge bands, the content's band guides, outside.
  const step = (i: number) => overlay.frame((i * 37) % 1020, (i * 53) % 620);
  // The walk crosses every kind of target (checked once, outside the measure).
  const seen = new Set<string>();
  for (let i = 0; i < 2000; i++) {
    const k = step(i);
    seen.add(k === zones.length ? 'float' : k < 0 ? 'none' : zones[k].target.kind);
  }
  expect([...seen].sort()).toEqual(['band', 'edge', 'float', 'region', 'split', 'tab']);
  quickCase(task, 'dock drag: frame', step);
  expect(writes).toBeGreaterThan(0);
});

it('window frame', ({ task }) => {
  // A window dragged by its header: one transform a frame (`DockWindowMove`), the layout untouched until the drop.
  const move = new DockWindowMove();
  const w = el();
  move.begin(w, R(40, 40, 360, 320), 40, 10, R(240, 0, 380, 600), { width: 380, height: 600 });
  const step = (i: number) => move.frame(240 + ((i * 37) % 600) - 300, (i * 53) % 620);
  quickCase(task, 'dock drag: window frame', step);
  move.end();
  expect(writes).toBeGreaterThan(0);
});
