/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { vi } from 'vitest';
import { flush } from '../../dom/index.js';
import { findGroup, homeOf, inRegion, type Rect, railGroup, type ShellLayout } from '../layout.js';
import type { ShellOptions, ShellViewDef } from '../shell-model.js';
import { type Mounted, mountShell, probeView } from './fixture.js';

// A fixed geometry for the docked shell's tests (jsdom lays nothing out): a shell
// 1000 × 600; the left group 0–240 (its tabs a row on top, 90 px each); the main area 240–620; the rail's group
// 620–960; the rail 960–1000 (its buttons 32 px apart from 8). A pane of the region 500–620; a window at its rect.

export const R = (x: number, y: number, width: number, height: number): Rect => ({ x, y, width, height });
export const Shell = R(0, 0, 1000, 600);
export const Main = R(240, 0, 380, 600);
const Zero = R(0, 0, 0, 0);

function groupBox(l: ShellLayout, id: string): Rect {
  const w = l.windows.find((v) => v.group.id === id);
  if (w) return R(Main.x + w.rect.x, Main.y + w.rect.y, w.rect.width, w.rect.height);
  // A lower group in the right column: under the rail's group, folded to its 32 px header.
  if (railGroup(l)?.id !== id && homeOf(l, id) === 'right')
    return findGroup(l, id)?.group.fold ? R(620, 568, 340, 32) : R(620, 300, 340, 300);
  if (railGroup(l)?.id === id) {
    const lower = l.root.kind === 'split' ? l.root.children.at(-1) : undefined;
    const below = lower?.kind === 'split' ? lower.children.at(-1) : undefined;
    if (below?.kind !== 'group') return R(620, 0, 340, 600);
    return below.fold ? R(620, 0, 340, 568) : R(620, 0, 340, 300);
  }
  if (inRegion(l, id)) return R(500, 0, 120, 600);
  if (id === 'bottom') return R(240, 400, 380, 200);
  return R(0, 0, 240, 600);
}

export function geometry(m: () => Mounted) {
  return function (this: Element): DOMRect {
    const l = m().shell.layout.value;
    const r = ((): Rect => {
      const el = this;
      if (el.matches('[data-msui-shell]')) return Shell;
      // The overlay, hidden until a drag starts: no box of its own (it is drawn relative to the shell's).
      if (el.matches('[data-msui-dock]')) return Zero;
      // A folded part's group is not drawn (its edge, its button or the rail shows instead).
      if (el.closest('[data-shown="false"]')) return Zero;
      // The left edge strip; the folded bottom's button in the rail's foot.
      if (el.matches('[data-edge="left"], [data-edge-group]')) return R(0, 0, 32, 600);
      if (el.matches('[data-bottom-fold]')) return R(960, 560, 40, 32);
      if (el.matches('[data-msui-shell-main], [data-pane="content"]')) return Main;
      if (el.matches('nav')) return R(960, 0, 40, 600);
      if (el.matches('[data-rail-button]')) {
        const i = [...el.closest('nav')!.querySelectorAll('[data-rail-button]')].indexOf(el);
        return R(960, 8 + 32 * i, 40, 32);
      }
      if (el.matches('[data-node]')) {
        const id = el.getAttribute('data-node')!;
        return l.windows.some((w) => w.group.id === id) ||
          id.startsWith('g') ||
          ['left', 'right', 'bottom'].includes(id)
          ? groupBox(l, id)
          : Zero;
      }
      const group = el.closest('[data-group], [data-window]');
      const gid = group?.getAttribute('data-group') ?? group?.getAttribute('data-window');
      if (!gid) return Zero;
      const box = groupBox(l, gid);
      if (el.matches('[role="tablist"]')) return R(box.x, box.y, box.width, 32);
      if (el.matches('[role="tab"]')) {
        const i = [...el.parentElement!.querySelectorAll('[role="tab"]')].indexOf(el);
        return R(box.x + 90 * i, box.y, 90, 32);
      }
      return box;
    })();
    return {
      left: r.x,
      top: r.y,
      width: r.width,
      height: r.height,
      right: r.x + r.width,
      bottom: r.y + r.height,
    } as DOMRect;
  };
}

/** Files and Properties at the left, Notes and Outline in the rail's group; every view moves unless said. */
export function mountDocked(
  options: ShellOptions = { moves: 'all' },
  extra: Record<string, Partial<ShellViewDef>> = {},
  more: ReturnType<typeof probeView>[] = [],
): Mounted {
  const m = mountShell(
    [
      probeView('files', { home: 'left', ...extra.files }),
      probeView('properties', { home: 'left', ...extra.properties }),
      probeView('notes', extra.notes),
      probeView('outline', extra.outline),
      ...more,
    ],
    options,
  );
  vi.spyOn(Element.prototype, 'getBoundingClientRect').mockImplementation(geometry(() => m));
  m.shell.show('files');
  m.shell.show('notes');
  flush();
  return m;
}
