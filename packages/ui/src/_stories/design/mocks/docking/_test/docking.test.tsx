/** @jsxImportSource @molstar/ui/dom */
// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it, vi } from 'vitest';
import { flush, render } from '../../../../../dom/index.js';
import { findView, inRegion, type Rect, railGroup, type ShellLayout } from '../../../../../shell/layout.js';
import type { ShellModel } from '../../../../../shell/shell-model.js';
import type { DockingMock } from '../docking.js';
import { DockingShell, type DockingShellProps } from '../stand-in.js';

// The docking mock's headless twin: each gesture driven once with the browser's event order (pointerdown, moves past
// the slop, pointerup, the click), over a fixed geometry (jsdom lays nothing out), so the mock keeps working until it is
// deleted.

// The geometry: a shell 1000 × 600; the left group 0–240 (its tabs a row on top); the main area 240–620; the rail's
// group 620–960; the rail 960–1000 (its buttons 32 px apart from 8).
const R = (x: number, y: number, width: number, height: number): Rect => ({ x, y, width, height });
const Shell = R(0, 0, 1000, 600);
const Main = R(240, 0, 380, 600);

function geometry(shell: () => ShellModel) {
  return (el: Element): Rect => {
    const l = shell().layout.value;
    if (el.matches('[data-msui-shell]')) return Shell;
    if (el.matches('[data-msui-shell-main], [data-mock-content]')) return Main;
    if (el.matches('nav')) return R(960, 0, 40, 600);
    if (el.matches('[data-rail-button]')) {
      const i = [...el.closest('nav')!.querySelectorAll('[data-rail-button]')].indexOf(el);
      return R(960, 8 + 32 * i, 40, 32);
    }
    const group = el.closest('[data-group], [data-window]');
    const gid = group?.getAttribute('data-group') ?? group?.getAttribute('data-window');
    const box = gid ? groupBox(l, gid) : R(0, 0, 0, 0);
    if (el.matches('[role="tablist"]')) return R(box.x, box.y, box.width, 32);
    if (el.matches('[role="tab"]')) {
      const i = [...el.parentElement!.querySelectorAll('[role="tab"]')].indexOf(el);
      return R(box.x + 90 * i, box.y, 90, 32);
    }
    if (el.matches('[data-node]')) {
      const g = el.querySelector('[data-group]')?.getAttribute('data-group');
      return g ? groupBox(l, g) : R(0, 0, 0, 0);
    }
    return box;
  };
}

function groupBox(l: ShellLayout, id: string): Rect {
  const w = l.windows.find((v) => v.group.id === id);
  if (w) return R(Main.x + w.rect.x, Main.y + w.rect.y, w.rect.width, w.rect.height);
  if (railGroup(l)?.id === id) return R(620, 0, 340, 600);
  if (inRegion(l, id)) return R(500, 0, 120, 600);
  return R(0, 0, 240, 600);
}

interface Mounted {
  shell: ShellModel;
  mock: DockingMock;
  root: HTMLElement;
  dispose(): void;
}

let mounted: Mounted | undefined;
afterEach(() => {
  mounted?.dispose();
  mounted = undefined;
});

function mount(props: DockingShellProps = {}): Mounted {
  const container = document.createElement('div');
  container.className = 'msui-root';
  document.body.append(container);
  let shell!: ShellModel;
  let mock!: DockingMock;
  const dispose = render(
    () => (
      <DockingShell
        {...props}
        measure={geometry(() => shell)}
        ready={(m, s) => {
          mock = m;
          shell = s;
        }}
      />
    ),
    container,
  );
  flush();
  mounted = {
    shell,
    mock,
    root: container,
    dispose: () => {
      dispose();
      container.remove();
    },
  };
  return mounted;
}

/**
 * The guides' centres (draft L3: 32 px, a compass's 8 px apart, the edge guides 8 px in): the left group's compass
 * at 120 × 300, the rail group's at 790 × 300, the content's at 430 × 300.
 */
const Guide = {
  leftGroup: { left: [80, 300], centre: [120, 300], bottom: [120, 340] },
  railGroup: { right: [830, 300], centre: [790, 300], bottom: [790, 340] },
  content: { left: [390, 300], top: [430, 260], centre: [430, 300] },
  edge: { left: [24, 300], right: [936, 300], bottom: [500, 576] },
} satisfies Record<string, Record<string, [number, number]>>;

/** A window at the pointer's x: 24 px left of it, kept in the main area, in the main area's px. */
const atPointerX = (x: number, width: number) => Math.max(0, Math.min(Main.width - width, x - 24 - Main.x));

const atPointerY = (y: number, height: number) => Math.max(0, Math.min(Main.height - height, y - 12 - Main.y));

const leftId = (s: ShellModel) => findView(s.layout.value, 'files')!.group.id;

function pointer(type: string, x: number, y: number, pointerType = 'mouse'): PointerEvent {
  return new PointerEvent(type, {
    bubbles: true,
    cancelable: true,
    clientX: x,
    clientY: y,
    button: 0,
    pointerType,
    pointerId: 1,
  });
}

function tab(m: Mounted, title: string): HTMLElement {
  const t = [...m.root.querySelectorAll<HTMLElement>('[role="tab"]')].find((e) => e.textContent?.includes(title));
  if (!t) throw new Error(`no tab ${title}`);
  return t;
}

function railButton(m: Mounted, title: string): HTMLElement {
  return m.root.querySelector<HTMLElement>(`[data-rail-button][aria-label="${title}"]`)!;
}

/** Press at `from`, past the slop, to `to` (the layout checked unchanged on the way), then release and click. */
function drag(m: Mounted, el: HTMLElement, from: [number, number], to: [number, number], release = true): void {
  const before = m.shell.layout.value;
  el.dispatchEvent(pointer('pointerdown', ...from));
  el.dispatchEvent(pointer('pointermove', from[0] + 6, from[1] + 2));
  el.dispatchEvent(pointer('pointermove', ...to));
  flush();
  // Nothing in the layout moves before the drop.
  expect(m.shell.layout.value).toBe(before);
  if (!release) return;
  el.dispatchEvent(pointer('pointerup', ...to));
  el.dispatchEvent(new MouseEvent('click', { bubbles: true, cancelable: true }));
  flush();
}

/** A window's header drag: press, past the slop, then each point (the window moves live; no release). */
function windowDrag(el: HTMLElement, from: [number, number], to: readonly [number, number][]): void {
  el.dispatchEvent(pointer('pointerdown', ...from));
  el.dispatchEvent(pointer('pointermove', from[0] + 6, from[1] + 2));
  for (const p of to) el.dispatchEvent(pointer('pointermove', ...p));
  flush();
}

const overlay = (m: Mounted) => m.root.querySelector<HTMLElement>('[data-dock-overlay]')!;

describe('drag-tab', () => {
  it('onto the rail between two buttons: into its tabs at that place', () => {
    const m = mount();
    drag(m, tab(m, 'Files'), [40, 16], [980, 40]);
    expect(findView(m.shell.layout.value, 'files')?.group.views).toEqual(['notes', 'files', 'outline']);
  });

  it('onto a group’s centre: joins its tabs at the end', () => {
    const m = mount();
    drag(m, tab(m, 'Files'), [40, 16], [790, 300]);
    expect(findView(m.shell.layout.value, 'files')?.group.views).toEqual(['notes', 'outline', 'files']);
  });

  it('onto a group’s edge: a new group beside it; the cross and the preview show meanwhile', () => {
    const m = mount();
    drag(m, tab(m, 'Files'), [40, 16], [720, 530], false);
    expect(overlay(m).hidden).toBe(false);
    expect(overlay(m).getAttribute('data-zone')).toBe('split');
    // The rail group's compass (five) and the three edge guides; the label in the preview's pill.
    expect(overlay(m).querySelectorAll('[data-dock-guide]').length).toBe(9);
    expect(overlay(m).querySelector('[data-dock-label]')?.textContent).toBe('Split below Notes');
    expect(overlay(m).querySelector('[data-dock-preview]')?.getAttribute('style')).toContain(
      'top: 300px; width: 340px',
    );
    tab(m, 'Files').dispatchEvent(pointer('pointerup', 720, 530));
    flush();
    const g = findView(m.shell.layout.value, 'files')!.group;
    expect(g.views).toEqual(['files']);
    expect(g.id).not.toBe(railGroup(m.shell.layout.value)?.id);
    expect(overlay(m).hidden).toBe(true);
  });

  it('onto the shell’s bottom band: a group under the main area', () => {
    const m = mount();
    drag(m, tab(m, 'Files'), [40, 16], [430, 590]);
    const l = m.shell.layout.value;
    const g = findView(l, 'files')!.group;
    expect(g.views).toEqual(['files']);
    expect(inRegion(l, g.id)).toBe(false);
    expect(m.mock.undoCount.value).toBe(1);
  });

  it('onto the shell’s right band below the rail’s buttons: a group at the end of the right column', () => {
    const m = mount();
    drag(m, tab(m, 'Properties'), [130, 16], [990, 400]);
    const l = m.shell.layout.value;
    expect(findView(l, 'properties')!.group.views).toEqual(['properties']);
    expect(railGroup(l)?.views).toEqual(['notes', 'outline']);
  });

  it('bottom band wins over the group’s bottom edge', () => {
    const m = mount();
    // The left group's bottom edge zone is 520–600; the shell's bottom band 568–600 (32 px) wins within it.
    drag(m, railButton(m, 'Outline'), [980, 50], [100, 585], false);
    expect(overlay(m).getAttribute('data-zone')).toBe('edge');
    railButton(m, 'Outline').dispatchEvent(pointer('pointerup', 100, 585));
    flush();
    const l = m.shell.layout.value;
    const g = findView(l, 'outline')!.group;
    expect(g.views).toEqual(['outline']);
    expect(g.id).not.toBe(leftId(m.shell));
    // Under the main area: the main area's column holds it, not the left column.
    expect(findView(l, 'files')!.group.views).toEqual(['files', 'properties']);
  });

  it('just above the bottom band, the group’s bottom edge splits it', () => {
    const m = mount();
    drag(m, railButton(m, 'Outline'), [980, 50], [100, 550], false);
    expect(overlay(m).getAttribute('data-zone')).toBe('split');
    expect(overlay(m).getAttribute('aria-label')).toMatch(/Files/);
  });

  it('beside the content: into the main area’s region', () => {
    const m = mount();
    drag(m, tab(m, 'Files'), [40, 16], [250, 300]);
    const l = m.shell.layout.value;
    expect(inRegion(l, findView(l, 'files')!.group.id)).toBe(true);
  });

  it('content centre floats a window', () => {
    const m = mount();
    drag(m, railButton(m, 'Outline'), [980, 50], [430, 300], false);
    expect(overlay(m).getAttribute('data-zone')).toBe('float');
    expect(overlay(m).getAttribute('aria-label')).toBe('Window');
    railButton(m, 'Outline').dispatchEvent(pointer('pointerup', 430, 300));
    flush();
    const l = m.shell.layout.value;
    const place = findView(l, 'outline')!;
    expect(place.window).toBeDefined();
    expect(l.hidden).not.toContain('outline');
    // At the pointer (24 px left of it, 12 above), kept in the main area, in its px.
    expect(place.window!.rect.x).toBe(atPointerX(430, place.window!.rect.width));
    expect(place.window!.rect.y).toBe(atPointerY(300, place.window!.rect.height));
    // ... and docks back by its header, onto a group's guide (the left group's compass: its split below).
    const id = place.window!.group.id;
    const head = m.root.querySelector<HTMLElement>(`[data-window="${id}"] header`)!;
    const r = place.window!.rect;
    windowDrag(head, [Main.x + r.x + 40, r.y + 10], [Guide.leftGroup.bottom]);
    expect(overlay(m).getAttribute('aria-label')).toBe('Split below Files');
    head.dispatchEvent(pointer('pointerup', ...Guide.leftGroup.bottom));
    flush();
    const back = findView(m.shell.layout.value, 'outline')!;
    expect(back.window).toBeUndefined();
    expect(back.group.views).toEqual(['outline']);
    expect(findView(m.shell.layout.value, 'files')!.group.views).toEqual(['files', 'properties']);
  });

  it('a window dragged by its header moves with the pointer, over groups and edges, without docking', () => {
    const m = mount();
    drag(m, tab(m, 'Files'), [40, 16], [1100, 300]);
    const w = findView(m.shell.layout.value, 'files')!.window!;
    const head = m.root.querySelector<HTMLElement>(`[data-window="${w.group.id}"] header`)!;
    const from: [number, number] = [Main.x + w.rect.x + 40, w.rect.y + 10];
    // Across the rail's group's area (not its guides) and the bottom band: the window follows, nothing is a target.
    windowDrag(head, from, [
      [700, 150],
      [430, 590],
      [430, 200],
    ]);
    const during = findView(m.shell.layout.value, 'files')!.window!;
    expect(during.group.id).toBe(w.group.id);
    // The press's offset kept (40 in, 10 down), in the main area's px.
    expect(during.rect.x).toBe(430 - 40 - Main.x);
    expect(during.rect.y).toBe(200 - 10);
    expect(overlay(m).getAttribute('data-zone')).toBe('none');
    head.dispatchEvent(pointer('pointerup', 430, 200));
    flush();
    expect(findView(m.shell.layout.value, 'files')!.window!.rect.x).toBe(430 - 40 - Main.x);
    expect(m.root.querySelector('[data-mock-status]')?.textContent).toBe('Moved the Files window');
    // One undo step puts it back where it was.
    m.mock.undo();
    flush();
    expect(findView(m.shell.layout.value, 'files')!.window!.rect).toEqual(w.rect);
  });

  it('a window’s drag cancelled by Escape: back where it was', () => {
    const m = mount();
    drag(m, tab(m, 'Files'), [40, 16], [1100, 300]);
    const w = findView(m.shell.layout.value, 'files')!.window!;
    const head = m.root.querySelector<HTMLElement>(`[data-window="${w.group.id}"] header`)!;
    windowDrag(head, [Main.x + w.rect.x + 40, w.rect.y + 10], [[430, 200]]);
    window.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true }));
    flush();
    expect(findView(m.shell.layout.value, 'files')!.window!.rect).toEqual(w.rect);
    expect(m.mock.undoCount.value).toBe(1);
  });

  it('outside the shell: a window at the pointer', () => {
    const m = mount();
    drag(m, tab(m, 'Files'), [40, 16], [1100, 300]);
    const place = findView(m.shell.layout.value, 'files')!;
    expect(place.window).toBeDefined();
  });

  it('Escape mid-drag cancels: nothing moved, the overlay gone, the tab’s click swallowed only after a drop', () => {
    const m = mount();
    const before = m.shell.layout.value;
    drag(m, tab(m, 'Files'), [40, 16], [790, 300], false);
    window.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true, cancelable: true }));
    tab(m, 'Files').dispatchEvent(pointer('pointerup', 790, 300));
    flush();
    expect(m.shell.layout.value).toBe(before);
    expect(overlay(m).hidden).toBe(true);
    expect(m.mock.undoCount.value).toBe(0);
  });

  it('a press that moves less than 4 px is a click (no drag)', () => {
    const m = mount();
    const before = m.shell.layout.value;
    const t = tab(m, 'Properties');
    t.dispatchEvent(pointer('pointerdown', 130, 16));
    t.dispatchEvent(pointer('pointermove', 132, 17));
    t.dispatchEvent(pointer('pointerup', 132, 17));
    flush();
    expect(overlay(m).hidden).toBe(true);
    expect(m.shell.layout.value.root).toBe(before.root);
  });
});

function header(m: Mounted, groupId: string): HTMLElement {
  return m.root.querySelector<HTMLElement>(`[data-group="${groupId}"] header`)!;
}

describe('drag-group', () => {
  it('by its header’s empty part onto a group’s centre: every view moves, the open one kept', () => {
    const m = mount();
    m.shell.show('properties');
    flush();
    const from = leftId(m.shell);
    drag(m, header(m, from), [200, 16], [790, 300]);
    const l = m.shell.layout.value;
    const g = findView(l, 'files')!.group;
    expect(g.views).toEqual(['notes', 'outline', 'files', 'properties']);
    expect(g.active).toBe('properties');
    expect(findView(l, 'properties')!.group.id).toBe(g.id);
  });

  it('outside the shell: one window holding the group', () => {
    const m = mount();
    drag(m, header(m, leftId(m.shell)), [200, 16], [1100, 300]);
    const place = findView(m.shell.layout.value, 'files')!;
    expect(place.window).toBeDefined();
    expect(place.group.views).toEqual(['files', 'properties']);
    expect(place.group.active).toBe('files');
  });

  it('a press on a header’s button is the button’s (no drag)', () => {
    const m = mount();
    const before = m.shell.layout.value;
    const button = header(m, leftId(m.shell)).querySelector<HTMLElement>('button:not([role="tab"])')!;
    button.dispatchEvent(pointer('pointerdown', 230, 16));
    button.dispatchEvent(pointer('pointermove', 400, 300));
    flush();
    expect(overlay(m).hidden).toBe(true);
    button.dispatchEvent(pointer('pointerup', 400, 300));
    expect(m.shell.layout.value).toBe(before);
  });
});

describe('guides', () => {
  it('from the drag’s start: an outline on every group, the content and the rail; the edge guides, the rail’s slot', () => {
    const m = mount();
    drag(m, tab(m, 'Files'), [40, 16], [1100, 300], false);
    // The left group, the rail's group, the content, the rail.
    expect(overlay(m).querySelectorAll('[data-dock-outline]').length).toBe(4);
    const guides = [...overlay(m).querySelectorAll('[data-dock-guide]')].map((g) => g.getAttribute('data-pictogram'));
    expect(guides).toEqual(['rail', 'edge-left', 'edge-right', 'edge-bottom']);
    // Each guide a pictogram (a frame with the landing part filled).
    expect(overlay(m).querySelector('[data-dock-guide] svg rect')).not.toBeNull();
  });

  it('a split guide: a new group beside the group, its guide lit', () => {
    const m = mount();
    drag(m, tab(m, 'Files'), [40, 16], Guide.railGroup.bottom, false);
    expect(overlay(m).getAttribute('aria-label')).toBe('Split below Notes');
    expect(overlay(m).querySelector('[data-dock-guide][data-on]')?.getAttribute('data-pictogram')).toBe('bottom');
    tab(m, 'Files').dispatchEvent(pointer('pointerup', ...Guide.railGroup.bottom));
    flush();
    const g = findView(m.shell.layout.value, 'files')!.group;
    expect(g.views).toEqual(['files']);
  });

  it('the join guide: into the group’s tabs', () => {
    const m = mount();
    drag(m, tab(m, 'Files'), [40, 16], Guide.railGroup.centre);
    expect(findView(m.shell.layout.value, 'files')?.group.views).toEqual(['notes', 'outline', 'files']);
  });

  it('an edge guide: a new group at the bottom', () => {
    const m = mount();
    drag(m, railButton(m, 'Outline'), [980, 50], Guide.edge.bottom, false);
    expect(overlay(m).getAttribute('aria-label')).toBe('New group at the bottom');
    expect(overlay(m).getAttribute('data-zone')).toBe('edge');
    railButton(m, 'Outline').dispatchEvent(pointer('pointerup', ...Guide.edge.bottom));
    flush();
    expect(findView(m.shell.layout.value, 'outline')!.group.views).toEqual(['outline']);
  });

  it('the left edge guide, inside the left group: a new group in the left column, not a split of it', () => {
    const m = mount();
    drag(m, railButton(m, 'Outline'), [980, 50], Guide.edge.left, false);
    expect(overlay(m).getAttribute('aria-label')).toBe('New group at the left');
  });

  it('the content’s guides: beside it (the region), and Window', () => {
    const m = mount();
    drag(m, tab(m, 'Files'), [40, 16], Guide.content.top, false);
    expect(overlay(m).getAttribute('aria-label')).toBe('Split above the content');
    tab(m, 'Files').dispatchEvent(pointer('pointerup', ...Guide.content.top));
    flush();
    const l = m.shell.layout.value;
    expect(inRegion(l, findView(l, 'files')!.group.id)).toBe(true);
    // Properties now alone in its group: dragged by its header.
    drag(
      m,
      m.root.querySelector<HTMLElement>('[data-msui-view="properties"] > header')!,
      [130, 16],
      Guide.content.centre,
    );
    expect(findView(m.shell.layout.value, 'properties')!.window).toBeDefined();
  });

  it('a refused guide gives no preview: greyed, no-drop, a drop there moves nothing', () => {
    const m = mount({ outOfRegion: ['properties'] });
    const before = m.shell.layout.value;
    drag(m, tab(m, 'Properties'), [130, 16], Guide.content.left, false);
    expect(overlay(m).getAttribute('data-zone')).toBe('refused');
    expect(overlay(m).querySelector<HTMLElement>('[data-dock-preview]')!.hidden).toBe(true);
    expect(overlay(m).querySelector<HTMLElement>('[data-dock-label]')!.hidden).toBe(true);
    expect(m.root.querySelector('[data-docking-mock]')!.hasAttribute('data-dock-refused')).toBe(true);
    tab(m, 'Properties').dispatchEvent(pointer('pointerup', ...Guide.content.left));
    flush();
    expect(m.shell.layout.value).toBe(before);
    expect(m.mock.undoCount.value).toBe(0);
    expect(live(m)).toBe('Cannot move Properties there');
  });

  it('the rail’s slot under its last button: into the rail, at its end (its column folded too)', () => {
    const m = mount();
    // The slot: 8 px under the rail's last view button (Outline, 40–72; the tools' are not counted), centred in it.
    const slot: [number, number] = [980, 96];
    drag(m, tab(m, 'Files'), [40, 16], slot, false);
    expect(overlay(m).getAttribute('aria-label')).toBe('Into the rail, at the end');
    expect(overlay(m).querySelector('[data-dock-guide][data-on]')?.getAttribute('data-pictogram')).toBe('rail');
    tab(m, 'Files').dispatchEvent(pointer('pointerup', ...slot));
    flush();
    expect(findView(m.shell.layout.value, 'files')?.group.views).toEqual(['notes', 'outline', 'files']);
    // Folded, the slot still takes a view.
    m.shell.collapse(railGroup(m.shell.layout.value)!.id);
    flush();
    // Properties alone in the left group now: its header (its title, no tabs) drags it.
    const header = m.root.querySelector<HTMLElement>('[data-msui-view="properties"] > header')!;
    drag(m, header, [120, 10], slot);
    expect(findView(m.shell.layout.value, 'properties')?.group.id).toBe(railGroup(m.shell.layout.value)?.id);
  });

  it('the rail’s strip names the rail: “Into the rail, before Outline”', () => {
    const m = mount();
    drag(m, tab(m, 'Files'), [40, 16], [980, 40], false);
    expect(overlay(m).getAttribute('aria-label')).toBe('Into the rail, before Outline');
  });

  it('its own group’s join is refused (no change), its compass still shown', () => {
    const m = mount();
    drag(m, tab(m, 'Files'), [40, 16], Guide.leftGroup.centre, false);
    expect(overlay(m).getAttribute('data-zone')).toBe('refused');
    expect(overlay(m).querySelectorAll('[data-dock-guide]').length).toBe(9);
  });
});

describe('region', () => {
  // Over the content's left, right, top and bottom edges (the content 240–620 × 0–600).
  const at: Record<string, [number, number]> = {
    left: [250, 300],
    right: [610, 300],
    top: [430, 10],
    bottom: [430, 560],
  };
  for (const side of ['left', 'right', 'top', 'bottom'] as const) {
    it(`beside the content, on its ${side}: a pane of the region`, () => {
      const m = mount();
      drag(m, tab(m, 'Files'), [40, 16], at[side], false);
      expect(overlay(m).getAttribute('data-zone')).toBe('region');
      tab(m, 'Files').dispatchEvent(pointer('pointerup', ...at[side]));
      flush();
      const l = m.shell.layout.value;
      expect(inRegion(l, findView(l, 'files')!.group.id)).toBe(true);
    });
  }

  it('a view kept out of the region is offered no region zone: only the content’s Window', () => {
    const m = mount({ outOfRegion: ['properties'] });
    drag(m, tab(m, 'Properties'), [130, 16], [250, 300], false);
    expect(overlay(m).getAttribute('data-zone')).toBe('float');
    // The content's compass: its four splits greyed (refused), Window offered.
    expect(overlay(m).querySelectorAll('[data-dock-guide][data-refused]').length).toBe(4);
    expect(overlay(m).querySelector('[data-dock-guide][data-on]')?.getAttribute('data-pictogram')).toBe('window');
    tab(m, 'Properties').dispatchEvent(pointer('pointermove', 430, 300));
    expect(overlay(m).getAttribute('data-zone')).toBe('float');
    tab(m, 'Properties').dispatchEvent(pointer('pointerup', 430, 300));
    flush();
    const place = findView(m.shell.layout.value, 'properties')!;
    expect(place.window).toBeDefined();
  });
});

/** ✕ on a view's header (the shell's button: its name is `Close <title>`). */
function closeButton(m: Mounted, ref: string): HTMLElement {
  const title = m.shell.view(ref)!.title;
  const b = m.root.querySelector<HTMLElement>(`[data-msui-view="${ref}"] > header button[aria-label="Close ${title}"]`);
  if (!b) throw new Error(`no ✕ on ${ref}`);
  return b;
}

/** The story's toolbar row: Put back <title>. */
function putBackButton(m: Mounted, title: string): HTMLElement {
  const row = m.root.querySelector<HTMLElement>('[data-mock-put-back]')!;
  const b = [...row.querySelectorAll<HTMLElement>('button')].find((e) => e.textContent?.trim() === title);
  if (!b) throw new Error(`no Put back ${title}`);
  return b;
}

/** Where a view is: its group, and whether in a window or the region. */
function where(m: Mounted, ref: string) {
  const l = m.shell.layout.value;
  const p = findView(l, ref)!;
  return { group: p.group.id, window: !!p.window, region: inRegion(l, p.group.id) };
}

describe('close', () => {
  // A view dropped somewhere, closed by ✕ there, put back: the same place (draft L2, one close rule).
  const places: {
    name: string;
    title: string;
    ref: string;
    from: (m: Mounted) => HTMLElement;
    at: [number, number];
    to: [number, number];
  }[] = [
    {
      name: 'a group',
      title: 'Outline',
      ref: 'outline',
      from: (m) => railButton(m, 'Outline'),
      at: [980, 50],
      to: [100, 300],
    },
    {
      name: 'the left edge',
      title: 'Notes',
      ref: 'notes',
      from: (m) => railButton(m, 'Notes'),
      at: [980, 20],
      to: [10, 300],
    },
    {
      name: 'the right edge',
      title: 'Properties',
      ref: 'properties',
      from: (m) => tab(m, 'Properties'),
      at: [130, 16],
      to: [990, 400],
    },
    {
      name: 'the bottom edge',
      title: 'Files',
      ref: 'files',
      from: (m) => tab(m, 'Files'),
      at: [40, 16],
      to: [430, 590],
    },
    {
      name: 'beside the content',
      title: 'Files',
      ref: 'files',
      from: (m) => tab(m, 'Files'),
      at: [40, 16],
      to: [250, 300],
    },
    { name: 'a window', title: 'Files', ref: 'files', from: (m) => tab(m, 'Files'), at: [40, 16], to: [1100, 300] },
  ];
  for (const p of places) {
    it(`${p.name}: ✕ hides it there, Put back returns it there`, async () => {
      const m = mount();
      drag(m, p.from(m), p.at, p.to);
      // The drop's own click is swallowed until the next turn.
      await new Promise((r) => setTimeout(r, 0));
      const home = where(m, p.ref);
      closeButton(m, p.ref).click();
      flush();
      const l = m.shell.layout.value;
      expect(l.hidden).toContain(p.ref);
      expect(m.shell.shows(p.ref)).toBe(false);
      // Its place kept, hidden.
      expect(findView(l, p.ref)?.group.id).toBe(home.group);
      putBackButton(m, p.title).click();
      flush();
      expect(m.shell.layout.value.hidden).not.toContain(p.ref);
      expect(where(m, p.ref)).toEqual(home);
      expect(findView(m.shell.layout.value, p.ref)!.group.active).toBe(p.ref);
    });
  }

  it('Put back from the rail’s menu', async () => {
    const m = mount();
    drag(m, tab(m, 'Files'), [40, 16], [430, 590]);
    await new Promise((r) => setTimeout(r, 0));
    const home = where(m, 'files');
    closeButton(m, 'files').click();
    flush();
    const menu = new MouseEvent('contextmenu', { bubbles: true, cancelable: true, clientX: 980, clientY: 20 });
    railButton(m, 'Notes').dispatchEvent(menu);
    flush();
    const row = [...document.querySelectorAll<HTMLElement>('[role="menuitem"]')].find((e) =>
      e.textContent?.includes('Put back Files'),
    );
    expect(row).toBeDefined();
    row!.click();
    flush();
    expect(where(m, 'files')).toEqual(home);
    expect(m.shell.shows('files')).toBe(true);
  });
});

describe('stands-alone', () => {
  // Files marked `moves.join: false` (draft L1): it never shares a group.
  it('a view that stands alone joins no group: the join refused with its reason, a drop there moves nothing', () => {
    const m = mount({ alone: ['files'] });
    const before = m.shell.layout.value;
    drag(m, tab(m, 'Files'), [40, 16], Guide.railGroup.centre, false);
    expect(overlay(m).getAttribute('data-zone')).toBe('refused');
    expect(overlay(m).getAttribute('aria-label')).toBe('Join Notes: Files stands alone');
    const pill = overlay(m).querySelector<HTMLElement>('[data-dock-label]')!;
    expect(pill.hidden).toBe(false);
    expect(pill.hasAttribute('data-refused')).toBe(true);
    expect(overlay(m).querySelector<HTMLElement>('[data-dock-preview]')!.hidden).toBe(true);
    tab(m, 'Files').dispatchEvent(pointer('pointerup', ...Guide.railGroup.centre));
    flush();
    expect(m.shell.layout.value).toBe(before);
    expect(m.root.querySelector('[data-mock-status]')?.textContent).toBe('Cannot move Files there: Files stands alone');
    // The rail's strip takes no drop either; a split beside the group is offered.
    drag(m, tab(m, 'Files'), [40, 16], [980, 40]);
    expect(m.shell.layout.value).toBe(before);
    drag(m, tab(m, 'Files'), [40, 16], Guide.railGroup.bottom);
    expect(findView(m.shell.layout.value, 'files')?.group.views).toEqual(['files']);
  });

  it('no view joins a group holding one that stands alone', () => {
    const m = mount({ alone: ['notes'] });
    const before = m.shell.layout.value;
    drag(m, tab(m, 'Files'), [40, 16], Guide.railGroup.centre, false);
    expect(overlay(m).getAttribute('aria-label')).toBe('Join Notes: Notes stands alone');
    tab(m, 'Files').dispatchEvent(pointer('pointerup', ...Guide.railGroup.centre));
    flush();
    expect(m.shell.layout.value).toBe(before);
  });

  it('Dock right is greyed with the reason in its menu', () => {
    const m = mount({ alone: ['files'] });
    const menu = new MouseEvent('contextmenu', { bubbles: true, cancelable: true, clientX: 40, clientY: 16 });
    tab(m, 'Files').dispatchEvent(menu);
    flush();
    const row = [...document.querySelectorAll<HTMLElement>('[role="menuitem"]')].find((e) =>
      e.textContent?.includes('Dock right'),
    );
    expect(row?.getAttribute('aria-disabled')).toBe('true');
    expect(row?.getAttribute('aria-description') ?? row?.title).toContain('Files stands alone');
  });
});

describe('hairline', () => {
  const side = (m: Mounted, ref: string) =>
    m.root
      .querySelector(`[data-group="${findView(m.shell.layout.value, ref)!.group.id}"]`)
      ?.getAttribute('data-mock-hairline');
  const tick = () => new Promise((r) => setTimeout(r, 0));

  it('every docked part draws it on its side toward the main area', async () => {
    const m = mount();
    await tick();
    // The left column: on its right; the right column (the rail's group): on its left.
    expect(side(m, 'files')).toBe('right');
    expect(side(m, 'notes')).toBe('left');
    const left = m.root.querySelector<HTMLElement>(`[data-group="${leftId(m.shell)}"]`)!;
    expect(left.style.boxShadow).toContain('inset -1px 0 0');
    // A group dropped at the bottom: on its top.
    drag(m, railButton(m, 'Outline'), [980, 50], [430, 590]);
    await tick();
    expect(side(m, 'outline')).toBe('top');
  });
});

function key(target: EventTarget, k: string, init: KeyboardEventInit = {}): void {
  target.dispatchEvent(new KeyboardEvent('keydown', { key: k, bubbles: true, cancelable: true, ...init }));
  flush();
}

const live = (m: Mounted) => m.root.querySelector('[data-dock-live]')!.textContent ?? '';

/** A tab's menu (a right-click), then its Move to row: the flyout's rows. */
function openMoveTo(m: Mounted, title: string): HTMLElement[] {
  tab(m, title).dispatchEvent(
    new MouseEvent('contextmenu', { bubbles: true, cancelable: true, clientX: 40, clientY: 16 }),
  );
  flush();
  const moveTo = [...document.querySelectorAll<HTMLElement>('[role="menuitem"]')].find((e) =>
    e.textContent?.startsWith('Move to'),
  )!;
  moveTo.click();
  flush();
  const menus = [...document.querySelectorAll<HTMLElement>('[role="menu"]')];
  return [...menus[menus.length - 1].querySelectorAll<HTMLElement>('[role="menuitem"]')];
}

const named = (rows: readonly HTMLElement[], label: string) => rows.find((r) => r.textContent?.startsWith(label))!;

describe('move-to', () => {
  it('lists the places in words: the edges, the rail, the groups, beside the content, a window', () => {
    const m = mount();
    const rows = openMoveTo(m, 'Files').map((r) => r.textContent?.replace(/›$/, '').trim());
    expect(rows).toEqual([
      'New group at the left',
      'New group at the right',
      'New group at the bottom',
      'Into the rail, at the end',
      'Out of its group',
      'Beside Notes',
      'Beside the content',
      'Window',
    ]);
  });

  it('the row under the pointer previews its place; a click moves there, one undo step', () => {
    const m = mount();
    const before = m.shell.layout.value;
    const rail = named(openMoveTo(m, 'Files'), 'Into the rail');
    rail.dispatchEvent(new PointerEvent('pointerover', { bubbles: true }));
    flush();
    expect(overlay(m).hidden).toBe(false);
    expect(overlay(m).getAttribute('aria-label')).toBe('Into the rail, at the end');
    expect(m.shell.layout.value).toBe(before);
    rail.click();
    flush();
    expect(overlay(m).hidden).toBe(true);
    expect(findView(m.shell.layout.value, 'files')?.group.views).toEqual(['notes', 'outline', 'files']);
    expect(live(m)).toBe('Moved Files: into the rail, at the end');
    m.mock.undo();
    flush();
    expect(findView(m.shell.layout.value, 'files')?.group.id).toBe(leftId(m.shell));
  });

  it('a group’s splits and beside the content in submenus; Escape closes with nothing moved', () => {
    const m = mount();
    const before = m.shell.layout.value;
    named(openMoveTo(m, 'Files'), 'Beside Notes').click();
    flush();
    const menus = [...document.querySelectorAll<HTMLElement>('[role="menu"]')];
    const splits = [...menus[menus.length - 1].querySelectorAll<HTMLElement>('[role="menuitem"]')].map(
      (r) => r.textContent,
    );
    // the rail's column is an edge container: a split along it would leave it (shell §2), so only across
    expect(splits).toEqual(['Split above Notes', 'Split below Notes']);
    document.activeElement!.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true }));
    document.activeElement!.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true }));
    document.activeElement!.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true }));
    flush();
    expect(document.querySelector('[role="menu"]')).toBeNull();
    expect(overlay(m).hidden).toBe(true);
    expect(m.shell.layout.value).toBe(before);
  });

  it('a place a lock forbids is greyed with its reason (a view that stands alone)', () => {
    const m = mount({ alone: ['files'] });
    const rail = named(openMoveTo(m, 'Files'), 'Into the rail');
    expect(rail.getAttribute('aria-disabled')).toBe('true');
    expect(rail.getAttribute('aria-description')).toBe('Files stands alone');
  });
});

describe('chosen', () => {
  // Notes and Outline chosen (draft L1, the default `moves: 'chosen'`); Files and Properties fixed.
  it('a fixed view starts no drag and has no move rows; a chosen one moves, into the fixed group too', () => {
    const m = mount({ movable: ['notes', 'outline'] });
    const before = m.shell.layout.value;
    const t = tab(m, 'Files');
    t.dispatchEvent(pointer('pointerdown', 40, 16));
    t.dispatchEvent(pointer('pointermove', 46, 18));
    t.dispatchEvent(pointer('pointermove', ...Guide.railGroup.centre));
    flush();
    expect(overlay(m).hidden).toBe(true);
    t.dispatchEvent(pointer('pointerup', ...Guide.railGroup.centre));
    flush();
    expect(m.shell.layout.value).toBe(before);
    t.dispatchEvent(new MouseEvent('contextmenu', { bubbles: true, cancelable: true, clientX: 40, clientY: 16 }));
    flush();
    const rows = [...document.querySelectorAll<HTMLElement>('[role="menuitem"]')].map((r) => r.textContent ?? '');
    expect(rows.some((r) => r.startsWith('Move to') || r === 'Float' || r === 'Dock right')).toBe(false);
    expect(rows).toContain('Hide');
    document.activeElement!.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true }));
    flush();
    // Outline, chosen, joins the fixed group.
    drag(m, railButton(m, 'Outline'), [980, 56], Guide.leftGroup.centre);
    expect(findView(m.shell.layout.value, 'outline')?.group.views).toEqual(['files', 'properties', 'outline']);
  });
});

describe('locked-and-undo', () => {
  it('locked: no drag, no layout rows', () => {
    const m = mount({ locked: true });
    const before = m.shell.layout.value;
    const t = tab(m, 'Files');
    t.dispatchEvent(pointer('pointerdown', 40, 16));
    t.dispatchEvent(pointer('pointermove', 400, 300));
    flush();
    expect(overlay(m).hidden).toBe(true);
    t.dispatchEvent(pointer('pointerup', 400, 300));
    t.focus();
    key(t, 'F10', { shiftKey: true });
    expect(document.querySelector('[role="menu"]')).toBeNull();
    const menu = new MouseEvent('contextmenu', { bubbles: true, cancelable: true, clientX: 40, clientY: 16 });
    t.dispatchEvent(menu);
    flush();
    expect(menu.defaultPrevented).toBe(true);
    expect(document.querySelector('[role="menu"]')).toBeNull();
    expect(live(m)).toBe('The layout is locked');
    expect(m.shell.layout.value).toBe(before);
  });

  it('the lock toggled off by its checkbox: drags again', () => {
    const m = mount({ locked: true });
    const lock = m.root.querySelector<HTMLInputElement>('[data-mock-lock]')!;
    lock.checked = false;
    lock.dispatchEvent(new Event('change', { bubbles: true }));
    flush();
    drag(m, tab(m, 'Files'), [40, 16], [790, 300]);
    expect(findView(m.shell.layout.value, 'files')?.group.views).toEqual(['notes', 'outline', 'files']);
  });

  it('Undo puts back each drop, the last first; mod+alt+Z does the same', () => {
    const m = mount();
    const start = m.shell.save();
    drag(m, tab(m, 'Files'), [40, 16], [790, 300]);
    const afterOne = m.shell.save();
    drag(m, railButton(m, 'Outline'), [980, 50], [1100, 300]);
    expect(m.mock.undoCount.value).toBe(2);
    key(m.root.querySelector('[data-msui-view="properties"]')!, 'z', {
      code: 'KeyZ',
      ctrlKey: true,
      altKey: true,
    } as KeyboardEventInit);
    expect(m.shell.save()).toEqual(afterOne);
    [...m.root.querySelectorAll<HTMLButtonElement>('button')].find((b) => b.textContent?.trim() === 'Undo')!.click();
    flush();
    expect(m.shell.save()).toEqual(start);
    expect(m.mock.undoCount.value).toBe(0);
  });
});

describe('reset-and-layouts', () => {
  const menuRow = (label: string) =>
    [...document.querySelectorAll<HTMLElement>('[role="menuitem"]')].find((e) => e.textContent?.includes(label));
  const openTabMenu = (m: Mounted, title: string) => {
    tab(m, title).dispatchEvent(
      new MouseEvent('contextmenu', { bubbles: true, cancelable: true, clientX: 40, clientY: 16 }),
    );
    flush();
  };

  it('Reset location sends one view back to its place, the rest kept; at its place the row is greyed', () => {
    const m = mount();
    openTabMenu(m, 'Files');
    expect(menuRow('Reset location')?.getAttribute('aria-disabled')).toBe('true');
    document.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true }));
    flush();
    const left = leftId(m.shell);
    drag(m, tab(m, 'Files'), [40, 16], [430, 590]);
    drag(m, railButton(m, 'Outline'), [980, 56], Guide.edge.left);
    const outline = where(m, 'outline');
    expect(findView(m.shell.layout.value, 'files')?.group.id).not.toBe(left);
    // Files alone at the bottom: its header has its title, no tabs; the header's right-click is the view's menu.
    const header = m.root.querySelector<HTMLElement>('[data-msui-view="files"] > header')!;
    header.dispatchEvent(
      new MouseEvent('contextmenu', { bubbles: true, cancelable: true, clientX: 430, clientY: 500 }),
    );
    flush();
    menuRow('Reset location')!.click();
    flush();
    expect(findView(m.shell.layout.value, 'files')?.group.id).toBe(left);
    expect(findView(m.shell.layout.value, 'files')?.group.views).toEqual(['files', 'properties']);
    expect(where(m, 'outline')).toEqual(outline);
    expect(m.mock.undoCount.value).toBe(3);
  });

  it('after Side by side, Reset location of Notes: back in the rail’s group, its body shown', () => {
    const m = mount();
    m.mock.applyLayout('side-by-side');
    flush();
    m.mock.resetLocation('notes');
    flush();
    expect(findView(m.shell.layout.value, 'notes')?.group.id).toBe(railGroup(m.shell.layout.value)?.id);
    expect(m.root.querySelector('[data-msui-view="notes"]')?.textContent).toContain('Monday');
  });

  it('Reset layout puts the default back, and Undo the layout you had', () => {
    const m = mount();
    const start = m.shell.save();
    drag(m, tab(m, 'Files'), [40, 16], [430, 590]);
    const moved = m.shell.save();
    m.mock.resetLayout();
    flush();
    expect(m.shell.save()).toEqual(start);
    expect(m.root.querySelector('[data-mock-status]')?.textContent).toBe('Layout reset: Undo puts it back');
    m.mock.undo();
    flush();
    expect(m.shell.save()).toEqual(moved);
  });

  it('a named layout from the Layout button: Focus hides every view; Undo puts them back', () => {
    const m = mount();
    const start = m.shell.save();
    m.root.querySelector<HTMLElement>('[data-mock-layouts] button')!.click();
    flush();
    const layouts = menuRow('Layouts')!;
    layouts.click();
    flush();
    menuRow('Focus')!.click();
    flush();
    for (const ref of ['notes', 'outline', 'files', 'properties']) expect(m.shell.shows(ref)).toBe(false);
    m.mock.undo();
    flush();
    expect(m.shell.save()).toEqual(start);
  });
});

describe('touch', () => {
  it('a long press starts the drag; a move before it is a scroll', () => {
    vi.useFakeTimers();
    const m = mount();
    const t = tab(m, 'Files');
    t.dispatchEvent(pointer('pointerdown', 40, 16, 'touch'));
    t.dispatchEvent(pointer('pointermove', 40, 40, 'touch'));
    vi.advanceTimersByTime(600);
    expect(overlay(m).hidden).toBe(true);
    t.dispatchEvent(pointer('pointerup', 40, 40, 'touch'));
    t.dispatchEvent(pointer('pointerdown', 40, 16, 'touch'));
    vi.advanceTimersByTime(600);
    expect(overlay(m).hidden).toBe(false);
    t.dispatchEvent(pointer('pointermove', 790, 300, 'touch'));
    t.dispatchEvent(pointer('pointerup', 790, 300, 'touch'));
    flush();
    expect(findView(m.shell.layout.value, 'files')?.group.views).toEqual(['notes', 'outline', 'files']);
  });
});
