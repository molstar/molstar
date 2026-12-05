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
  leftGroup: { left: [80, 300], centre: [120, 300] },
  railGroup: { right: [830, 300], centre: [790, 300] },
  content: { left: [390, 300], top: [430, 260], centre: [430, 300] },
  edge: { left: [24, 300], right: [976, 300], bottom: [500, 576] },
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
    drag(m, tab(m, 'Files'), [40, 16], [630, 300], false);
    expect(overlay(m).hidden).toBe(false);
    expect(overlay(m).getAttribute('data-zone')).toBe('split');
    // The rail group's compass (five) and the three edge guides; the label in the preview's pill.
    expect(overlay(m).querySelectorAll('[data-dock-guide]').length).toBe(8);
    expect(overlay(m).querySelector('[data-dock-label]')?.textContent).toBe('Split left of Notes');
    expect(overlay(m).querySelector('[data-dock-preview]')?.getAttribute('style')).toContain('width: 170px');
    tab(m, 'Files').dispatchEvent(pointer('pointerup', 630, 300));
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
    // ... and docks back by its header, onto a group's guide (the left group's compass: its left split).
    const id = place.window!.group.id;
    const head = m.root.querySelector<HTMLElement>(`[data-window="${id}"] header`)!;
    const r = place.window!.rect;
    drag(m, head, [Main.x + r.x + 40, r.y + 10], Guide.leftGroup.left, false);
    expect(overlay(m).getAttribute('aria-label')).toBe('Split left of Files');
    head.dispatchEvent(pointer('pointerup', ...Guide.leftGroup.left));
    flush();
    const back = findView(m.shell.layout.value, 'outline')!;
    expect(back.window).toBeUndefined();
    expect(back.group.views).toEqual(['outline']);
    expect(findView(m.shell.layout.value, 'files')!.group.views).toEqual(['files', 'properties']);
  });

  it('a window dragged by its header onto the content: moved there, still a window', () => {
    const m = mount();
    drag(m, tab(m, 'Files'), [40, 16], [1100, 300]);
    const w = findView(m.shell.layout.value, 'files')!.window!;
    const head = m.root.querySelector<HTMLElement>(`[data-window="${w.group.id}"] header`)!;
    drag(m, head, [Main.x + w.rect.x + 40, w.rect.y + 10], [430, 200]);
    const after = findView(m.shell.layout.value, 'files')!.window!;
    expect(after.group.id).toBe(w.group.id);
    expect(after.rect.x).toBe(atPointerX(430, after.rect.width));
    expect(after.rect.y).toBe(atPointerY(200, after.rect.height));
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
  it('from the drag’s start: an outline on every group and the content, the three edge guides', () => {
    const m = mount();
    drag(m, tab(m, 'Files'), [40, 16], [1100, 300], false);
    // The left group, the rail's group, the content.
    expect(overlay(m).querySelectorAll('[data-dock-outline]').length).toBe(3);
    const guides = [...overlay(m).querySelectorAll('[data-dock-guide]')].map((g) => g.getAttribute('data-pictogram'));
    expect(guides).toEqual(['edge-left', 'edge-right', 'edge-bottom']);
    // Each guide a pictogram (a frame with the landing part filled).
    expect(overlay(m).querySelector('[data-dock-guide] svg rect')).not.toBeNull();
  });

  it('a split guide: a new group beside the group, its guide lit', () => {
    const m = mount();
    drag(m, tab(m, 'Files'), [40, 16], Guide.railGroup.right, false);
    expect(overlay(m).getAttribute('aria-label')).toBe('Split right of Notes');
    expect(overlay(m).querySelector('[data-dock-guide][data-on]')?.getAttribute('data-pictogram')).toBe('right');
    tab(m, 'Files').dispatchEvent(pointer('pointerup', ...Guide.railGroup.right));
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

  it('its own group’s join is refused (no change), its compass still shown', () => {
    const m = mount();
    drag(m, tab(m, 'Files'), [40, 16], Guide.leftGroup.centre, false);
    expect(overlay(m).getAttribute('data-zone')).toBe('refused');
    expect(overlay(m).querySelectorAll('[data-dock-guide]').length).toBe(8);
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

/** Shift+F10 on a tab (the mock's menu), then M: the move mode. */
function enterMoveMode(m: Mounted, title: string): void {
  const t = tab(m, title);
  t.focus();
  key(t, 'F10', { shiftKey: true });
  expect(document.querySelector('[role="menu"]')?.textContent).toContain('Move…');
  key(document.activeElement ?? t, 'm');
  expect(document.querySelector('[role="menu"]')).toBeNull();
  expect(overlay(m).hidden).toBe(false);
}

describe('move-mode', () => {
  it('the arrows and Tab walk the zones, each named; Enter drops', () => {
    const m = mount();
    const before = m.shell.layout.value;
    enterMoveMode(m, 'Files');
    expect(live(m)).toMatch(/^Move Files: /);
    const seen = new Set<string>([live(m)]);
    for (const k of ['ArrowRight', 'ArrowDown', 'Tab', 'Tab', 'ArrowLeft']) {
      key(document.body, k);
      seen.add(live(m));
    }
    // Every step a place of its own, the layout untouched.
    expect(seen.size).toBeGreaterThan(3);
    expect(m.shell.layout.value).toBe(before);
    // To Notes' centre by Tab, then Enter.
    for (let i = 0; i < 40 && live(m) !== 'Join Notes'; i++) key(document.body, 'Tab');
    expect(live(m)).toBe('Join Notes');
    key(document.body, 'Enter');
    expect(overlay(m).hidden).toBe(true);
    expect(findView(m.shell.layout.value, 'files')?.group.views).toEqual(['notes', 'outline', 'files']);
  });

  it('Shift+Tab goes back; Escape cancels and nothing moved', () => {
    const m = mount();
    const before = m.shell.layout.value;
    enterMoveMode(m, 'Properties');
    const first = live(m);
    key(document.body, 'Tab');
    key(document.body, 'Tab', { shiftKey: true });
    expect(live(m)).toBe(first.replace(/^Move Properties: /, ''));
    key(document.body, 'Escape');
    expect(overlay(m).hidden).toBe(true);
    expect(live(m)).toBe('Move cancelled');
    expect(m.shell.layout.value).toBe(before);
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
