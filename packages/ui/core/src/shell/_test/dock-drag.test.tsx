// @vitest-environment jsdom
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, beforeAll, beforeEach, describe, expect, it, vi } from 'vitest';
import { State } from '@molstar/core/reactive';
import { flush, flushFrame, render } from '../../dom/index.js';
import { flushAnnouncements } from '../../dom/announce.js';
import { announcerRegion } from '../../testing/announcer.js';
import { Stage, ToolChip } from '../../stage/stage.js';
import { StageModel } from '../../stage/stage-model.js';
import { dockLoader } from '../dock-load.js';
import { foldGroup } from '../folds.js';
import { findGroup, findView, inRegion, railGroup } from '../layout.js';
import { Main, mountDocked } from './dock-geometry.js';
import { type Mounted, probeView } from './fixture.js';

// Every move of a view as one drag onto a target (shell §3.10, docking L4), driven with the browser's event order
// (pointerdown, moves past the slop, pointerup, the click) over `dock-geometry.ts`'s fixed geometry.

// The drag's chunk loads on first use (`dock-load.ts`): these tests drive it from the first press, as a person who has
// already pressed a tab does (the first press's own wait is the "loads on first use" block's).
beforeAll(() => dockLoader.load());

let mounted: Mounted | undefined;
afterEach(() => {
  mounted?.dispose();
  mounted = undefined;
  // what a test said is not the next one's (the announcer's region is the document's)
  flushAnnouncements();
  announcerRegion()?.remove();
});

/** Files and Properties at the left, Notes and Outline in the rail's group; every view moves unless said. */
function mount(...args: Parameters<typeof mountDocked>): Mounted {
  return (mounted = mountDocked(...args));
}

function pointer(type: string, x: number, y: number, pointerType = 'mouse', button = 0): PointerEvent {
  return new PointerEvent(type, {
    bubbles: true,
    cancelable: true,
    composed: true,
    clientX: x,
    clientY: y,
    button,
    buttons: type === 'pointerup' ? 0 : 1,
    pointerType,
    pointerId: 1,
  });
}

const tab = (m: Mounted, title: string) => m.qa('[role="tab"]').find((t) => t.textContent?.includes(title))!;
const railButton = (m: Mounted, title: string) => m.railButton(title)!;
const overlay = (m: Mounted) => m.q('[data-msui-dock]')!;
/** What the announcer said last (dom §7): its last message of the frame. */
const status = (_m: Mounted) => {
  flushAnnouncements();
  return announcerRegion()?.lastElementChild?.textContent ?? '';
};
const groupOf = (m: Mounted, ref: string) => findView(m.shell.layout.value, ref)!.group;

/** Press at `from`, past the slop, to `to` (the layout checked unchanged on the way); then release and click. */
function drag(m: Mounted, el: HTMLElement, from: [number, number], to: [number, number], release = true): void {
  const before = m.shell.layout.value;
  el.dispatchEvent(pointer('pointerdown', ...from));
  el.dispatchEvent(pointer('pointermove', from[0] + 6, from[1] + 2));
  el.dispatchEvent(pointer('pointermove', ...to));
  flushFrame();
  // Nothing in the layout moves before the drop.
  expect(m.shell.layout.value).toBe(before);
  if (release) up(m, el, to);
}

function up(m: Mounted, el: HTMLElement, at: [number, number]): void {
  el.dispatchEvent(pointer('pointerup', ...at));
  el.dispatchEvent(new MouseEvent('click', { bubbles: true, cancelable: true }));
  flush();
}

describe('dock-drag: a tab', () => {
  it('into a group: its centre joins its tabs at the end; one undo step', () => {
    const m = mount();
    drag(m, tab(m, 'Files'), [40, 16], [790, 200]);
    expect(groupOf(m, 'files').views).toEqual(['notes', 'outline', 'files']);
    expect(groupOf(m, 'files').active).toBe('files');
    expect(status(m)).toBe('Moved Files: Join Notes');
    expect(m.shell.canUndoLayout.value).toBe(true);
    m.shell.undoLayout();
    expect(groupOf(m, 'files').views).toEqual(['files', 'properties']);
  });

  it('shows the targets meanwhile: the outlines, the compass, the preview and its label', () => {
    const m = mount();
    drag(m, tab(m, 'Files'), [40, 16], [720, 560], false);
    const o = overlay(m);
    expect(o.hidden).toBe(false);
    expect(o.getAttribute('data-zone')).toBe('split');
    // The left group, the rail's group, the content, the rail.
    expect(o.querySelectorAll('[class*="outline"]').length).toBe(4);
    // The rail group's compass (five), the three edge guides, the rail's slot.
    const shown = [...o.querySelectorAll<HTMLElement>('[data-pictogram]')].filter((g) => !g.hidden);
    expect(shown.length).toBe(9);
    expect(o.querySelector('[class*="pill"]')?.textContent).toBe('Below Notes');
    expect(o.querySelector<HTMLElement>('[class*="preview"]')!.hidden).toBe(false);
    up(m, tab(m, 'Files'), [720, 560]);
    expect(groupOf(m, 'files').views).toEqual(['files']);
    expect(o.hidden).toBe(true);
  });

  it('the pill never covers a guide: "Below Notes" sits under the compass', () => {
    const m = mount();
    drag(m, tab(m, 'Files'), [40, 16], [720, 560], false);
    const o = overlay(m);
    const pill = o.querySelector<HTMLElement>('[class*="pill"]')!;
    expect(pill.textContent).toBe('Below Notes');
    const top = parseFloat(pill.style.top);
    const x = parseFloat(pill.style.left);
    const guides = [...o.querySelectorAll<HTMLElement>('[data-pictogram]')].filter((g) => !g.hidden);
    const over = guides.filter((g) => {
      const l = parseFloat(g.style.left);
      return x >= l - 40 && x <= l + parseFloat(g.style.width) + 40;
    });
    // The rail group's compass is under the pill's middle; the pill (20 px at most) is clear of each of its guides.
    expect(over.length).toBeGreaterThanOrEqual(3);
    for (const g of over) {
      const gt = parseFloat(g.style.top);
      const gb = gt + parseFloat(g.style.height);
      expect(top >= gb || top + 20 <= gt).toBe(true);
    }
    // Still in its preview (the rail group's lower half, 300–600).
    expect(top).toBeGreaterThanOrEqual(300);
    expect(top).toBeLessThan(580);
  });

  it('over the main area the guides take the canvas’s ink; elsewhere the surface’s', () => {
    const m = mount();
    const stage = document.createElement('div');
    stage.setAttribute('data-msui-stage', '');
    const ink = document.createElement('div');
    ink.setAttribute('data-msui-theme', 'dark');
    stage.append(ink);
    m.main().append(stage);
    drag(m, tab(m, 'Files'), [40, 16], [430, 300], false);
    const guides = [...overlay(m).querySelectorAll<HTMLElement>('[data-pictogram]')];
    const inMain = (g: HTMLElement) => {
      const cx = parseFloat(g.style.left) + parseFloat(g.style.width) / 2;
      return cx >= Main.x && cx < Main.x + Main.width;
    };
    const content = guides.filter((g) => !g.hidden && inMain(g));
    expect(content.length).toBeGreaterThanOrEqual(5);
    for (const g of content) expect(g.getAttribute('data-msui-theme')).toBe('dark');
    for (const g of guides.filter((g) => !inMain(g))) expect(g.hasAttribute('data-msui-theme')).toBe(false);
    // No stage (the app's own content): the surface's ink.
    m.dispose();
    const n = mount();
    drag(n, tab(n, 'Files'), [40, 16], [430, 300], false);
    expect(overlay(n).querySelector('[data-msui-theme]')).toBeNull();
  });

  it('onto each edge: the left, the right below the rail’s buttons, the bottom', () => {
    const m = mount();
    drag(m, railButton(m, 'Outline'), [980, 50], [10, 300]);
    const l1 = m.shell.layout.value;
    expect(groupOf(m, 'outline').views).toEqual(['outline']);
    expect(groupOf(m, 'outline').id).not.toBe(groupOf(m, 'files').id);
    expect(l1.root.kind === 'split' && l1.root.children[0].kind).toBe('split');
    m.shell.undoLayout();
    drag(m, tab(m, 'Properties'), [130, 16], [990, 400]);
    expect(groupOf(m, 'properties').views).toEqual(['properties']);
    expect(railGroup(m.shell.layout.value)?.views).toEqual(['notes', 'outline']);
    m.shell.undoLayout();
    drag(m, railButton(m, 'Outline'), [980, 50], [100, 590]);
    expect(status(m)).toBe('Moved Outline: New group at the bottom');
    expect(groupOf(m, 'outline').views).toEqual(['outline']);
  });

  it('the rail’s slot under its last button: into the rail, at its end', () => {
    const m = mount();
    // 8 px under the rail's last view button (Outline, 40–72), centred.
    drag(m, tab(m, 'Files'), [40, 16], [980, 96], false);
    expect(overlay(m).querySelector('[data-pictogram="rail"][data-on]')).not.toBeNull();
    up(m, tab(m, 'Files'), [980, 96]);
    expect(groupOf(m, 'files').views).toEqual(['notes', 'outline', 'files']);
    expect(status(m)).toBe('Moved Files: Into the rail, at the end');
  });

  it('a pill near the shell’s edge is aligned with its box’s edge, never cut', () => {
    const m = mount();
    drag(m, tab(m, 'Files'), [40, 16], [980, 96], false);
    const pill = overlay(m).querySelector<HTMLElement>('[class*="pill"]')!;
    expect(pill.textContent).toBe('Into the rail, at the end');
    expect(pill.getAttribute('data-anchor')).toBe('end');
    // The slot's preview ends at 996 (the rail 960–1000, 4 px in), inside the shell.
    expect(pill.style.left).toBe('996px');
  });

  it('beside the content: a pane of the region', () => {
    const m = mount();
    drag(m, tab(m, 'Files'), [40, 16], [250, 300]);
    expect(inRegion(m.shell.layout.value, groupOf(m, 'files').id)).toBe(true);
  });

  it('a window from the content’s centre, at the pointer', () => {
    const m = mount();
    drag(m, railButton(m, 'Outline'), [980, 50], [430, 300], false);
    expect(overlay(m).getAttribute('data-zone')).toBe('float');
    up(m, railButton(m, 'Outline'), [430, 300]);
    const w = findView(m.shell.layout.value, 'outline')!.window!;
    expect(w).toBeDefined();
    // 24 px left of the pointer and 12 above, kept in the main area, in its px.
    expect(w.rect.x).toBe(Math.max(0, Math.min(Main.width - w.rect.width, 430 - 24 - Main.x)));
    expect(w.rect.y).toBe(Math.max(0, Math.min(Main.height - w.rect.height, 300 - 12)));
    expect(status(m)).toBe('Moved Outline: Window');
  });

  it('a window from outside every target; `dropOutside: cancel` moves nothing', () => {
    const m = mount();
    drag(m, tab(m, 'Files'), [40, 16], [1010, 300]);
    expect(findView(m.shell.layout.value, 'files')!.window).toBeDefined();
    m.dispose();
    const c = mount({ moves: 'all', dropOutside: 'cancel' });
    const before = c.shell.layout.value;
    drag(c, tab(c, 'Files'), [40, 16], [1010, 300]);
    expect(c.shell.layout.value).toBe(before);
  });

  it('two views of one title: each tab and rail button drags its own (`data-ref`)', () => {
    const m = mount({ moves: 'all' }, { properties: { title: 'Files' }, outline: { title: 'Notes' } });
    const railNotes = m.qa('nav [data-rail-button]').filter((b) => b.getAttribute('data-tip') === 'Notes');
    expect(railNotes.map((b) => b.getAttribute('data-ref'))).toEqual(['notes', 'outline']);
    // The second "Notes" (Outline, 40–72) to the left group's centre.
    drag(m, railNotes[1], [980, 50], [120, 300]);
    expect(groupOf(m, 'outline').id).toBe(groupOf(m, 'files').id);
    expect(railGroup(m.shell.layout.value)?.views).toEqual(['notes']);
    expect(document.activeElement?.getAttribute('data-ref')).toBe('outline');
    // The second "Files" tab (Properties) into the rail's group.
    const files = m.qa('[role="tab"][data-ref]').filter((t) => t.textContent?.includes('Files'));
    expect(files.map((t) => t.getAttribute('data-ref'))).toEqual(['files', 'properties']);
    drag(m, files[1], [130, 16], [790, 200]);
    expect(railGroup(m.shell.layout.value)?.views).toEqual(['notes', 'properties']);
  });

  it('a folded edge’s button drags its view', () => {
    const m = mount();
    m.shell.fold('left');
    flush();
    const b = m.q<HTMLElement>('[data-edge="left"] [data-edge-button][data-ref="properties"]')!;
    expect(b).not.toBeNull();
    drag(m, b, [16, 48], [790, 200]);
    expect(railGroup(m.shell.layout.value)?.views).toEqual(['notes', 'outline', 'properties']);
  });

  it('outside every target, a view that may not float: refused (no preview, its reason), nothing moves', () => {
    const m = mount({ moves: 'all' }, { files: { moves: { float: false } } });
    const before = m.shell.layout.value;
    drag(m, tab(m, 'Files'), [40, 16], [1010, 300], false);
    const o = overlay(m);
    expect(o.getAttribute('data-zone')).toBe('refused');
    expect(o.hasAttribute('data-refused')).toBe(true);
    expect(o.querySelector<HTMLElement>('[class*="preview"]')!.hidden).toBe(true);
    const pill = o.querySelector<HTMLElement>('[class*="pill"]')!;
    expect(pill.hidden).toBe(false);
    expect(pill.hasAttribute('data-refused')).toBe(true);
    up(m, tab(m, 'Files'), [1010, 300]);
    expect(m.shell.layout.value).toBe(before);
    expect(status(m)).toBe(pill.textContent?.split(': ').slice(1).join(': '));
  });

  it('the moved view has the focus: its tab', () => {
    const m = mount();
    drag(m, tab(m, 'Properties'), [130, 16], [790, 200]);
    expect(document.activeElement).toBe(m.railButton('Properties') ?? tab(m, 'Properties'));
  });
});

describe('dock-drag: a group', () => {
  it('by its header’s empty part: every view moves, its open one kept', () => {
    const m = mount();
    m.shell.show('properties');
    flush();
    const header = m.q('[data-group="left"] header')!;
    drag(m, header, [200, 16], [790, 200]);
    const g = groupOf(m, 'files');
    expect(g.views).toEqual(['notes', 'outline', 'files', 'properties']);
    expect(g.active).toBe('properties');
    expect(status(m)).toBe('Moved Properties and 1 more: Join Notes');
  });

  it('a press on a header’s button is the button’s', () => {
    const m = mount();
    const before = m.shell.layout.value;
    const b = m.q<HTMLElement>('[data-group="left"] header button:not([role="tab"])')!;
    b.dispatchEvent(pointer('pointerdown', 230, 16));
    b.dispatchEvent(pointer('pointermove', 400, 300));
    flushFrame();
    expect(overlay(m).hidden).toBe(true);
    b.dispatchEvent(pointer('pointerup', 400, 300));
    expect(m.shell.layout.value).toBe(before);
  });
});

describe('dock-drag: the rest of the docking mock’s cases, on the built shell', () => {
  /** The centre of the guide shown with a pictogram (the overlay's px: it covers the shell at 0, 0). */
  const guide = (m: Mounted, pictogram: string): [number, number] => {
    const g = [...overlay(m).querySelectorAll<HTMLElement>(`[data-pictogram="${pictogram}"]`)].find((e) => !e.hidden)!;
    return [
      parseFloat(g.style.left) + parseFloat(g.style.width) / 2,
      parseFloat(g.style.top) + parseFloat(g.style.height) / 2,
    ];
  };
  const lit = (m: Mounted) => overlay(m).querySelector('[data-pictogram][data-on]')?.getAttribute('data-pictogram');
  const label = (m: Mounted) => overlay(m).querySelector('[class*="pill"]')?.textContent;

  it('onto the rail between two buttons: into its tabs at that place', () => {
    const m = mount();
    drag(m, tab(m, 'Files'), [40, 16], [980, 40]);
    expect(groupOf(m, 'files').views).toEqual(['notes', 'files', 'outline']);
  });

  it('just above the bottom band, the group’s bottom edge splits it; in the band, the shell’s bottom', () => {
    const m = mount();
    drag(m, railButton(m, 'Outline'), [980, 50], [100, 550], false);
    expect(overlay(m).getAttribute('data-zone')).toBe('split');
    expect(label(m)).toBe('Below Files');
    up(m, railButton(m, 'Outline'), [100, 550]);
    m.shell.undoLayout();
    drag(m, railButton(m, 'Outline'), [980, 50], [100, 590], false);
    expect(overlay(m).getAttribute('data-zone')).toBe('edge');
    expect(label(m)).toBe('New group at the bottom');
  });

  it('a split guide, the join guide and an edge guide: aimed at, lit, and a drop there lands', () => {
    const m = mount();
    drag(m, tab(m, 'Files'), [40, 16], [790, 300], false);
    const below = guide(m, 'bottom');
    drag(m, tab(m, 'Files'), [40, 16], [790, 300], false);
    tab(m, 'Files').dispatchEvent(pointer('pointermove', ...below));
    flushFrame();
    expect(label(m)).toBe('Below Notes');
    expect(lit(m)).toBe('bottom');
    up(m, tab(m, 'Files'), below);
    expect(groupOf(m, 'files').views).toEqual(['files']);
    m.shell.undoLayout();
    // the join guide
    drag(m, tab(m, 'Files'), [40, 16], [790, 300], false);
    const join = guide(m, 'join');
    tab(m, 'Files').dispatchEvent(pointer('pointermove', ...join));
    flushFrame();
    expect(lit(m)).toBe('join');
    up(m, tab(m, 'Files'), join);
    expect(groupOf(m, 'files').views).toEqual(['notes', 'outline', 'files']);
    m.shell.undoLayout();
    // an edge guide
    drag(m, railButton(m, 'Outline'), [980, 50], [430, 300], false);
    const edge = guide(m, 'edge-bottom');
    railButton(m, 'Outline').dispatchEvent(pointer('pointermove', ...edge));
    flushFrame();
    expect(label(m)).toBe('New group at the bottom');
    expect(overlay(m).getAttribute('data-zone')).toBe('edge');
    up(m, railButton(m, 'Outline'), edge);
    expect(groupOf(m, 'outline').views).toEqual(['outline']);
  });

  for (const [side, at] of [
    ['left', [250, 300]],
    ['right', [610, 300]],
    ['top', [430, 10]],
    ['bottom', [430, 560]],
  ] as const) {
    it(`beside the content, on its ${side}: a pane of the region`, () => {
      const m = mount();
      drag(m, tab(m, 'Files'), [40, 16], [at[0], at[1]], false);
      expect(overlay(m).getAttribute('data-zone')).toBe('region');
      up(m, tab(m, 'Files'), [at[0], at[1]]);
      expect(inRegion(m.shell.layout.value, groupOf(m, 'files').id)).toBe(true);
    });
  }

  it('a view kept out of the region: the content’s four splits and its four bands greyed, Window offered', () => {
    const m = mount({ moves: 'all' }, { properties: { moves: { region: false } } });
    drag(m, tab(m, 'Properties'), [130, 16], [430, 300], false);
    expect(overlay(m).getAttribute('data-zone')).toBe('float');
    const refused = [...overlay(m).querySelectorAll('[data-pictogram][data-refused]')].filter(
      (g) => !(g as HTMLElement).hidden,
    );
    const kinds = refused.map((g) => g.getAttribute('data-pictogram')).sort();
    expect(kinds).toEqual(['band-bottom', 'band-left', 'band-right', 'band-top', 'bottom', 'left', 'right', 'top']);
    expect(lit(m)).toBe('window');
  });

  it('a band guide at each edge of the content’s compass: aimed at, lit, and a drop lays the band; one undo step', () => {
    const m = mount();
    drag(m, tab(m, 'Files'), [40, 16], [430, 300], false);
    const top = guide(m, 'band-top');
    // the outer guide: one step past the content's own top guide
    expect(top[1]).toBeLessThan(guide(m, 'top')[1]);
    tab(m, 'Files').dispatchEvent(pointer('pointermove', ...top));
    flushFrame();
    expect(lit(m)).toBe('band-top');
    expect(label(m)).toBe('Band at the top');
    expect(overlay(m).querySelector<HTMLElement>('[class*="preview"]')!.hidden).toBe(false);
    up(m, tab(m, 'Files'), top);
    expect(m.shell.placements.placementOf('files')).toBe('band');
    expect(m.shell.bands.of('files')?.edge).toBe('top');
    expect(status(m)).toBe('Moved Files: Band at the top');
    m.shell.undoLayout();
    expect(m.shell.placements.placementOf('files')).not.toBe('band');
  });

  it('a band guide at an edge the view does not lie at: greyed with its reason; a drop there moves nothing; Escape cancels', () => {
    const m = mount();
    drag(m, tab(m, 'Files'), [40, 16], [430, 300], false);
    const g = [...overlay(m).querySelectorAll<HTMLElement>('[data-pictogram="band-left"]')].find((e) => !e.hidden)!;
    expect(g.hasAttribute('data-refused')).toBe(true);
    const left = guide(m, 'band-left');
    tab(m, 'Files').dispatchEvent(pointer('pointermove', ...left));
    flushFrame();
    expect(overlay(m).hasAttribute('data-refused')).toBe(true);
    expect(label(m)).toBe('Band at the left: Files does not lie at the left');
    const before = m.shell.layout.value;
    up(m, tab(m, 'Files'), left);
    expect(m.shell.layout.value).toBe(before);
    // over a band guide it may take, Escape: nothing moved
    drag(m, tab(m, 'Files'), [40, 16], [430, 300], false);
    const top = guide(m, 'band-top');
    tab(m, 'Files').dispatchEvent(pointer('pointermove', ...top));
    flushFrame();
    expect(lit(m)).toBe('band-top');
    window.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true, cancelable: true }));
    up(m, tab(m, 'Files'), top);
    expect(m.shell.layout.value).toBe(before);
    expect(overlay(m).hidden).toBe(true);
  });

  it('a group by its header’s empty part, outside the shell: one window holding the group', () => {
    const m = mount();
    m.shell.show('properties');
    flush();
    drag(m, m.q('[data-group="left"] header')!, [200, 16], [1010, 300]);
    const place = findView(m.shell.layout.value, 'files')!;
    expect(place.window).toBeDefined();
    expect(place.group.views).toEqual(['files', 'properties']);
    expect(place.group.active).toBe('properties');
  });

  it('the lock toggled off: drags again', () => {
    const m = mount({ moves: 'all', locked: true });
    drag(m, tab(m, 'Files'), [40, 16], [790, 200], false);
    expect(overlay(m).hidden).toBe(true);
    up(m, tab(m, 'Files'), [790, 200]);
    m.shell.locked.set(false);
    flush();
    drag(m, tab(m, 'Files'), [40, 16], [790, 200]);
    expect(groupOf(m, 'files').views).toEqual(['notes', 'outline', 'files']);
  });

  it('a chosen view joins a fixed view’s group; the fixed one starts nothing', () => {
    const m = mount({}, { notes: { moves: true }, outline: { moves: true } });
    drag(m, tab(m, 'Files'), [40, 16], [790, 300], false);
    expect(overlay(m).hidden).toBe(true);
    tab(m, 'Files').dispatchEvent(pointer('pointerup', 790, 300));
    drag(m, railButton(m, 'Outline'), [980, 50], [120, 300]);
    expect(groupOf(m, 'outline').views).toEqual(['files', 'properties', 'outline']);
  });

  it('Undo puts back each drop, the last first', () => {
    const m = mount();
    drag(m, tab(m, 'Files'), [40, 16], [790, 300]);
    drag(m, railButton(m, 'Outline'), [980, 50], [120, 300]);
    expect(groupOf(m, 'outline').views).toEqual(['properties', 'outline']);
    expect(groupOf(m, 'files').views).toEqual(['notes', 'files']);
    m.shell.undoLayout();
    expect(groupOf(m, 'outline').views).toEqual(['notes', 'outline', 'files']);
    m.shell.undoLayout();
    expect(groupOf(m, 'files').views).toEqual(['files', 'properties']);
  });
});

describe('dock-drag: the guides keep clear of the stage’s chrome', () => {
  type Box = { x: number; y: number; width: number; height: number };
  /**
   * A real stage in the main area: its tool chip over the canvas (top centre) and a chip of its bottom row (centred in
   * the content), which jsdom lays out where `rects` say (client px, the fixture's shell).
   */
  function withStage(rects: { chip: Box; row: Box }) {
    const m = mount();
    const dispose = render(
      () => (
        <Stage
          model={new StageModel({ empty: false })}
          canvas={<canvas />}
          chips={<span data-row-chip="">Selection</span>}
          overlays={
            <ToolChip tool={new State({ title: 'Measure', hint: 'Click two points' })} onDone={() => undefined} />
          }
        />
      ),
      m.main(),
    );
    flush();
    const by = new Map<Element, Box>([
      [m.q('[data-tool-chip]')!, rects.chip],
      [m.q('[data-row-chip]')!, rects.row],
    ]);
    const spy = vi.spyOn(Element.prototype, 'getBoundingClientRect');
    const base = spy.getMockImplementation()!;
    spy.mockImplementation(function (this: Element) {
      const r = by.get(this);
      if (!r) return base.call(this);
      return { ...r, left: r.x, top: r.y, right: r.x + r.width, bottom: r.y + r.height } as DOMRect;
    });
    return { m, dispose, by };
  }
  const boxOf = (g: HTMLElement): Box => ({
    x: parseFloat(g.style.left),
    y: parseFloat(g.style.top),
    width: parseFloat(g.style.width),
    height: parseFloat(g.style.height),
  });
  const meets = (a: Box, b: Box) =>
    a.x < b.x + b.width && b.x < a.x + a.width && a.y < b.y + b.height && b.y < a.y + a.height;
  const shown = (m: Mounted, name: string) =>
    [...overlay(m).querySelectorAll<HTMLElement>(`[data-pictogram="${name}"]`)].filter((g) => !g.hidden).map(boxOf);
  // the tool's chip at the top centre of the content (12–48), the bottom row's chip at its bottom centre
  const Real = { chip: { x: 340, y: 12, width: 180, height: 36 }, row: { x: 360, y: 556, width: 140, height: 32 } };

  it('the bottom edge guide (8 px in, at the shell’s centre) lies on the bottom row’s chip: it slides off along the edge', () => {
    const { m, dispose } = withStage(Real);
    drag(m, tab(m, 'Files'), [40, 16], [430, 300], false);
    const [edge] = shown(m, 'edge-bottom');
    expect(meets(edge, Real.row)).toBe(false);
    expect(edge.y).toBe(600 - 8 - 32);
    expect(edge.x).toBeGreaterThanOrEqual(0);
    // aimed at where it is drawn, it is the bottom edge's
    tab(m, 'Files').dispatchEvent(pointer('pointermove', edge.x + 16, edge.y + 16));
    flushFrame();
    expect(overlay(m).getAttribute('data-zone')).toBe('edge');
    dispose();
  });

  it('the content’s compass lies clear of the tool’s chip at the top centre in this geometry: it stays', () => {
    const { m, dispose } = withStage(Real);
    drag(m, tab(m, 'Files'), [40, 16], [430, 300], false);
    expect(shown(m, 'window')[0]).toMatchObject({ x: 430 - 16, y: 300 - 16 });
    for (const name of ['band-top', 'top', 'left', 'right', 'bottom', 'band-bottom'])
      for (const g of shown(m, name)) expect(meets(g, Real.chip)).toBe(false);
    dispose();
  });

  it('a chip under a window, or hidden, is not avoided', () => {
    const { m, dispose, by } = withStage({ ...Real, row: { x: 500, y: 556, width: 60, height: 32 } });
    // the row chip at 500–560 is clear of the edge guide (484–516 meets it: x 500 < 516), so it slides; hide it
    m.q('[data-row-chip]')!.closest('[data-stage-chrome]')!.setAttribute('hidden', '');
    drag(m, tab(m, 'Files'), [40, 16], [430, 300], false);
    expect(shown(m, 'edge-bottom')[0].x).toBe(1000 / 2 - 16);
    dispose();
    expect(by.size).toBe(2);
  });

  it('the content’s compass on the tool’s chip (a short content): moved off, its cross kept, the drop still lands', () => {
    // the chip lies where the content's outer top guide is drawn (centre 430, 300: the guide at y 204–236)
    const chip = { x: 340, y: 196, width: 180, height: 48 };
    const { m, dispose } = withStage({ ...Real, chip });
    drag(m, tab(m, 'Files'), [40, 16], [430, 300], false);
    const content = [...overlay(m).querySelectorAll<HTMLElement>('[data-pictogram]')]
      .filter((g) => !g.hidden && boxOf(g).x >= Main.x && boxOf(g).x < Main.x + Main.width)
      .map((g) => [g.getAttribute('data-pictogram')!, boxOf(g)] as const);
    expect(content.length).toBeGreaterThanOrEqual(9);
    for (const [, g] of content) expect(meets(g, chip)).toBe(false);
    const at = (name: string) => content.find(([n]) => n === name)![1];
    expect(at('left').y).toBe(at('window').y);
    expect(at('window').x - at('left').x).toBe(40);
    const top = at('band-top');
    tab(m, 'Files').dispatchEvent(pointer('pointermove', top.x + 16, top.y + 16));
    flushFrame();
    up(m, tab(m, 'Files'), [top.x + 16, top.y + 16]);
    expect(m.shell.bands.of('files')?.edge).toBe('top');
    dispose();
  });
});

describe('dock-drag: a band', () => {
  /** Files as a band at the top, its end (the ⋯ and fold) at the right of the main area. */
  function banded() {
    const m = mount({ moves: 'all' }, { files: { placements: { edges: ['top', 'bottom'] } } });
    m.shell.place('files', 'band', 'top');
    flush();
    const end = m.q<HTMLElement>('[data-band="files"] [data-band-end]')!;
    return { m, end, fold: end.querySelector<HTMLElement>('[data-band-fold="fold"] button')! };
  }

  it('dragged by its end to a window: the same targets as a view’s; one undo step', () => {
    const { m, end } = banded();
    drag(m, end, [600, 10], [430, 300], false);
    expect(overlay(m).getAttribute('data-zone')).toBe('float');
    up(m, end, [430, 300]);
    expect(findView(m.shell.layout.value, 'files')!.window).toBeDefined();
    expect(m.shell.placements.placementOf('files')).not.toBe('band');
    m.shell.undoLayout();
    expect(m.shell.placements.placementOf('files')).toBe('band');
  });

  it('dragged by the fold button: another edge’s band; Escape cancels', () => {
    const { m, fold } = banded();
    drag(m, fold, [600, 10], [430, 300], false);
    const g = [...overlay(m).querySelectorAll<HTMLElement>('[data-pictogram="band-bottom"]')].find((e) => !e.hidden)!;
    const at: [number, number] = [
      parseFloat(g.style.left) + parseFloat(g.style.width) / 2,
      parseFloat(g.style.top) + parseFloat(g.style.height) / 2,
    ];
    fold.dispatchEvent(pointer('pointermove', ...at));
    flushFrame();
    const before = m.shell.layout.value;
    window.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true, cancelable: true }));
    up(m, fold, at);
    expect(m.shell.layout.value).toBe(before);
    drag(m, fold, [600, 10], [430, 300], false);
    fold.dispatchEvent(pointer('pointermove', ...at));
    flushFrame();
    up(m, fold, at);
    expect(m.shell.bands.of('files')?.edge).toBe('bottom');
  });

  it('pressing ⋯ and moving 20 px opens the menu and drags nothing; released on a row, the row runs', () => {
    const { m, end } = banded();
    const menu = end.querySelector<HTMLElement>('[data-band-menu] button')!;
    const before = m.shell.layout.value;
    menu.dispatchEvent(pointer('pointerdown', 600, 10));
    flush();
    const row = [
      ...document.querySelectorAll<HTMLElement>('[role="menuitem"], [role="menuitemradio"], [role="menuitemcheckbox"]'),
    ].find((r) => r.textContent?.includes('Push'))!;
    expect(row).toBeDefined();
    menu.dispatchEvent(pointer('pointermove', 620, 12));
    flushFrame();
    expect(m.q('[data-msui-dock]')?.hasAttribute('data-zone') && overlay(m).hidden === false).toBe(false);
    row.dispatchEvent(pointer('pointerup', 620, 12));
    row.dispatchEvent(new MouseEvent('click', { bubbles: true, cancelable: true }));
    flush();
    expect(m.shell.layout.value).not.toBe(before);
    expect(m.shell.bands.modeOf('files')).toBe('push');
  });

  it('locked: a touch long press on the fold says so, and the click after it does not fold', () => {
    vi.useFakeTimers();
    const { m, fold } = banded();
    m.shell.locked.set(true);
    fold.dispatchEvent(pointer('pointerdown', 600, 10, 'touch'));
    vi.advanceTimersByTime(600);
    expect(status(m)).toBe('The layout is locked');
    fold.dispatchEvent(pointer('pointerup', 600, 10, 'touch'));
    fold.dispatchEvent(new MouseEvent('click', { bubbles: true, cancelable: true }));
    flush();
    expect(m.shell.bands.of('files')?.folded).toBeFalsy();
    vi.useRealTimers();
  });

  it('the fold: a press moved under the slop folds; a drag released over it does not', () => {
    const { m, fold } = banded();
    fold.dispatchEvent(pointer('pointerdown', 600, 10));
    fold.dispatchEvent(pointer('pointermove', 602, 11));
    fold.dispatchEvent(pointer('pointerup', 602, 11));
    fold.dispatchEvent(new MouseEvent('click', { bubbles: true, cancelable: true }));
    flush();
    expect(m.shell.bands.of('files')?.folded).toBe(true);
    m.dispose();
    const { m: n, fold: f2 } = banded();
    drag(n, f2, [600, 10], [430, 300], false);
    window.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true, cancelable: true }));
    up(n, f2, [600, 10]);
    expect(n.shell.bands.of('files')?.folded).toBeFalsy();
  });
});

describe('dock-drag: a window’s header', () => {
  /** Outline in a window at 40, 40 (the main area's px), 360 × 320; its header pressed 40 px in, 10 down. */
  function floated() {
    const m = mount();
    m.shell.float('outline');
    const id = findView(m.shell.layout.value, 'outline')!.window!.group.id;
    m.shell.setWindowRect(id, { x: 40, y: 40, width: 360, height: 320 });
    flush();
    const head = m.q<HTMLElement>(`[data-window="${id}"] header`)!;
    const from: [number, number] = [Main.x + 40 + 40, 40 + 10];
    return { m, id, head, from, start: findView(m.shell.layout.value, 'outline')!.window!.rect };
  }
  const press = (el: HTMLElement, from: [number, number], to: readonly [number, number][]) => {
    el.dispatchEvent(pointer('pointerdown', ...from));
    el.dispatchEvent(pointer('pointermove', from[0] + 6, from[1] + 2));
    for (const p of to) {
      el.dispatchEvent(pointer('pointermove', ...p));
      flushFrame();
    }
    flush();
  };

  it('follows the pointer across a group and the bottom band, docking nothing; one undo step', () => {
    const { m, id, head, from, start } = floated();
    press(head, from, [
      [700, 150],
      [430, 590],
      [430, 200],
    ]);
    // The layout is not written mid-drag: the window moves by a transform (its offset from where it was).
    const during = findView(m.shell.layout.value, 'outline')!.window!;
    expect(during.group.id).toBe(id);
    expect(during.rect).toEqual(start);
    const el = m.q<HTMLElement>(`[data-window="${id}"]`)!;
    expect(el.hasAttribute('data-msui-dock-moving')).toBe(true);
    // The press's offset kept (40 in, 10 down), in the main area's px; no target under it.
    expect(el.style.getPropertyValue('--msui-dock-wx')).toBe(`${430 - 40 - Main.x - start.x}px`);
    expect(el.style.getPropertyValue('--msui-dock-wy')).toBe(`${200 - 10 - start.y}px`);
    expect(overlay(m).getAttribute('data-zone')).toBe('none');
    up(m, head, [430, 200]);
    expect(el.hasAttribute('data-msui-dock-moving')).toBe(false);
    expect(findView(m.shell.layout.value, 'outline')!.window!.rect.y).toBe(200 - 10);
    expect(findView(m.shell.layout.value, 'outline')!.window!.rect.x).toBe(430 - 40 - Main.x);
    expect(status(m)).toBe('Moved the Outline window');
    expect(m.shell.undoLayout()).toBe(true);
    expect(findView(m.shell.layout.value, 'outline')!.window!.rect).toEqual(start);
    expect(m.shell.canUndoLayout.value).toBe(false);
    // A window of a fixed view (not chosen) moves by its own drag: no guides.
    m.dispose();
    const f = mount({}, {});
    f.shell.float('outline');
    flush();
    const fixed = findView(f.shell.layout.value, 'outline')!.window!.group.id;
    const fh = f.q<HTMLElement>(`[data-window="${fixed}"] header`)!;
    fh.dispatchEvent(pointer('pointerdown', 300, 20));
    fh.dispatchEvent(pointer('pointermove', 330, 40));
    flushFrame();
    expect(overlay(f).hidden).toBe(true);
    fh.dispatchEvent(pointer('pointerup', 330, 40));
  });

  it('docks on a guide only: its preview while on it; undo puts it back in one step', () => {
    const { m, head, from, start } = floated();
    // Over the left group's area, not a guide: the window moves on.
    press(head, from, [[120, 200]]);
    expect(findView(m.shell.layout.value, 'outline')!.window).toBeDefined();
    // The left group's split below (its compass at 120 × 300, 40 px a step).
    press(head, [120, 200], [[120, 340]]);
    expect(overlay(m).querySelector('[class*="pill"]')?.textContent).toBe('Below Files');
    up(m, head, [120, 340]);
    const place = findView(m.shell.layout.value, 'outline')!;
    expect(place.window).toBeUndefined();
    expect(place.group.views).toEqual(['outline']);
    expect(status(m)).toBe('Moved Outline: Below Files');
    expect(m.shell.undoLayout()).toBe(true);
    expect(findView(m.shell.layout.value, 'outline')!.window!.rect).toEqual(start);
  });

  it('Escape puts it back, no undo step', () => {
    const { m, head, from } = floated();
    m.shell.setArea(Main.width, Main.height);
    flush();
    const before = m.shell.layout.value;
    press(head, from, [[430, 200]]);
    expect(m.shell.layout.value).toBe(before);
    // Kept in the main area as the layout keeps a window (once measured): past its left edge, at it.
    head.dispatchEvent(pointer('pointermove', 250, 200));
    flushFrame();
    const fitted = findView(before, 'outline')!.window!.rect;
    expect(m.q<HTMLElement>('[data-msui-dock-moving]')!.style.getPropertyValue('--msui-dock-wx')).toBe(
      `${-fitted.x}px`,
    );
    window.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true, cancelable: true }));
    flush();
    expect(m.shell.layout.value).toBe(before);
    expect(m.q('[data-msui-dock-moving]')).toBeNull();
    expect(m.shell.canUndoLayout.value).toBe(false);
  });
});

describe('dock-drag: folded parts', () => {
  /** Outline in a lower group of the right column, folded to its header (620–960 × 568–600): the person's or the part's. */
  function folded(by: 'person' | 'part' = 'person') {
    vi.useFakeTimers();
    const m = mount();
    m.shell.splitBelow('outline');
    const lower = groupOf(m, 'outline').id;
    if (by === 'part') m.shell.rest(lower);
    else m.shell.fold(lower);
    flush();
    expect(findGroup(m.shell.layout.value, lower)?.group.fold).toBeDefined();
    return { m, lower };
  }

  it('rested on for DockHoverMs, a folded header unfolds and takes drops', () => {
    const { m, lower } = folded();
    const t = tab(m, 'Files');
    drag(m, t, [40, 16], [790, 584], false);
    vi.advanceTimersByTime(499);
    expect(findGroup(m.shell.layout.value, lower)?.group.fold).toBeDefined();
    vi.advanceTimersByTime(1);
    expect(findGroup(m.shell.layout.value, lower)?.group.fold).toBeUndefined();
    // Its centre now (620–960 × 300–600), clear of its guides: its join.
    t.dispatchEvent(pointer('pointermove', 720, 520));
    flushFrame();
    expect(overlay(m).querySelector('[class*="pill"]')?.textContent).toBe('Join Outline');
    up(m, t, [720, 520]);
    expect(groupOf(m, 'files').id).toBe(lower);
    expect(findGroup(m.shell.layout.value, lower)?.group.fold).toBeUndefined();
    // One undo step: the view back, and the part folded again as it was before the hover.
    m.shell.undoLayout();
    expect(groupOf(m, 'files').views).toEqual(['files', 'properties']);
    expect(findGroup(m.shell.layout.value, lower)?.group.fold).toEqual({ by: 'person' });
    expect(m.shell.canUndoLayout.value).toBe(false);
  });

  it('a pass shorter than DockHoverMs unfolds nothing; leaving an unfolded part folds it again', () => {
    const { m, lower } = folded();
    const t = tab(m, 'Files');
    drag(m, t, [40, 16], [790, 584], false);
    vi.advanceTimersByTime(300);
    t.dispatchEvent(pointer('pointermove', 430, 300));
    flushFrame();
    vi.advanceTimersByTime(600);
    expect(findGroup(m.shell.layout.value, lower)?.group.fold).toBeDefined();
    t.dispatchEvent(pointer('pointermove', 790, 584));
    flushFrame();
    vi.advanceTimersByTime(500);
    expect(findGroup(m.shell.layout.value, lower)?.group.fold).toBeUndefined();
    t.dispatchEvent(pointer('pointermove', 430, 300));
    flushFrame();
    expect(findGroup(m.shell.layout.value, lower)?.group.fold).toBeDefined();
    // Unfolded again, then the drag cancelled: folded again.
    t.dispatchEvent(pointer('pointermove', 790, 584));
    flushFrame();
    vi.advanceTimersByTime(500);
    expect(findGroup(m.shell.layout.value, lower)?.group.fold).toBeUndefined();
    window.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true, cancelable: true }));
    expect(findGroup(m.shell.layout.value, lower)?.group.fold).toBeDefined();
  });
  const foldOf = (m: Mounted, id: string) => findGroup(m.shell.layout.value, id)?.group.fold;
  const move = (m: Mounted, el: HTMLElement, x: number, y: number) => {
    el.dispatchEvent(pointer('pointermove', x, y));
    flushFrame();
  };
  const escape = () =>
    window.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true, cancelable: true }));

  it('a fold the part made comes back as the part’s, not the person’s', () => {
    const { m, lower } = folded('part');
    expect(foldOf(m, lower)).toEqual({ by: 'part' });
    const t = tab(m, 'Files');
    drag(m, t, [40, 16], [790, 584], false);
    vi.advanceTimersByTime(500);
    expect(foldOf(m, lower)).toBeUndefined();
    move(m, t, 430, 300);
    expect(foldOf(m, lower)).toEqual({ by: 'part' });
    // At the drag's end too.
    move(m, t, 790, 584);
    vi.advanceTimersByTime(500);
    expect(foldOf(m, lower)).toBeUndefined();
    escape();
    expect(foldOf(m, lower)).toEqual({ by: 'part' });
    // A hover is not the person's press: no undo step.
    expect(m.shell.canUndoLayout.value).toBe(false);
  });

  it('a fold a hold made comes back as the hold’s: left, cancelled, and let go with it', () => {
    vi.useFakeTimers();
    const m = mount();
    m.shell.splitBelow('outline');
    const lower = groupOf(m, 'outline').id;
    const before = m.shell.save();
    const h = m.shell.hold('tour', (l) => foldGroup(l, lower));
    flush();
    const t = tab(m, 'Files');
    drag(m, t, [40, 16], [790, 584], false);
    vi.advanceTimersByTime(500);
    expect(foldOf(m, lower)).toBeUndefined();
    move(m, t, 430, 300);
    expect(foldOf(m, lower)).toEqual({ by: 'shell' });
    move(m, t, 790, 584);
    vi.advanceTimersByTime(500);
    expect(foldOf(m, lower)).toBeUndefined();
    escape();
    expect(foldOf(m, lower)).toEqual({ by: 'shell' });
    expect(m.shell.canUndoLayout.value).toBe(false);
    h.release();
    expect(foldOf(m, lower)).toBeUndefined();
    expect(m.shell.save()).toEqual(before);
  });

  it('the left edge strip, rested on, unfolds its column; leaving the column folds it back', () => {
    vi.useFakeTimers();
    const m = mount();
    m.shell.fold('left');
    flush();
    expect(m.q('[data-edge-group="left"]')).not.toBeNull();
    const b = railButton(m, 'Notes');
    const r = b.getBoundingClientRect();
    drag(m, b, [r.left + 20, r.top + 16], [16, 300], false);
    vi.advanceTimersByTime(499);
    expect(foldOf(m, 'left')).toEqual({ by: 'person' });
    vi.advanceTimersByTime(1);
    expect(foldOf(m, 'left')).toBeUndefined();
    // Anywhere in the column keeps it open; the main area folds it back as it was.
    move(m, b, 200, 300);
    expect(foldOf(m, 'left')).toBeUndefined();
    move(m, b, 430, 300);
    expect(foldOf(m, 'left')).toEqual({ by: 'person' });
    escape();
    expect(foldOf(m, 'left')).toEqual({ by: 'person' });
    expect(m.shell.canUndoLayout.value).toBe(false);
  });

  it('the folded bottom’s button, rested on, unfolds the bottom group; leaving it folds it back', () => {
    vi.useFakeTimers();
    const m = mount({ moves: 'all' }, {}, [probeView('output', { home: 'bottom' })]);
    m.shell.show('output');
    m.shell.fold('bottom');
    flush();
    expect(m.q('nav [data-bottom-fold]')).not.toBeNull();
    const t = tab(m, 'Files');
    drag(m, t, [40, 16], [980, 576], false);
    vi.advanceTimersByTime(500);
    expect(foldOf(m, 'bottom')).toBeUndefined();
    // Still on the button's place, then in the group: open; the main area above it: folded back.
    move(m, t, 978, 574);
    move(m, t, 430, 500);
    expect(foldOf(m, 'bottom')).toBeUndefined();
    move(m, t, 430, 100);
    expect(foldOf(m, 'bottom')).toEqual({ by: 'person' });
    escape();
    expect(m.shell.canUndoLayout.value).toBe(false);
  });
});

describe('dock-drag: what changes under a drag', () => {
  it('the dragged view unregistered mid-drag: the drag cancelled, said', () => {
    const m = mount();
    const off = m.shell.registerViews([probeView('extra', { home: 'left' }).def]);
    m.shell.show('extra');
    flush();
    const t = tab(m, 'Extra');
    drag(m, t, [200, 16], [790, 200], false);
    expect(overlay(m).hidden).toBe(false);
    off();
    flush();
    expect(overlay(m).hidden).toBe(true);
    expect(status(m)).toBe('Move cancelled');
  });

  it('the layout changed by the app mid-drag: the targets read again; a drop is never silent', () => {
    const m = mount();
    const b = railButton(m, 'Notes');
    drag(m, b, [980, 24], [120, 300], false);
    expect(overlay(m).querySelector('[class*="pill"]')?.textContent).toBe('Join Files');
    // The app takes the left group's views into the rail's group: the left group is gone.
    const right = railGroup(m.shell.layout.value)!.id;
    m.shell.move('files', { kind: 'tab', group: right });
    m.shell.move('properties', { kind: 'tab', group: right });
    flush();
    expect(findGroup(m.shell.layout.value, 'left')).toBeUndefined();
    // The rail was drawn again (its button gone): the events reach the drag as the browser sends them, to the overlay.
    overlay(m).dispatchEvent(pointer('pointermove', 121, 300));
    flushFrame();
    expect(overlay(m).querySelector('[class*="pill"]')?.textContent).toBe('Window');
    up(m, overlay(m), [121, 300]);
    expect(status(m)).toBe('Moved Notes: Window');
    expect(findView(m.shell.layout.value, 'notes')?.window).toBeDefined();
  });
});

describe('dock-drag: what starts nothing, what moves nothing', () => {
  it('a press that moves under 4 px is a click', () => {
    const m = mount();
    const t = tab(m, 'Properties');
    t.dispatchEvent(pointer('pointerdown', 130, 16));
    t.dispatchEvent(pointer('pointermove', 132, 17));
    flushFrame();
    expect(overlay(m).hidden).toBe(true);
  });

  it('Escape cancels: nothing moved, the overlay gone', () => {
    const m = mount();
    const before = m.shell.layout.value;
    drag(m, tab(m, 'Files'), [40, 16], [790, 200], false);
    window.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true, cancelable: true }));
    up(m, tab(m, 'Files'), [790, 200]);
    expect(m.shell.layout.value).toBe(before);
    expect(overlay(m).hidden).toBe(true);
    expect(status(m)).toBe('Move cancelled');
    expect(m.shell.canUndoLayout.value).toBe(false);
  });

  it('a release with no drag cancelled before it swallows no click (an event with no pointer id too)', () => {
    const m = mount();
    const t = tab(m, 'Properties');
    t.dispatchEvent(new MouseEvent('pointerup', { bubbles: true, cancelable: true }));
    const click = new MouseEvent('click', { bubbles: true, cancelable: true });
    t.dispatchEvent(click);
    expect(click.defaultPrevented).toBe(false);
    expect(groupOf(m, 'properties').active).toBe('properties');
  });

  it('another button with a real mouse (a move whose buttons gained one, then contextmenu) cancels; no menu', () => {
    const m = mount();
    const before = m.shell.layout.value;
    const t = tab(m, 'Files');
    drag(m, t, [40, 16], [790, 200], false);
    t.dispatchEvent(
      new PointerEvent('pointermove', {
        bubbles: true,
        cancelable: true,
        clientX: 790,
        clientY: 200,
        buttons: 3,
        pointerType: 'mouse',
        pointerId: 1,
      }),
    );
    expect(overlay(m).hidden).toBe(true);
    expect(status(m)).toBe('Move cancelled');
    const menu = new MouseEvent('contextmenu', { bubbles: true, cancelable: true, clientX: 790, clientY: 200 });
    t.dispatchEvent(menu);
    flush();
    expect(menu.defaultPrevented).toBe(true);
    expect(document.querySelector('[role="menu"]')).toBeNull();
    up(m, t, [790, 200]);
    expect(m.shell.layout.value).toBe(before);
  });

  it('another button cancels', () => {
    const m = mount();
    const before = m.shell.layout.value;
    drag(m, tab(m, 'Files'), [40, 16], [790, 200], false);
    expect(overlay(m).hidden).toBe(false);
    tab(m, 'Files').dispatchEvent(pointer('pointerdown', 790, 200, 'mouse', 2));
    expect(overlay(m).hidden).toBe(true);
    up(m, tab(m, 'Files'), [790, 200]);
    expect(m.shell.layout.value).toBe(before);
  });

  it('locked: no drag, and an attempt says so once; a fixed view stays silent', () => {
    const m = mount({ moves: 'all', locked: true });
    drag(m, tab(m, 'Files'), [40, 16], [790, 200], false);
    expect(overlay(m).hidden).toBe(true);
    expect(status(m)).toBe('The layout is locked');
    up(m, tab(m, 'Files'), [790, 200]);
    const fixed = mount({ locked: true }, { properties: { moves: true } });
    // the document's one announcer: what the first shell said is not the second's
    announcerRegion()?.remove();
    drag(fixed, tab(fixed, 'Files'), [40, 16], [790, 200], false);
    expect(status(fixed)).toBe('');
  });

  it('a fixed view (not chosen) starts nothing; a chosen one drags', () => {
    const m = mount({}, { properties: { moves: true } });
    drag(m, tab(m, 'Files'), [40, 16], [790, 200], false);
    expect(overlay(m).hidden).toBe(true);
    up(m, tab(m, 'Files'), [790, 200]);
    drag(m, tab(m, 'Properties'), [130, 16], [790, 200]);
    expect(groupOf(m, 'properties').views).toEqual(['notes', 'outline', 'properties']);
  });

  it('a refused drop moves nothing and says why', () => {
    const m = mount({ moves: 'all' }, { properties: { moves: { region: false } } });
    const before = m.shell.layout.value;
    // The content's split left guide (its compass at 430 × 300, 40 px a step): refused, greyed.
    drag(m, tab(m, 'Properties'), [130, 16], [390, 300], false);
    expect(overlay(m).getAttribute('data-zone')).toBe('refused');
    expect(overlay(m).hasAttribute('data-refused')).toBe(true);
    expect(overlay(m).querySelector<HTMLElement>('[class*="preview"]')!.hidden).toBe(true);
    up(m, tab(m, 'Properties'), [390, 300]);
    expect(m.shell.layout.value).toBe(before);
    expect(status(m)).toBe('Properties cannot go there');
  });
});

describe('dock-drag: touch', () => {
  it('a view lifted by the long press says so (dom §6), so no tip comes under the finger', () => {
    vi.useFakeTimers();
    const m = mount();
    const began = vi.fn();
    document.addEventListener('msui-drag-began', began);
    const t = tab(m, 'Files');
    t.dispatchEvent(pointer('pointerdown', 40, 16, 'touch'));
    vi.advanceTimersByTime(499);
    expect(began).not.toHaveBeenCalled();
    vi.advanceTimersByTime(1);
    expect(began).toHaveBeenCalledTimes(1);
    t.dispatchEvent(pointer('pointerup', 40, 16, 'touch'));
    document.removeEventListener('msui-drag-began', began);
  });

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
    t.dispatchEvent(pointer('pointermove', 790, 200, 'touch'));
    t.dispatchEvent(pointer('pointerup', 790, 200, 'touch'));
    flush();
    expect(groupOf(m, 'files').views).toEqual(['notes', 'outline', 'files']);
  });

  it('a drag source takes no pan while a drag can start (`data-msui-drags`); a drag takes the touch’s moves', () => {
    vi.useFakeTimers();
    const m = mount();
    const root = m.q('[data-msui-shell]')!;
    expect(root.hasAttribute('data-msui-drags')).toBe(true);
    m.shell.locked.set(true);
    flush();
    expect(root.hasAttribute('data-msui-drags')).toBe(false);
    m.shell.locked.set(false);
    flush();
    const t = tab(m, 'Files');
    const touchmove = () => {
      const e = new Event('touchmove', { bubbles: true, cancelable: true });
      t.dispatchEvent(e);
      return e.defaultPrevented;
    };
    // Before the long press a move is the strip's scroll; once the drag started, the drag's.
    t.dispatchEvent(pointer('pointerdown', 40, 16, 'touch'));
    expect(touchmove()).toBe(false);
    vi.advanceTimersByTime(500);
    expect(overlay(m).hidden).toBe(false);
    expect(touchmove()).toBe(true);
    t.dispatchEvent(pointer('pointerup', 40, 16, 'touch'));
    flush();
    expect(touchmove()).toBe(false);
  });

  it('a long press is the drag’s, not a menu: contextmenu near 500 ms swallowed; the drop runs no menu row', () => {
    vi.useFakeTimers();
    const m = mount();
    const t = tab(m, 'Files');
    const menu = () => {
      const e = new MouseEvent('contextmenu', { bubbles: true, cancelable: true, clientX: 40, clientY: 16 });
      t.dispatchEvent(e);
      flush();
      return e.defaultPrevented;
    };
    t.dispatchEvent(pointer('pointerdown', 40, 16, 'touch'));
    vi.advanceTimersByTime(490);
    expect(menu()).toBe(true);
    vi.advanceTimersByTime(10);
    expect(overlay(m).hidden).toBe(false);
    expect(menu()).toBe(true);
    expect(document.querySelector('[role="menu"]')).toBeNull();
    t.dispatchEvent(pointer('pointermove', 790, 200, 'touch'));
    t.dispatchEvent(pointer('pointerup', 790, 200, 'touch'));
    flush();
    expect(groupOf(m, 'files').views).toEqual(['notes', 'outline', 'files']);
    expect(document.querySelector('[role="menu"]')).toBeNull();
  });
});

describe('dock-drag: the drag’s chunk loads on the first press', () => {
  // Real timers (the blocks above fake them): the chunk's load is a real import. The chunk is forgotten for these
  // tests and loaded again after, as the next file's tests find it.
  beforeEach(() => {
    vi.useRealTimers();
  });
  afterEach(async () => {
    await dockLoader.load();
  });

  const settle = async () => {
    for (let i = 0; i < 5; i++) await Promise.resolve();
    await new Promise((r) => setTimeout(r, 0));
  };

  it('loads nothing until a press on a drag source, then once however many presses', async () => {
    dockLoader.reset();
    const m = mount();
    expect(dockLoader.started).toBe(false);
    // a press away from the sources starts nothing
    m.main().dispatchEvent(pointer('pointerdown', 400, 300));
    expect(dockLoader.started).toBe(false);
    tab(m, 'Files').dispatchEvent(pointer('pointerdown', 40, 16));
    expect(dockLoader.started).toBe(true);
    tab(m, 'Files').dispatchEvent(pointer('pointerup', 40, 16));
    tab(m, 'Properties').dispatchEvent(pointer('pointerdown', 130, 16));
    await settle();
    expect(dockLoader.loads).toBe(1);
    expect(dockLoader.module).toBeDefined();
  });

  it('a drag past the slop before the chunk arrived waits for it, starts at the last place and drops there', async () => {
    dockLoader.reset();
    const m = mount();
    const t = tab(m, 'Files');
    t.dispatchEvent(pointer('pointerdown', 40, 16));
    t.dispatchEvent(pointer('pointermove', 46, 18));
    // more moves while it waits: the last one counts
    t.dispatchEvent(pointer('pointermove', 500, 100));
    t.dispatchEvent(pointer('pointermove', 790, 200));
    t.dispatchEvent(pointer('pointerup', 790, 200));
    const click = new MouseEvent('click', { bubbles: true, cancelable: true });
    t.dispatchEvent(click);
    // its release's click is the drag's, not the tab's
    expect(click.defaultPrevented).toBe(true);
    await settle();
    flush();
    expect(groupOf(m, 'files').views).toEqual(['notes', 'outline', 'files']);
    expect(status(m)).toBe('Moved Files: Join Notes');
  });

  it('Escape cancels a drag still waiting for the chunk: nothing moves', async () => {
    dockLoader.reset();
    const m = mount();
    const before = m.shell.layout.value;
    const t = tab(m, 'Files');
    t.dispatchEvent(pointer('pointerdown', 40, 16));
    t.dispatchEvent(pointer('pointermove', 46, 18));
    window.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true, cancelable: true }));
    await settle();
    t.dispatchEvent(pointer('pointerup', 790, 200));
    flush();
    expect(m.shell.layout.value).toBe(before);
    expect(status(m)).toBe('Move cancelled');
    expect(overlay(m)?.hidden ?? true).toBe(true);
  });
});
