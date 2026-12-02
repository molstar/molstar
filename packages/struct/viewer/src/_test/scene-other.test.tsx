// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Scene's other rows (viewer › Scene › Other rows; viewer › Places, Scene other row), over a real plugin and the real
// shell with two extensions: the stand-in (`when` a state, a line, an eye, an Open, a body with a debounced edit) and
// the marker (a row and a body only), live in one tree. The row's chrome is the viewer's, its content the extension's:
// shown only while `when` holds (EC-222), asked again as its state changes (EC-40), busy while its command runs, Open,
// a double-click and the inspector's primary action running `opens` (Enter picks only), a pending edit cancelled as the body
// unmounts (its row unpicked) or the structure goes (EC-224); the inspector's body right under its pinned row, no fold; a lazy part's stub row before its chunk loads.

import { until as waitUntil } from '@molstar/test-harness/wait';
import { afterAll, afterEach, beforeAll, describe, expect, it, vi } from 'vitest';
import { domView, flush, flushFrame } from '@molstar/ui/dom';
import { railGroup } from '@molstar/ui/shell/layout';
import type { StructPlugin } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { testStructPlugin } from '@molstar/struct-plugin/testing';
import { DefaultStructViewerSpec, type SceneOtherRowContext, type StructViewerSpec, UnitCellRow } from '../index.js';
import { key, load1cbs, microtasks, mountViewer } from './fixture.js';
import {
  lazyMarker,
  markerViews,
  type StandInLog,
  type StandInSwitches,
  standInExtension,
  standInOtherRow,
  standInSwitches,
} from './stand-in.js';

const log: StandInLog = { pings: [] };
const lazy = lazyMarker();
let plugin: StructPlugin;
let lazyPlugin: StructPlugin;
beforeAll(async () => {
  const features = DefaultStructPluginSpec().features;
  plugin = await testStructPlugin({
    features,
    replace: true,
    extensions: [standInExtension(log), { id: 'marker', title: 'Marker' }],
  });
  lazyPlugin = await testStructPlugin({ features, replace: true, extensions: [lazy.plugin] });
});
afterAll(async () => {
  await plugin?.dispose();
  await lazyPlugin?.dispose();
});

type Mounted = Awaited<ReturnType<typeof mountViewer>>;
let m: Mounted | undefined;
afterEach(async () => {
  await m?.close();
  m = undefined;
  log.pings.length = 0;
  log.gate = undefined;
  for (const p of [plugin, lazyPlugin]) {
    await p.commands.run('session.clear', { confirm: true });
    await p.settle();
  }
});

let on: StandInSwitches;
async function open(p = plugin, spec: Partial<StructViewerSpec> = {}) {
  await load1cbs(p);
  on = standInSwitches();
  const d = DefaultStructViewerSpec();
  m = await mountViewer(p, {
    ...d,
    extensions: p === plugin ? [{ id: 'stand', places: [standInOtherRow(on)] }, markerViews()] : [],
    ...spec,
  });
  await m.viewer.run('view.open', { view: 'scene' });
  await settle();
  // the structure's Extras group is open by itself (viewer › Scene › Extras)
  expect(rowOf(`${structure(p)}/other`).getAttribute('aria-expanded')).toBe('true');
  return m;
}

const settle = async () => {
  await m!.viewer.settle();
  await microtasks();
};
const structure = (p = plugin) => p.models.scene.roots.value.find((n) => n.kind === 'structure')!.id;
const scene = () => m!.el.querySelector('[data-msui-view="core.tab.scene"]') as HTMLElement;
const rowOf = (key: string) =>
  scene().querySelector(`[data-scene-key="${key}"]`)?.closest<HTMLElement>('[role="treeitem"]') as HTMLElement;
const placeRow = (id: string, p = plugin) => rowOf(`${structure(p)}/place:${id}`);
const inspector = () => scene().querySelector('[data-scene-inspector]') as HTMLElement;
const button = (root: HTMLElement, name: string) =>
  [...root.querySelectorAll<HTMLButtonElement>('button')].find(
    (b) => b.getAttribute('aria-label') === name || b.title === name || b.textContent?.trim() === name,
  );
const click = async (el: HTMLElement) => {
  el.click();
  flush();
  await settle();
};
const pings = () => log.pings.map((p) => (p as { on: string }).on);

describe("Scene's other rows", () => {
  it("two extensions' rows in the structure's Other group: the row's chrome the viewer's, its content theirs", async () => {
    await open();
    const stand = placeRow('stand.row.other');
    const marker = placeRow('marker.row.main');
    expect(stand.textContent).toContain('Stand-in row');
    expect(stand.textContent).toContain('2 marks');
    expect(button(stand, 'Open the stand-in plot')).toBeTruthy();
    expect(button(stand, 'Show or hide Stand-in row')).toBeTruthy();
    expect(marker.textContent).toContain('Marker');
    expect(marker.textContent).toContain('one mark');
    // no eye and no Open where the extension gives none
    expect(marker.querySelectorAll('button')).toHaveLength(0);
    // the eye's column (ui's RowMore): an Extras row without a "…" keeps its slot after the eye, as a row with one
    // (the structure's) has it, so every eye lines up
    const slot = (row: HTMLElement) => [...row.querySelectorAll<HTMLElement>('[data-row-more]')];
    const withMenu = [...scene().querySelectorAll<HTMLElement>('[role="treeitem"]')].find((r) =>
      slot(r)[0]?.querySelector('button[aria-haspopup="menu"]'),
    )!;
    expect(withMenu, 'a row with a "…"').toBeTruthy();
    for (const row of [stand, withMenu]) {
      expect(slot(row)).toHaveLength(1);
      const eye = [...row.querySelectorAll('button')].find((b) =>
        b.getAttribute('aria-label')?.startsWith('Show or hide'),
      );
      // the slot follows the eye in the trailing order
      expect(eye!.compareDocumentPosition(slot(row)[0]) & Node.DOCUMENT_POSITION_FOLLOWING).toBeTruthy();
    }
    expect(slot(stand)[0].querySelector('button')).toBeNull();
    // the line follows its state
    on.line.set('3 marks');
    flush();
    expect(placeRow('stand.row.other').textContent).toContain('3 marks');
  });

  it('the group is Extras; a crystal structure gets a Unit cell row, off until its eye, the cell made by `structure.show-unit-cell` (viewer › Scene › Extras)', async () => {
    await open(plugin);
    expect(rowOf(`${structure()}/other`).textContent).toContain('Extras');
    expect(rowOf(`${structure()}/other`).textContent).not.toContain('Other');
    // the Unit cell's part is a lazy chunk: waited on, a busy machine's budget (a wait is a generous budget: CI is slower than a laptop)
    await waitUntil(
      async () => {
        await settle();
        expect(placeRow('core.other.unit-cell')).toBeTruthy();
      },
      { timeout: 60_000, interval: 5 },
    );
    const cell = placeRow('core.other.unit-cell');
    expect(cell.textContent).toContain('Unit cell');
    expect(cell.textContent).toContain('P 21 21 21');
    expect(plugin.models.scene.roots.value.some((n) => n.kind === 'shape')).toBe(false);
    await click(button(cell, 'Show or hide Unit cell')!);
    expect(plugin.models.scene.roots.value.some((n) => n.kind === 'shape' && n.visible)).toBe(true);
    // the row owns the cell: Shapes does not list it again
    expect(scene().querySelector('[data-scene-key="section:shapes"]')).toBeNull();
    // picked, its inspector: v5's properties of the cell, read as it is (Opacity, Quality, Ref, Attachment; Advanced)
    await click(placeRow('core.other.unit-cell'));
    await waitUntil(
      async () => {
        await settle();
        expect(inspector().querySelector('[data-unit-cell-form]')).toBeTruthy();
      },
      { timeout: 60_000, interval: 5 },
    );
    const form = inspector().querySelector('[data-unit-cell-form]') as HTMLElement;
    for (const label of ['Opacity', 'Quality', 'Ref', 'Attachment', 'Advanced'])
      expect(form.textContent).toContain(label);
    // an edit elsewhere (an undo, a script) is read into the form
    const cellId = plugin.models.scene.roots.value.find((n) => n.kind === 'shape')!.id;
    await plugin.commands.run('structure.update-unit-cell', { ref: cellId, path: 'attachment', value: 'center' });

    await settle();
    expect((inspector().querySelector('[data-unit-cell-form]') as HTMLElement).textContent).toContain('Center');
    // Opacity dragged: one transaction (the cell's param, live), one step at the release, its slider never reloaded
    const range = () => inspector().querySelector<HTMLInputElement>('[data-unit-cell-form] input[type=range]')!;
    const slider = range();
    const steps = plugin.models.history.steps.value.length;
    slider.dispatchEvent(new Event('pointerdown', { bubbles: true }));
    for (const v of ['0.8', '0.6', '0.4']) {
      slider.value = v;
      slider.dispatchEvent(new Event('input', { bubbles: true }));
      flushFrame();
      await settle();
      expect(range()).toBe(slider);
      expect(slider.value).toBe(v);
    }
    slider.dispatchEvent(new Event('pointerup', { bubbles: true }));
    slider.dispatchEvent(new Event('change', { bubbles: true }));
    await plugin.commands.transactions.idle();
    await settle();
    expect(plugin.models.scene.get(cellId) && (await alphaOf(cellId))).toBe(0.4);
    expect(plugin.models.history.steps.value.length).toBe(steps + 1);
    await click(button(placeRow('core.other.unit-cell'), 'Show or hide Unit cell')!);
    expect(plugin.models.scene.roots.value.some((n) => n.kind === 'shape' && n.visible)).toBe(false);
    // hidden, the cell is kept (its properties with it): the row's ⋯ › Remove takes it away, and the ⋯ with it
    const more = () => button(placeRow('core.other.unit-cell'), 'More for Unit cell');
    const hasMore = () => !!more() && !more()!.hidden;
    expect(hasMore()).toBe(true);
    await click(more()!);
    const remove = [...m!.el.querySelectorAll<HTMLElement>('[role="menuitem"]')].find(
      (e) => e.textContent?.trim() === 'Remove',
    )!;
    await click(remove);
    expect(plugin.models.scene.roots.value.some((n) => n.kind === 'shape')).toBe(false);
    expect(hasMore()).toBe(false);
  });

  it('EC-222, EC-40: not shown while `when` is false, shown again when its outside state turns', async () => {
    await open();
    on.other.set(false);
    await settle();
    expect(placeRow('stand.row.other')).toBeFalsy();
    expect(placeRow('marker.row.main')).toBeTruthy();
    on.other.set(true);
    await settle();
    expect(placeRow('stand.row.other')).toBeTruthy();
  });

  it("the eye and Open run their commands; busy while one runs (the eye's spinner, the row aria-busy, a spinner in Open's place), then not", async () => {
    await open();
    let release!: () => void;
    log.gate = new Promise<void>((r) => (release = r));
    const row = placeRow('stand.row.other');
    const eye = () => button(row, 'Show or hide Stand-in row')!;
    // the command waits on the gate: no settle until it is released (the plugin's settle waits for it)
    button(row, 'Open the stand-in plot')!.click();
    await microtasks();
    try {
      expect(pings()).toEqual(['open']);
      // one row pattern (ui's `Pending`, styles §8.5): the eye shows the spinner, disabled; the row says it
      expect(row.getAttribute('aria-busy')).toBe('true');
      expect(eye().getAttribute('aria-busy')).toBe('true');
      expect(eye().getAttribute('aria-disabled')).toBe('true');
      expect(eye().querySelector('.msui-button-spin')).toBeTruthy();
      expect(button(row, 'Open the stand-in plot')).toBeUndefined();
    } finally {
      release();
    }
    await settle();
    expect(row.hasAttribute('aria-busy')).toBe(false);
    expect(eye().hasAttribute('aria-disabled')).toBe(false);
    expect(eye().querySelector('.msui-button-spin')).toBeNull();
    expect(button(row, 'Open the stand-in plot')).toBeTruthy();
    log.gate = undefined;
    on.eye.set(true);
    await click(button(row, 'Show or hide Stand-in row')!);
    expect(pings()).toEqual(['open', 'eye:false']);
  });

  it('a double-click opens it, Enter picks it only; picked, the inspector: the row, its body, the primary action', async () => {
    await open();
    const row = placeRow('stand.row.other');
    row.dispatchEvent(new MouseEvent('dblclick', { bubbles: true }));
    await settle();
    key(row, 'Enter');
    await settle();
    expect(pings()).toEqual(['open']);
    // Enter is the keyboard's pick (Space is the eye, ui's tree §1): picked, not opened
    expect(row.getAttribute('aria-selected')).toBe('true');
    const i = inspector();
    expect(i.textContent).toContain('Stand-in row');
    expect(i.querySelector('[data-struct-other-body="stand.row.other"] [data-stand]')).toBeTruthy();
    await click(
      button(i, 'Open the stand-in plot') ??
        [...i.querySelectorAll<HTMLButtonElement>('button')].find((b) =>
          b.textContent?.includes('Open the stand-in plot'),
        )!,
    );
    expect(pings()).toEqual(['open', 'open']);
    // the marker's body: its own content, no primary action
    await click(placeRow('marker.row.main'));
    expect(inspector().querySelector('[data-marker="body"]')).toBeTruthy();
    expect(inspector().textContent).not.toContain('Open the');
  });

  it("every extension row's inspector: the body right under the pinned row, no second fold titled with its label", async () => {
    await open();
    for (const [id, label, body] of [
      ['stand.row.other', 'Stand-in row', '[data-stand]'],
      ['marker.row.main', 'Marker', '[data-marker="body"]'],
    ] as const) {
      await click(placeRow(id));
      const i = inspector();
      expect(i.querySelector(`[data-struct-other-body="${id}"] ${body}`), id).toBeTruthy();
      // no fold in the inspector: neither a toggle nor a title with the row's label but the pinned row's own
      expect(i.querySelector('[aria-expanded]'), id).toBeNull();
      const titled = [...i.querySelectorAll<HTMLElement>('*')].filter(
        (e) => e.childElementCount === 0 && e.textContent?.trim() === label,
      );
      expect(titled, id).toHaveLength(1);
    }
  });

  it('EC-224: an edit pending when the body unmounts (its row unpicked) is cancelled; one left alone runs once', async () => {
    await open();
    await click(placeRow('stand.row.other'));
    const edit = () => inspector().querySelector<HTMLButtonElement>('[data-stand] button')!;
    vi.useFakeTimers({ toFake: ['setTimeout', 'clearTimeout'] });
    try {
      edit().click();
      edit().click();
      vi.advanceTimersByTime(100);
      expect(pings()).toEqual(['edit']);
      edit().click();
      // the row unpicked: the body unmounts, its pending edit goes
      placeRow('stand.row.other').click();
      flush();
      expect(inspector().querySelector('[data-struct-other-body]')).toBeNull();
      vi.advanceTimersByTime(100);
      expect(pings()).toEqual(['edit']);
    } finally {
      vi.useRealTimers();
    }
  });

  it('EC-224: an edit pending when its structure goes is cancelled; the row goes, unpicked', async () => {
    await open();
    await click(placeRow('stand.row.other'));
    const s = structure();
    vi.useFakeTimers({ toFake: ['setTimeout', 'clearTimeout'] });
    try {
      inspector().querySelector<HTMLButtonElement>('[data-stand] button')!.click();
      await plugin.commands.run('structure.remove', { structure: s });
      vi.advanceTimersByTime(100);
    } finally {
      vi.useRealTimers();
    }
    await settle();
    expect(pings()).toEqual([]);
    expect(scene().querySelector(`[data-scene-key="${s}/place:stand.row.other"]`)).toBeNull();
    expect(inspector().textContent).toContain('Pick a row to see it here.');
  });

  it("a lazy extension's stub row before its chunk loads; picked, it loads, its row and body over the stub", async () => {
    let release!: () => void;
    const gate = new Promise<void>((r) => (release = r));
    const marker = lazyMarker({ viewer: gate });
    // the lazy plugin's own stub is `lazy.plugin`; its viewer part here waits for the gate
    await open(lazyPlugin, { extensions: [{ ...lazy.viewer, load: marker.viewer.load }] });
    const stub = placeRow('marker.row.main', lazyPlugin);
    expect(stub.textContent).toContain('Marker');
    expect(stub.textContent).toContain('Loads when opened');
    await click(stub);
    expect(inspector().textContent).toContain('Its extension is not loaded yet.');
    // the pick was its first use: its plugin part loads (awaited here), its viewer part waits on the gate
    expect(lazyPlugin.extensions.list.value.find((e) => e.id === 'marker')?.state).not.toBe('stub');
    expect(await lazyPlugin.extensions.load('marker')).toEqual({ ok: true });
    await settle();
    // the plugin part in, the viewer part not yet: the stub stays, picked, "Loading…"
    expect(placeRow('marker.row.main', lazyPlugin).textContent).toContain('Loading…');
    expect(inspector().textContent).toContain('Its extension is not loaded yet.');
    release();
    await settle();
    const row = placeRow('marker.row.main', lazyPlugin);
    expect(row.textContent).toContain('one mark');
    // still picked: its body over the stub (a second click would unpick it)
    expect(inspector().querySelector('[data-marker="body"]')).toBeTruthy();
  });

  it('a button whose command is not composed is not drawn; the eye asked once a row; an edit after unmount arms nothing', async () => {
    const row = standInOtherRow(standInSwitches());
    let asked = 0;
    const stray = {
      ...row,
      id: 'stand.row.stray',
      label: 'Stray',
      opens: { command: 'nobody.open', title: 'Open nobody' },
      eye: { ...row.eye!, shown: (o: never) => (asked++, row.eye!.shown(o)) },
    };
    await open(plugin, { extensions: [{ id: 'stand', places: [stray] }] });
    const r = placeRow('stand.row.stray');
    expect(button(r, 'Open nobody')).toBeUndefined();
    expect(button(r, 'Show or hide Stray')).toBeTruthy();
    await click(r);
    // the row and its inspector share one eye state
    expect(asked).toBe(1);
    expect(inspector().textContent).not.toContain('Open nobody');
    // the body's `edit` kept past its unmount (its button pressed once detached) arms nothing
    const b = inspector().querySelector<HTMLButtonElement>('[data-stand] button')!;
    vi.useFakeTimers({ toFake: ['setTimeout', 'clearTimeout'] });
    try {
      placeRow('stand.row.stray').click();
      flush();
      expect(inspector().querySelector('[data-struct-other-body]')).toBeNull();
      b.click();
      vi.advanceTimersByTime(1000);
      expect(pings()).toEqual([]);
    } finally {
      vi.useRealTimers();
    }
  });
});

// slice-2's find (fixes.md, "A click on a Scene row once closed the panel"): twice right after a load, on Other and on
// Sequence, a person's click folded the rail's panel; a click by ref did not. Not reproduced in the app (SCENE-FIX):
// this guards the path with a pointer's whole sequence, in the order a browser sends it, the instant the rows appear.
describe('A click on a Scene row right after a load', () => {
  const Pointer: typeof MouseEvent = (globalThis as { PointerEvent?: typeof MouseEvent }).PointerEvent ?? MouseEvent;
  const press = (el: HTMLElement, detail = 1) => {
    const r = el.getBoundingClientRect();
    const at = { bubbles: true, cancelable: true, composed: true, clientX: r.left + 40, clientY: r.top + 4, detail };
    el.dispatchEvent(new Pointer('pointerover', at));
    el.dispatchEvent(new Pointer('pointerdown', { ...at, buttons: 1 }));
    el.dispatchEvent(new MouseEvent('mousedown', { ...at, buttons: 1 }));
    el.closest<HTMLElement>('[tabindex]')?.focus();
    el.dispatchEvent(new Pointer('pointerup', at));
    el.dispatchEvent(new MouseEvent('mouseup', at));
    el.dispatchEvent(new MouseEvent('click', at));
    flush();
  };
  const twice = (el: HTMLElement) => {
    press(el, 1);
    press(el, 2);
    el.dispatchEvent(new MouseEvent('dblclick', { bubbles: true, cancelable: true, detail: 2 }));
    flush();
  };

  it('keeps the panel open on Scene: a click and a double-click on Other, Sequence and an other row', async () => {
    on = standInSwitches();
    m = await mountViewer(plugin, {
      ...DefaultStructViewerSpec(),
      extensions: [{ id: 'stand', places: [standInOtherRow(on)] }, markerViews()],
    });
    const { shell } = m.viewer;
    await m.viewer.run('view.open', { view: 'scene' });
    const rail = () => railGroup(shell.layout.value)!;
    expect(rail()).toMatchObject({ active: 'core.tab.scene' });
    // the load as Home's: not settled, the rows clicked as soon as they are drawn
    const loading = load1cbs(plugin);
    const drawn = () => {
      const s = plugin.models.scene.roots.value.find((n) => n.kind === 'structure')?.id;
      return s && rowOf(`${s}/other`) && rowOf(`${s}/sequence`) ? s : undefined;
    };
    // no clock: the structure's node followed as it comes, then the tree's own microtask pass drawn
    const until = <T,>(
      state: { readonly value: T; subscribe(f: (v: T) => void): { unsubscribe(): void } },
      ok: (v: T) => boolean,
    ) =>
      new Promise<void>((done) => {
        if (ok(state.value)) return done();
        const sub = state.subscribe((v) => {
          if (!ok(v)) return;
          queueMicrotask(() => sub.unsubscribe());
          done();
        });
      });
    await until(plugin.models.scene.roots, (roots) => roots.some((n) => n.kind === 'structure'));
    const first = plugin.models.scene.roots.value.find((n) => n.kind === 'structure')!.id;
    await until(plugin.models.scene.facts(first), (f) => f !== 'pending');
    await waitUntil(async () => {
      await microtasks();
      return !!drawn();
    });
    const s = drawn()!;
    expect(s).toBeTruthy();
    for (const k of [`${s}/other`, `${s}/sequence`]) {
      press(rowOf(k));
      expect(rail().collapsed, `a click on ${k}`).toBeFalsy();
      twice(rowOf(k));
      expect(rail().collapsed, `a double-click on ${k}`).toBeFalsy();
    }
    await loading;
    await settle();
    press(placeRow('marker.row.main'));
    twice(placeRow('marker.row.main'));
    await settle();
    expect(rail()).toMatchObject({ active: 'core.tab.scene' });
    expect(rail().collapsed).toBeFalsy();
  });
});

// viewer › Scene › Other rows: an extension's compact body under its row whenever the row shows (the row does not open:
// it keeps its icon); its controls' presses are theirs; one wait a row and command, shared with the inspector's body.
describe("An other row's compact body", () => {
  const compactRow = () => {
    const row = standInOtherRow(standInSwitches());
    return {
      ...row,
      compact: domView<SceneOtherRowContext>(({ ctx }) => {
        const host = document.createElement('span');
        const text = document.createElement('span');
        text.textContent = `Compact ${ctx.structure === structure() ? 'here' : 'elsewhere'}`;
        const b = document.createElement('button');
        b.type = 'button';
        b.textContent = 'Act';
        b.setAttribute('data-stand-compact', '');
        b.onclick = () => ctx.edit('stand.ping', { on: 'compact' }, 50);
        host.append(text, b);
        return host;
      }),
    };
  };
  const compact = () =>
    scene().querySelector('[data-struct-other-compact="stand.row.other"]')?.closest<HTMLElement>('[role="treeitem"]');
  const act = () => compact()!.querySelector<HTMLButtonElement>('[data-stand-compact]')!;
  const other = () => rowOf(`${structure()}/other`);

  it('under its row whenever it shows: the row keeps its icon and does not open; folded with the Other group', async () => {
    await open(plugin, { extensions: [{ id: 'stand', places: [compactRow()] }] });
    const row = placeRow('stand.row.other');
    expect(row.getAttribute('aria-expanded')).toBeNull();
    expect(row.querySelector('[data-tree-toggle]')).toBeNull();
    expect(compact()!.textContent).toContain('Compact here');
    expect(compact()!.getAttribute('aria-level')).toBe(String(Number(row.getAttribute('aria-level')) + 1));
    await click(other()!.querySelector<HTMLElement>('[data-tree-toggle]')!);
    expect(compact()).toBeFalsy();
    await click(other()!.querySelector<HTMLElement>('[data-tree-toggle]')!);
    expect(compact()).toBeTruthy();
  });

  it("a press on its control is the control's (nothing picked); a press on its text picks its row", async () => {
    await open(plugin, { extensions: [{ id: 'stand', places: [compactRow()] }] });
    // the control's edit waits 50 ms: on a clock of the test's, never one a slow settle outlasts
    vi.useFakeTimers({ toFake: ['setTimeout', 'clearTimeout'] });
    try {
      act().click();
      flush();
      expect(placeRow('stand.row.other').getAttribute('aria-selected')).toBe('false');
      act().dispatchEvent(new MouseEvent('dblclick', { bubbles: true }));
      flush();
      // the timers run: the control's own edit is the only run (a double-click on it opens nothing)
      vi.advanceTimersByTime(100);
      flush();
      expect(pings()).toEqual(['compact']);
    } finally {
      vi.useRealTimers();
    }
    await click(compact()!.querySelector<HTMLElement>('span > span')!);
    expect(placeRow('stand.row.other').getAttribute('aria-selected')).toBe('true');
    expect(inspector().querySelector('[data-struct-other-body="stand.row.other"] [data-stand]')).toBeTruthy();
  });

  it("one wait a row and command, shared with the inspector's body: two bodies' edits run once", async () => {
    await open(plugin, { extensions: [{ id: 'stand', places: [compactRow()] }] });
    await click(placeRow('stand.row.other'));
    const inBody = () => inspector().querySelector<HTMLButtonElement>('[data-stand] button')!;
    vi.useFakeTimers({ toFake: ['setTimeout', 'clearTimeout'] });
    try {
      act().click();
      inBody().click();
      vi.advanceTimersByTime(100);
      // the inspector's call came last: its args run, once
      expect(pings()).toEqual(['edit']);
    } finally {
      vi.useRealTimers();
    }
  });

  it('EC-224: an edit pending as its Other group folds is cancelled; one left alone runs once', async () => {
    await open(plugin, { extensions: [{ id: 'stand', places: [compactRow()] }] });
    vi.useFakeTimers({ toFake: ['setTimeout', 'clearTimeout'] });
    try {
      act().click();
      act().click();
      vi.advanceTimersByTime(100);
      expect(pings()).toEqual(['compact']);
      act().click();
      other()!.querySelector<HTMLElement>('[data-tree-toggle]')!.click();
      flush();
      expect(compact()).toBeFalsy();
      vi.advanceTimersByTime(100);
      expect(pings()).toEqual(['compact']);
    } finally {
      vi.useRealTimers();
    }
  });

  it('a row without one has none under it', async () => {
    await open();
    expect(placeRow('stand.row.other').getAttribute('aria-expanded')).toBeNull();
    expect(compact()).toBeFalsy();
  });
});

/** A unit cell node's opacity as its cell has it. */
async function alphaOf(id: string): Promise<number> {
  const r = await plugin.commands.run('scene.read-node', { node: id, committed: true });
  return ((r as { value?: { params: { alpha: number } } }).value?.params.alpha ?? Number.NaN) as number;
}
