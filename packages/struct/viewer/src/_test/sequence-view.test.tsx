// @vitest-environment jsdom
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { listHeight } from '@molstar/ui/components/virtual-list/virtual-list';
import { until } from '@molstar/test-harness/wait';
import { afterAll, afterEach, beforeAll, describe, expect, it, vi } from 'vitest';
import { BandMaxShare, findView, type ShellLayout } from '@molstar/ui/shell/layout';
import { flush } from '@molstar/ui/dom';
import { styleText } from '@molstar/ui/styles/registry';
import type { StructPlugin } from '@molstar/struct-plugin';
import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { inkProperties, LegendRowPx } from '../views/sequence/band-view.js';
import { loadGroupInspectors, loadSequenceBand, mountSequenceBand } from '../views/sequence/sequence-band.js';
import { sequenceMenu } from '../views/sequence/sequence-menu.js';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { testStructPlugin } from '@molstar/struct-plugin/testing';
import { crowdedCif, defaultPlugin, holdStyles, key, load1cbs, microtasks, mountViewer } from './fixture.js';

// The sequence band and the Sequence node's inspector in the viewer (viewer › Sequence): the band a pane of the split
// stage above the canvas (no header), Seq*'s canvas in it, gone with no band to show (EC-124); the Sequence row's
// inspector in Scene, its chains' checklist virtual over 1,000 chains, searched by chain id; `mountSequenceBand`.

holdStyles();

let plugin: StructPlugin;
beforeAll(async () => {
  plugin = await defaultPlugin();
  await Promise.all([loadSequenceBand(), loadGroupInspectors()]);
});
afterAll(async () => {
  await plugin?.dispose();
});

// jsdom has no canvas: a context that draws nothing for the band (Seq*'s canvas asks for one a canvas)
const stubCanvas = () => {
  // every method answers the context again (a gradient, a pattern), text measures a fixed width
  const ctx: object = new Proxy(
    {},
    {
      get: (_t, k) =>
        k === 'measureText' ? () => ({ width: 6, actualBoundingBoxAscent: 8, actualBoundingBoxDescent: 2 }) : () => ctx,
      set: () => true,
    },
  );
  // the band's canvases only: the rest keep jsdom's none (the glass mark draws nothing then)
  vi.spyOn(HTMLCanvasElement.prototype, 'getContext').mockImplementation(function (this: HTMLCanvasElement) {
    // (a lens's are made before they are put there)
    return (this.closest('[data-struct-sequence-band], .seq-lens-view') ? ctx : null) as never;
  });
};

type Mounted = Awaited<ReturnType<typeof mountViewer>>;
let m: Mounted | undefined;
afterEach(async () => {
  await m?.close();
  m = undefined;
  await plugin.commands.run('session.clear', { confirm: true });
  await plugin.settle();
});

const settle = async () => {
  await (m ? m.viewer.settle() : plugin.settle());
  await microtasks();
};
const band = () => m!.el.querySelector<HTMLElement>('[data-msui-view="core.top.sequence"]');
/** The band's size as the shell draws it now (its content's, capped, or the size the person keeps). */
const drawn = () => m!.viewer.shell.bands.boxOf('core.top.sequence')?.size;
const scene = () => m!.el.querySelector('[data-msui-view="core.tab.scene"]') as HTMLElement;
const sequenceRow = () =>
  [...scene().querySelectorAll<HTMLElement>('[role="treeitem"]')].find((r) => r.textContent?.startsWith('Sequence'))!;
const inspector = () => scene().querySelector('[data-scene-inspector]') as HTMLElement;

describe('the band’s menus', () => {
  const rowsOf = () => [...document.querySelectorAll('[role="menu"] [data-menu-row]')];
  const labels = () => rowsOf().map((r) => r.firstElementChild?.nextElementSibling?.textContent || r.textContent);
  const close = () =>
    document
      .querySelector('[role="menu"]')
      ?.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true }));
  const canvas = () => band()!.querySelector<HTMLElement>('[role="application"]')!;
  const open = async () => {
    stubCanvas();
    await load1cbs(plugin);
    m = await mountViewer(plugin, {
      add: [{ place: 'sequence-menu', id: 'my.row', label: 'Mine', run() {} }],
    } as never);
    await settle();
    await settle();
  };
  const right = () =>
    canvas().dispatchEvent(new MouseEvent('contextmenu', { bubbles: true, cancelable: true, clientX: 9, clientY: 7 }));

  it('off a letter: the whole sequence, its Scene row’s actions, a host’s; on one, the residue’s', async () => {
    await open();
    const at = vi.spyOn(plugin.models.sequence, 'targetAt').mockReturnValue(undefined);
    expect(right()).toBe(false);
    expect(at).toHaveBeenCalledWith(9, 7);
    expect(document.querySelector('[role="menu"]')?.getAttribute('aria-label')).toBe('Sequence');
    expect(labels().join()).toMatch(/Show the whole sequence.*Add track.*Style/);
    close();
    at.mockReturnValue({ target: { select: { address: 'A:12' } }, label: 'SER 12 | A' });
    right();
    expect(document.querySelector('[role="menu"]')?.getAttribute('aria-label')).toBe('SER 12 · Chain A');
    expect(labels().join()).toMatch(/Focus.*Show surroundings.*Select/);
    expect(labels().join()).not.toContain('Show the whole sequence');
    expect(labels().join()).toContain('Mine');
    close();
    // zoomed in, the way back is on a letter too
    vi.spyOn(plugin.models.sequence, 'zoomed', 'get').mockReturnValue(true);
    right();
    const rows = rowsOf();
    const more = rows.at(-1) as HTMLElement;
    if (more.getAttribute('aria-haspopup')) more.click();
    expect(labels().join()).toContain('Show the whole sequence');
    close();
  });

  it('a press on it that closes a menu does nothing else', async () => {
    await open();
    await plugin.commands.run('selection.set-mode', { mode: 'select' });
    await plugin.commands.run('selection.set', { target: 'A:12' });
    const at = { bubbles: true, cancelable: true, clientX: 9, clientY: 7, button: 0, detail: 1 };
    const click = async () => {
      canvas().dispatchEvent(new PointerEvent('pointerdown', at));
      canvas().dispatchEvent(new PointerEvent('pointerup', at));
      canvas().dispatchEvent(new MouseEvent('click', at));
      await settle();
    };
    right();
    expect(rowsOf().length).toBeGreaterThan(0);
    await click();
    expect(rowsOf()).toHaveLength(0);
    expect(plugin.models.selection.summary.value.empty).toBe(false);
    await click();
    expect(plugin.models.selection.summary.value.empty).toBe(true);
    await plugin.commands.run('selection.set-mode', { mode: 'interact' });
  });

  it('the menu key with something selected: the selection’s', async () => {
    await open();
    await plugin.commands.run('selection.set', { target: 'A:12-14' });
    canvas().dispatchEvent(
      new KeyboardEvent('keydown', { key: 'F10', shiftKey: true, bubbles: true, cancelable: true }),
    );
    expect(document.querySelector('[role="menu"]')?.getAttribute('aria-label')).toBe(
      plugin.models.selection.summary.value.label,
    );
    close();
    await plugin.commands.run('selection.clear');
  });

  it('the menu key; a finger held, unless the lens has it', async () => {
    await open();
    vi.spyOn(plugin.models.sequence, 'targetAt').mockReturnValue(undefined);
    canvas().dispatchEvent(
      new KeyboardEvent('keydown', { key: 'F10', shiftKey: true, bubbles: true, cancelable: true }),
    );
    expect(rowsOf().length).toBeGreaterThan(3);
    close();
    const hold = () => {
      vi.useFakeTimers({ toFake: ['setTimeout', 'clearTimeout'] });
      const e = { clientX: 5, clientY: 5, pointerType: 'touch', isPrimary: true, bubbles: true };
      canvas().dispatchEvent(new PointerEvent('pointerdown', e));
      vi.advanceTimersByTime(600);
      canvas().dispatchEvent(new PointerEvent('pointerup', e));
      vi.useRealTimers();
      const opened = rowsOf().length > 0;
      close();
      return opened;
    };
    await plugin.commands.run('sequence.set-lens', { on: false });
    expect(hold()).toBe(true);
    await plugin.commands.run('sequence.set-lens', { on: true });
    expect(hold()).toBe(false);
  });
});

describe('the band', () => {
  it("a pane of the split stage above the canvas, Seq*'s canvas in it, no header; gone with chains none", async () => {
    stubCanvas();
    // the brush is registered asynchronously after the mount: waited for by its promise, not by timing
    const extend = vi.spyOn(await plugin.models.sequence.viewer(), 'extend');
    m = await mountViewer(plugin);
    expect(findView(m.viewer.shell.layout.value, 'core.top.sequence')).toBeUndefined();
    await load1cbs(plugin);
    await settle();
    // above the content in the main area's region (shell §2.1, `top: split`)
    const place = findView(m.viewer.shell.layout.value, 'core.top.sequence');
    expect(place).toBeDefined();
    await settle();
    const pane = band()!;
    expect(pane).not.toBeNull();
    expect(
      pane.querySelector('[data-struct-sequence-band] [role="application"][aria-label="Sequence view"]'),
    ).not.toBeNull();
    // no head and no controls of its own: the canvas stack only
    expect(pane.querySelector('[data-struct-sequence-band] button')).toBeNull();
    // on the canvas's ink: its color under the view, the tracks' wells tinted from it (no card of its own), its theme
    const el = pane.querySelector<HTMLElement>('[data-struct-sequence-band]')!;
    const ink = m.viewer.stage.ink.value;
    expect(el.style.getPropertyValue('--msui-bg')).toBe(ink.color);
    expect(el.style.getPropertyValue('--seq-track')).toBe(inkProperties(ink)['--seq-track']);
    expect(el.getAttribute('data-msui-theme')).toBe(ink.theme);
    // its pane one background, the band's, however tall it is resized: the stylesheet's rule grows it to fill, never shrinks
    expect(styleText()).toMatch(/\[data-struct-sequence-band\] \{[^}]*flex: 1 0 auto;/);
    // what outgrows it scrolls by the one bar, in a gutter of its own (never over a letter), the wheel going on at its end
    expect({ ...el.querySelector<HTMLElement>(':scope > [data-axis]')!.dataset }).toMatchObject({
      gutter: '',
      chain: '',
    });
    expect(styleText()).not.toMatch(/\[data-struct-sequence-band\] \{[^}]*overflow-y: auto/);
    // the ruler's rail is the band's brush: the navigator behavior on the plugin's viewer while the band is mounted
    const seq = await plugin.models.sequence.viewer();
    await until(async () => {
      await microtasks();
      return !!extend.mock.results.length;
    });
    await extend.mock.results[0].value;
    extend.mockRestore();
    expect(seq.behaviors.has('navigator')).toBe(true);
    // the legend's row under the tracks: off by default (the author: legends off by default), on while Legend is on
    const legend = () => el.querySelector<HTMLElement>('[data-struct-sequence-legend]')!;
    expect(plugin.models.sequence.legend.value).toBe(false);
    expect(legend().childElementCount).toBe(0);
    await m.viewer.run('sequence.set-legend', { visible: true });
    await settle();
    expect(legend().childElementCount).toBeGreaterThan(0);
    await m.viewer.run('sequence.set-legend', { visible: false });
    await settle();
    expect(legend().childElementCount).toBe(0);
    // the lens's row under them, only while the lens is on and placed there
    const lens = () => el.querySelector<HTMLElement>('[data-struct-sequence-lens]')!;
    expect([lens().hidden, seq.commands.some((c) => c.id === 'lens.pin')]).toEqual([true, true]);
    await m.viewer.run('sequence.set-lens', { place: 'under' });
    await settle();
    expect(lens().hidden).toBe(false);
    // lines of text are read as they are
    await m.viewer.run('sequence.set-style', { style: 'text' });
    expect(lens().hidden).toBe(true);
    await m.viewer.run('sequence.set-style', { style: 'tracks' });
    expect(lens().hidden).toBe(false);
    await m.viewer.run('sequence.set-lens', { place: 'pointer' });
    await settle();
    expect(lens().hidden).toBe(true);
    await m.viewer.run('sequence.set-chains', { chains: [] });
    await settle();
    expect(findView(m.viewer.shell.layout.value, 'core.top.sequence')).toBeUndefined();
    // the band gone: its brush with it
    expect(seq.behaviors.has('navigator')).toBe(false);
    await m.viewer.run('history.undo');
    await settle();
    expect(findView(m.viewer.shell.layout.value, 'core.top.sequence')).toBeDefined();
  });

  it('pushes the canvas: the stage starts below it (nothing framed under it); folded, its button heads the top-right column', async () => {
    stubCanvas();
    m = await mountViewer(plugin);
    m.viewer.shell.setArea(1000, 900);
    await load1cbs(plugin);
    await settle();
    const shell = m.viewer.shell;
    const size = shell.bands.boxOf('core.top.sequence')!.size;
    expect(size).toBeGreaterThan(0);
    const stage = m.el.querySelector<HTMLElement>('[data-msui-stage]')!;
    // pushing the canvas: the content's box starts below it, so the stage needs no inset past it
    expect(shell.bands.modeOf('core.top.sequence')).toBe('push');
    expect(shell.contentRect.value.y).toBe(size);
    expect(stage.style.getPropertyValue('--msui-stage-inset-top') || '0px').toBe('0px');
    shell.bands.fold('core.top.sequence', true);
    await settle();
    expect(shell.contentRect.value.y).toBe(0);
    const column = stage.querySelector('[data-msui-stage-top-right]')!;
    const button = column.querySelector('[data-band-fold="unfold"] button')!;
    expect(button.getAttribute('aria-label')).toBe('Unfold Sequence');
    // the first thing in the column, no stack of the shell's over it
    expect(column.firstElementChild?.contains(button) || column.children[1]?.contains(button)).toBe(true);
    expect(m.el.querySelector('[data-msui-bands] [data-band-stack]')).toBeNull();
    (button as HTMLButtonElement).click();
    await settle();
    expect(shell.bands.folded()).toEqual([]);
  });

  it("its pointer relayed to the canvas's hover label: a move over the band shows the label (one relayed a frame), its leaving and its going hide it", async () => {
    stubCanvas();
    await load1cbs(plugin);
    m = await mountViewer(plugin);
    await settle();
    // the shell's band relays its pointer (ui shell §2.1, Bands: `relayHover`), from the pointer's coming in
    const section = () => m!.el.querySelector<HTMLElement>('[data-band="core.top.sequence"]')!;
    const el = () => band()!.querySelector<HTMLElement>('[data-struct-sequence-band]')!;
    section().dispatchEvent(new MouseEvent('pointerenter', { clientX: 40, clientY: 12 }));
    const label = () => m!.el.querySelector<HTMLElement>('[class*="hover-label-label"]')!;
    const shown = () => label().getAttribute('aria-hidden') !== 'true';
    const frame = () => new Promise<void>((r) => requestAnimationFrame(() => r()));
    // something hovered (the band's residue, as the plugin's hover gives its lines)
    m.viewer.stage.setHover(['ALA 12']);
    expect(shown()).toBe(false);
    el().dispatchEvent(new MouseEvent('pointermove', { bubbles: true, clientX: 40, clientY: 12 }));
    el().dispatchEvent(new MouseEvent('pointermove', { bubbles: true, clientX: 44, clientY: 12 }));
    await frame();
    await frame();
    expect(shown()).toBe(true);
    // the relay is the stage's (outside the band's pane): a hover source the shell put in it
    const relay = m.el.querySelector<HTMLElement>('[data-msui-stage] [data-msui-hover-relay]')!;
    expect(relay.hasAttribute('data-msui-hover-source')).toBe(true);
    expect(section().contains(relay)).toBe(false);
    // the pointer leaving the band: hidden a frame later (`HoverFollower` waits a frame, not a time)
    section().dispatchEvent(new MouseEvent('pointerleave', { clientX: 44, clientY: 12 }));
    await frame();
    await frame();
    expect(shown()).toBe(false);
    // shown again, then the band goes under the pointer (chains none): a leave relayed, the label hidden
    el().dispatchEvent(new MouseEvent('pointermove', { bubbles: true, clientX: 40, clientY: 12 }));
    await frame();
    await frame();
    expect(shown()).toBe(true);
    await m.viewer.run('sequence.set-chains', { chains: [] });
    await settle();
    expect(band()).toBeNull();
    await frame();
    await frame();
    expect(shown()).toBe(false);
  });

  it("the band's inset read at the mount and at an ink, never at a frame (a hover redraw reads no style)", async () => {
    stubCanvas();
    await load1cbs(plugin);
    m = await mountViewer(plugin);
    await settle();
    const el = band()!.querySelector<HTMLElement>('[data-struct-sequence-band]')!;
    const read = vi.spyOn(window, 'getComputedStyle');
    const ofBand = () => read.mock.calls.filter(([e]) => e === el).length;
    // frames told (the legend's row on and off: the band's height told again each time)
    await m.viewer.run('sequence.set-legend', { visible: true });
    await settle();
    await m.viewer.run('sequence.set-legend', { visible: false });
    await settle();
    expect(ofBand()).toBe(0);
    // a new ink reads it again
    m.viewer.stage.setBackground('#203040');
    await settle();
    expect(ofBand()).toBeGreaterThan(0);
    read.mockRestore();
  });

  it("the ink followed live: a new canvas color is the band's background and wells and its viewer's tokens", async () => {
    stubCanvas();
    await load1cbs(plugin);
    m = await mountViewer(plugin);
    await settle();
    const seq = await plugin.models.sequence.viewer();
    // Seq*'s tokens are read from the page (its theme source is the root's CSS), so the band's properties are its colors
    expect(seq.config.theme.source).toBe('root');
    const el = band()!.querySelector<HTMLElement>('[data-struct-sequence-band]')!;
    m.viewer.stage.setBackground('#102030');
    await settle();
    expect(el.style.getPropertyValue('--msui-bg')).toBe('#102030');
    // the wells: `@molstar/ui`'s well on the element's own `--msui-bg` (the new color), at its theme's mix
    expect(el.style.getPropertyValue('--seq-track')).toBe('var(--msui-surface-well)');
    expect(el.getAttribute('data-msui-theme')).toBe('dark');
    expect(seq.tokens.colors['msui-bg']).toBe(0x102030ff);
    m.viewer.stage.setBackground('#fafafa');
    await settle();
    expect(el.getAttribute('data-msui-theme')).toBe('light');
    expect(seq.tokens.colors['msui-bg']).toBe(0xfafafaff);
    // a color of the same theme moves no attribute Seq* watches: the band reads its tokens again itself
    m.viewer.stage.setBackground('#eeeeee');
    await settle();
    expect(seq.tokens.colors['msui-bg']).toBe(0xeeeeeeff);
  });

  it('its height fits what is described (1TUP: the ruler, residues, secondary structure; the legend row while on), capped by the stage; a dragged height kept', async () => {
    stubCanvas();
    const pending: (() => void)[] = [];
    const timers = { setTimeout: (fn: () => void) => pending.push(fn), clearTimeout: () => {} };
    const bytes = new Uint8Array(readFileSync(resolve(import.meta.dirname, '../../../../../data/examples/1tup.bcif')));
    const r = await plugin.commands.run('data.load-files', { files: [{ name: '1tup.bcif', bytes }] } as never);
    if (!r.ok) throw new Error(r.message);
    await plugin.settle();
    m = await mountViewer(plugin, undefined, { timers });
    m.viewer.shell.setArea(1000, 900);
    await settle();
    const group = () => findView(m!.viewer.shell.layout.value, 'core.top.sequence')?.group;
    const seq = await plugin.models.sequence.viewer();
    // a frame drawn (jsdom draws none of its own): Seq*'s canvas is as tall as its laid-out content
    const draw = async () => {
      seq.resize(1000);
      seq.draw();
      await settle();
    };
    await draw();
    const s = seq.frame!.layout.sections[0];
    expect(s.tracks.map((t) => t.track.label)).toEqual(['Ruler', 'Residues', 'Secondary structure']);
    const content = seq.height;
    expect(content).toBeGreaterThanOrEqual(Math.ceil(s.y + s.height));
    // the legend off (the default): the tracks' height
    expect(drawn()).toBe(content);
    // the lens's row under them is the band's height too
    await m.viewer.run('sequence.set-lens', { place: 'under' });
    await settle();
    expect(drawn()).toBeGreaterThan(content);
    await m.viewer.run('sequence.set-lens', { place: 'pointer' });
    await settle();
    expect(drawn()).toBe(content);
    // another measure told to the shell (its band's own observer, a page's layout): the part's height wins
    m.viewer.shell.bands.setContent('core.top.sequence', 500);
    await settle();
    expect(drawn()).toBe(content);
    // on: and the legend row
    await m.viewer.run('sequence.set-legend', { visible: true });
    await settle();
    expect(drawn()).toBe(content + LegendRowPx);
    await m.viewer.run('sequence.set-legend', { visible: false });
    await settle();
    expect(drawn()).toBe(content);
    // the band's own fits are no person's resize: past the write's wait, nothing kept
    const kept = () =>
      (plugin.models.settings.group('layout').value.shell as ShellLayout | undefined)?.places?.['core.top.sequence']
        ?.size;
    for (const fn of pending.splice(0)) fn();
    await settle();
    expect(kept()).toBeUndefined();
    // a stage shrinking (nothing else changing): at most its share, the band scrolls; growing: its content again
    m.viewer.shell.setArea(1000, 200);
    await settle();
    expect(drawn()).toBe(Math.floor(200 * BandMaxShare));
    m.viewer.shell.setArea(1000, 900);
    await settle();
    expect(drawn()).toBe(content);
    for (const fn of pending.splice(0)) fn();
    await settle();
    expect(kept()).toBeUndefined();
    // the person's height kept: the content changing does not move it
    m.viewer.shell.resize(group()!.id, 150);
    for (const fn of pending.splice(0)) fn();
    await settle();
    expect(kept()).toBe(150);
    await m.viewer.run('sequence.set-legend', { visible: false });
    await settle();
    expect(group()?.size).toBe(150);
    // its resize bar's double-click (ui's shell §3.3): back to what its content wants, the kept height forgotten
    const bar = m.el.querySelector('[data-band="core.top.sequence"] > [role="separator"]')!;
    bar.dispatchEvent(new MouseEvent('dblclick', { bubbles: true }));
    await settle();
    for (const fn of pending.splice(0)) fn();
    await settle();
    expect(drawn()).toBe(content);
    expect(kept()).toBeUndefined();
    await plugin.commands.run('settings.set', { area: 'layout', values: { shell: undefined } } as never);
  });

  it("the legend's wrapped lines: its row's laid-out height, told by its observer, makes the band taller", async () => {
    stubCanvas();
    // the viewer first (its own observers jsdom's none), then a page that lays out for the band: the legend row's
    // observer and its height (jsdom has neither)
    m = await mountViewer(plugin);
    m.viewer.shell.setArea(1000, 900);
    const observed: (() => void)[] = [];
    vi.stubGlobal(
      'ResizeObserver',
      class {
        constructor(readonly cb: () => void) {}
        observe(el: Element) {
          if (el.hasAttribute('data-struct-sequence-legend')) observed.push(() => this.cb());
        }
        disconnect() {}
      },
    );
    let rowPx = 0;
    const height = vi.spyOn(HTMLElement.prototype, 'offsetHeight', 'get').mockImplementation(function (
      this: HTMLElement,
    ) {
      return this.hasAttribute('data-struct-sequence-legend') ? rowPx : 0;
    });
    await load1cbs(plugin);
    await settle();
    expect(observed).toHaveLength(1);
    const seq = await plugin.models.sequence.viewer();
    seq.resize(1000);
    seq.draw();
    await settle();
    const group = () => findView(m!.viewer.shell.layout.value, 'core.top.sequence')?.group;
    const content = seq.height;
    rowPx = 22;
    await m.viewer.run('sequence.set-legend', { visible: true });
    await settle();
    expect(drawn()).toBe(content + 22);
    // wrapped to two lines: the observer tells it
    rowPx = 44;
    for (const cb of observed) cb();
    await settle();
    expect(drawn()).toBe(content + 44);
    await m.viewer.run('sequence.set-legend', { visible: false });
    await settle();
    expect(drawn()).toBe(content);
    height.mockRestore();
    vi.unstubAllGlobals();
  });

  it('its height kept: a resize written to the layout store, shown again at it after EC-124 and a reload', async () => {
    stubCanvas();
    const pending: (() => void)[] = [];
    const timers = {
      setTimeout: (fn: () => void) => pending.push(fn),
      clearTimeout: () => {},
    };
    const runTimers = () => {
      for (const fn of pending.splice(0)) fn();
    };
    await load1cbs(plugin);
    m = await mountViewer(plugin, undefined, { timers });
    await settle();
    const group = () => findView(m!.viewer.shell.layout.value, 'core.top.sequence')?.group;
    // shown at its content's height, or the part's while none is known
    expect(drawn()).toBeGreaterThan(0);
    m.viewer.shell.resize(group()!.id, 150);
    runTimers();
    await settle();
    const kept = () =>
      (plugin.models.settings.group('layout').value.shell as ShellLayout | undefined)?.places?.['core.top.sequence']
        ?.size;
    expect(kept()).toBe(150);
    // hidden (EC-124: chains none), shown again: at its kept height
    await m.viewer.run('sequence.set-chains', { chains: [] });
    await settle();
    expect(group()).toBeUndefined();
    await m.viewer.run('history.undo');
    await settle();
    expect(group()?.size).toBe(150);
    // a reload: a new viewer shows it at its kept height
    await m.close();
    m = await mountViewer(plugin, undefined, { timers });
    await settle();
    expect(group()?.size).toBe(150);
    await plugin.commands.run('settings.set', { area: 'layout', values: { shell: undefined } } as never);
  });

  it('a band unmounted before its brush is registered: the brush registered, then undone (never left on the viewer)', async () => {
    stubCanvas();
    await load1cbs(plugin);
    const seq = await plugin.models.sequence.viewer();
    const real = seq.extend.bind(seq);
    let release: (() => void) | undefined;
    let registered: Promise<unknown> | undefined;
    // the plugin's viewer outlives the test: a held `extend` left on it would hold the next band's brush for ever
    const extend = vi.spyOn(seq, 'extend').mockImplementation((e) => {
      const done = new Promise<void>((r) => (release = r)).then(() => real(e));
      registered = done;
      return done;
    });
    try {
      const el = document.createElement('div');
      document.body.append(el);
      const part = mountSequenceBand(plugin, el);
      // the chunk and the viewer first: then the brush is asked for
      await until(async () => {
        await microtasks();
        return !!release;
      });
      expect(extend).toHaveBeenCalledTimes(1);
      part.dispose();
      release!();
      await registered;
      await microtasks();
      expect(seq.behaviors.has('navigator')).toBe(false);
      el.remove();
    } finally {
      extend.mockRestore();
    }
  });

  it('a band mounted and unmounted on a page with no 2D canvas leaves no observer: a later theme switch reads nothing', async () => {
    // a canvas with no context (jsdom's own): Seq*'s mount fails at its backend, the band stays empty
    const context = vi.spyOn(HTMLCanvasElement.prototype, 'getContext').mockReturnValue(null);
    await load1cbs(plugin);
    const seq = await plugin.models.sequence.viewer();
    const el = document.createElement('div');
    document.body.append(el);
    const part = mountSequenceBand(plugin, el);
    await plugin.settle();
    await microtasks();
    expect(el.querySelector('[data-struct-sequence-band][data-unavailable]')).not.toBeNull();
    part.dispose();
    el.remove();
    const read = vi.spyOn(seq, 'setTokens');
    document.documentElement.setAttribute('data-msui-theme', 'dark');
    await new Promise((r) => setTimeout(r, 0));
    document.documentElement.removeAttribute('data-msui-theme');
    expect(read).not.toHaveBeenCalled();
    read.mockRestore();
    context.mockRestore();
  });

  it('mountSequenceBand: with `fit` a ring may be as tall as the element, and follows it; without it nothing bounds it', async () => {
    stubCanvas();
    await load1cbs(plugin);
    const seq = await plugin.models.sequence.viewer();
    const most = vi.spyOn(seq, 'setMostHeight');
    const el = document.createElement('div');
    Object.defineProperty(el, 'clientHeight', { value: 400 });
    document.body.append(el);
    for (const [fit, height] of [
      [true, 400],
      [false, undefined],
    ] as const) {
      most.mockClear();
      const part = mountSequenceBand(plugin, el, { fit });
      await until(async () => {
        await microtasks();
        return most.mock.calls.length > 0;
      });
      expect(most.mock.calls[0][0]).toBe(height);
      part.dispose();
      expect(most).toHaveBeenLastCalledWith(undefined);
    }
    most.mockRestore();
    el.remove();
  });

  it('mountSequenceBand: the band alone on any element, taken away by dispose', async () => {
    stubCanvas();
    await load1cbs(plugin);
    const el = document.createElement('div');
    document.body.append(el);
    const part = mountSequenceBand(plugin, el);
    await plugin.settle();
    await microtasks();
    const app = el.querySelector<HTMLElement>('[role="application"]')!;
    expect(app).not.toBeNull();
    // Escape on it is the plugin's; with nothing to clear, the page's
    await plugin.api.selection.set({ target: 'A:10-17' });
    expect(key(app, 'Escape').defaultPrevented).toBe(true);
    await plugin.settle();
    expect(plugin.models.selection.summary.value.empty).toBe(true);
    expect(key(app, 'Escape').defaultPrevented).toBe(false);
    // its menus in a UI root, which the page has none of
    key(app, 'ContextMenu');
    const root = document.querySelector('[role="menu"]')!.closest('.msui-root')!;
    expect(root.getAttribute('data-msui-theme')).toBeTruthy();
    part.dispose();
    expect(root.isConnected).toBe(false);
    expect(el.children).toHaveLength(0);
    el.remove();
  });

  it('Escape in the band: the tool, then the focus, then the selection, one a press', async () => {
    stubCanvas();
    m = await mountViewer(plugin);
    await load1cbs(plugin);
    await settle();
    await settle();
    await plugin.api.selection.set({ target: 'A:10-17' });
    await plugin.commands.run('focus.set', { target: 'A:30' });
    await plugin.api.tool.set({ tool: 'measure' });
    await settle();
    const app = band()!.querySelector<HTMLElement>('[role="application"]')!;
    const state = () => [
      !!plugin.models.tool.value,
      !!plugin.models.focus.current.value,
      !plugin.models.selection.summary.value.empty,
    ];
    expect(state()).toEqual([true, true, true]);
    for (const after of [
      [false, true, true],
      [false, false, true],
      [false, false, false],
    ]) {
      expect(key(app, 'Escape').defaultPrevented).toBe(true);
      await settle();
      expect(state()).toEqual(after);
    }
  });
});

describe('the Sequence node in Scene', () => {
  it('its inspector: the facts, Style, Letters, Chains, the checklist, Follow, Legend, the tracks by their names', async () => {
    stubCanvas();
    await load1cbs(plugin);
    m = await mountViewer(plugin);
    await m.viewer.run('view.open', { view: 'scene' });
    await settle();
    sequenceRow().click();
    flush();
    await settle();
    const i = inspector();
    // the inspector fills its part of the split (ui's `ViewSplit`, a size container), no height of its own; the
    // checklist as tall as its rows, capped by the inspector's height (ui's `listHeight`), never a fixed one
    expect(i.getAttribute('data-view-part')).toBe('fill');
    expect(i.getAttribute('style') ?? '').not.toMatch(/(^|;)\s*height:/);
    expect(i.querySelector('[data-chain-list]')!.getAttribute('style')).toContain(`height: ${listHeight(1)};`);
    expect(i.textContent).toContain('Sequence');
    expect(i.textContent).toContain('3 tracks · auto');
    for (const label of ['Style', 'Letters', 'Chains']) expect(i.textContent).toContain(label);
    // Style and Chains are modes flipped (strips); Letters a scheme of long names, a select (ui styles §5)
    const strips = [...i.querySelectorAll('[role="radiogroup"]')].map((g) => g.textContent);
    expect(strips).toEqual(['TracksText', 'AllNone']);
    // Compact is Text's option, under it only (the menu's too): Text picked, it shows; on, the compact text; off, Text
    const switchOf = () => inspector().querySelector<HTMLElement>('[role="switch"][aria-label="Compact"]');
    const hasCompact = () => !!switchOf();
    expect(hasCompact()).toBe(false);
    const styleMenu = () => sequenceMenu(plugin, m!.viewer.run, plugin.models.sequence.structure.value!)[1].items!;
    expect(styleMenu().map((x) => x.label)).toEqual(['Tracks', 'Text', 'None']);
    [...i.querySelectorAll<HTMLElement>('[role="radio"]')].find((r) => r.textContent === 'Text')!.click();
    await settle();
    expect(plugin.models.sequence.style.value).toBe('text');
    expect(hasCompact()).toBe(true);
    expect(styleMenu().map((x) => x.label)).toEqual(['Tracks', 'Text', 'Compact', 'None']);
    switchOf()!.click();
    await settle();
    expect(plugin.models.sequence.style.value).toBe('compact');
    // Text stays the style shown; Tracks takes Compact away
    expect(inspector().querySelector('[role="radio"][aria-checked="true"]')?.textContent).toBe('Text');
    [...inspector().querySelectorAll<HTMLElement>('[role="radio"]')].find((r) => r.textContent === 'Tracks')!.click();
    await settle();
    expect(plugin.models.sequence.style.value).toBe('tracks');
    expect(hasCompact()).toBe(false);
    // back to Text: Compact as it was
    [...inspector().querySelectorAll<HTMLElement>('[role="radio"]')].find((r) => r.textContent === 'Text')!.click();
    await settle();
    expect(plugin.models.sequence.style.value).toBe('compact');
    expect(switchOf()?.getAttribute('aria-checked')).toBe('true');
    await m!.viewer.run('sequence.set-style', { style: 'tracks' });
    await settle();
    const letters = i.querySelector<HTMLButtonElement>('button[aria-label="Letters"]')!;
    expect(letters.getAttribute('aria-haspopup')).toBe('listbox');
    expect(letters.textContent).toContain('Plain');
    expect(i.querySelectorAll('[role="checkbox"][data-chain]')).toHaveLength(1);
    const tracks = i.querySelector('[data-tracks]')!.textContent!;
    for (const name of ['Ruler', 'Residues', 'Secondary structure']) expect(tracks).toContain(name);
    expect(tracks).not.toContain('Letters');
    expect(tracks).toContain('none hidden');
    // a track's eye: hidden, one step
    const steps = plugin.models.history.steps.value.length;
    i.querySelector<HTMLElement>('[data-track="ruler"] button')!.click();
    await settle();
    expect(plugin.models.history.steps.value.length).toBe(steps + 1);
    expect(inspector().querySelector('[data-tracks]')?.textContent).toContain('1 hidden');
    expect(sequenceRow().textContent).toContain('2 tracks · auto');
  });

  it('1,000 chains: the checklist is virtual (a window of rows), the search by chain id finds one; a press sets the chains', async () => {
    stubCanvas();
    const r = await plugin.api.data.loadData({ data: crowdedCif(1000), format: 'mmcif' }, { origin: 'host' });
    if (!r.ok) throw new Error(r.message);
    const s = r.value.structures[0];
    await plugin.settle();
    m = await mountViewer(plugin);
    await m.viewer.run('view.open', { view: 'scene' });
    await settle();
    sequenceRow().click();
    flush();
    await settle();
    const list = () => inspector().querySelector('[data-chain-list]') as HTMLElement;
    expect(list().getAttribute('style')).toContain(`height: ${listHeight(1000)};`);
    const shown = list().querySelectorAll('[role="checkbox"]').length;
    expect(shown).toBeGreaterThan(0);
    expect(shown).toBeLessThan(100);
    const search = inspector().querySelector<HTMLInputElement>('[data-chain-search] input')!;
    search.value = 'C777';
    search.dispatchEvent(new Event('input', { bubbles: true }));
    flush();
    await settle();
    const rows = [...list().querySelectorAll<HTMLElement>('[role="checkbox"]')];
    expect(rows.map((e) => e.dataset.chain)).toEqual(['C777']);
    expect(rows[0].getAttribute('aria-checked')).toBe('true');
    rows[0].click();
    await settle();
    expect((plugin.models.sequence.band(s).chains as readonly string[]).includes('C777')).toBe(false);
    expect(inspector().textContent).toContain('999 of 1,000');
  });
});

describe('EC-125: past the size gate', () => {
  it('the Sequence row and its inspector say "whole chains", muted', async () => {
    stubCanvas();
    // a gate of 10 residues: 1CBS is past it
    const small = await testStructPlugin({
      features: DefaultStructPluginSpec().features,
      replace: true,
      config: { sequence: { syncLimits: { residues: 10 } } } as never,
    });
    try {
      await load1cbs(small);
      const v = await mountViewer(small);
      try {
        await v.viewer.run('view.open', { view: 'scene' });
        await v.viewer.settle();
        await microtasks();
        expect(small.models.sequence.wholeChains.value).toBe(true);
        const sceneEl = v.el.querySelector('[data-msui-view="core.tab.scene"]') as HTMLElement;
        const row = [...sceneEl.querySelectorAll<HTMLElement>('[role="treeitem"]')].find((r) =>
          r.textContent?.startsWith('Sequence'),
        )!;
        expect(row.textContent).toContain('3 tracks · auto · whole chains');
        row.click();
        flush();
        await v.viewer.settle();
        await microtasks();
        const i = sceneEl.querySelector('[data-scene-inspector]') as HTMLElement;
        expect(i.querySelector('[data-whole-chains]')?.textContent).toContain('whole chains');
      } finally {
        await v.close();
      }
    } finally {
      await small.dispose();
    }
  });
});
