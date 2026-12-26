// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import type { StructPluginInternals } from '@molstar/struct-plugin';
import { standInCanvasHost } from '@molstar/struct-plugin/testing-canvas';
import { FullStructPluginSpec } from '@molstar/struct-plugin/spec-full';
import { MvsFeatures, ScenePluginSpec } from '@molstar/struct-plugin/mvs';
import { Canvas } from '@molstar/struct-plugin';
import { createStructCanvas, type StructCanvas } from '../canvas.js';
import type { MountedElement } from '../mount.js';
import * as dom from '../dom-canvas-host.js';

// The canvas alone (viewer › Hosts › The canvas alone): usable before its canvas, what failed said in its place with
// Retry, clicks told, nothing left after. The graphics are stand-ins (jsdom has none).

let el: HTMLElement;
let canvas: StructCanvas | undefined;
beforeEach(() => {
  document.body.innerHTML = '<div id="view"></div>';
  el = document.getElementById('view')!;
});
afterEach(async () => {
  await canvas?.dispose();
  canvas = undefined;
});
const Cif = readFileSync(resolve(process.cwd(), 'data/examples/1crn.cif'), 'utf8');

/** The page's canvas host stood in: each canvas made, or refused, as `makes` says. */
function standIn(makes: (() => void)[]) {
  vi.spyOn(dom.domCanvasHost, 'request').mockImplementation(() => {});
  return vi.fn(() => {
    const { host } = standInCanvasHost();
    return { ...host, create: async (o?: never) => (makes.shift()?.(), host.create(o)) };
  });
}

describe('createStructCanvas', () => {
  it('fills an element by its id: loads by the page’s code, tells a click, leaves nothing', async () => {
    const clicks: unknown[] = [];
    const canvasHost = standIn([]);
    canvas = await createStructCanvas('view', { onClick: (e) => clicks.push(e.target), canvasHost });
    expect(canvasHost).toHaveBeenCalledWith(el);
    expect(await canvas.loaded).toEqual([]);
    expect(await canvas.plugin.api.data.loadData({ data: Cif, format: 'mmcif' })).toMatchObject({ ok: true });
    await canvas.plugin.settle();
    expect(canvas.plugin.canvas.value.status).toBe('ready');
    (canvas.plugin as StructPluginInternals).registry.emit('click', { target: undefined } as never, undefined);
    expect(clicks).toEqual([undefined]);
    const { molstar } = el as MountedElement;
    expect(molstar!.app).toBe(canvas);
    expect(await molstar!.describe()).toMatch(/^structure: /);
    await Promise.all([canvas.dispose(), canvas.dispose()]);
    expect(el.childElementCount).toBe(0);
    expect('molstar' in el).toBe(false);
    await expect(createStructCanvas('nowhere')).rejects.toThrow('nowhere');
  });

  it('with `keys`: a named stop of Tab, its keys turn it; without, the canvas is as it is', async () => {
    const put = () => void el.append(document.createElement('canvas'));
    canvas = await createStructCanvas(el, { canvasHost: standIn([put]) });
    await vi.waitFor(() => expect(canvas!.plugin.canvas.value.status).toBe('ready'));
    expect(el.querySelector('canvas')?.hasAttribute('aria-label')).toBe(false);
    await canvas.dispose();
    el.replaceChildren();
    canvas = await createStructCanvas(el, { keys: true, name: 'Crambin', canvasHost: standIn([put]) });
    const { plugin } = canvas;
    await vi.waitFor(() => expect(el.querySelector('canvas')?.getAttribute('aria-label')).toBe('Crambin'));
    const picture = el.querySelector('canvas')!;
    expect(picture.tabIndex).toBe(0);
    const ran: string[] = [];
    plugin.on('command', (e) => ran.push(e.id));
    const key = new KeyboardEvent('keydown', { key: '0', bubbles: true, cancelable: true });
    picture.dispatchEvent(key);
    // (a page's own arrows leave what the picture took)
    expect(key.defaultPrevented).toBe(true);
    await vi.waitFor(() => expect(ran).toContain('camera.reset'));
  });

  it('with `scroll: page`: the wheel is the page’s until a press in the picture; without, the picture’s', async () => {
    const put = () => void el.append(document.createElement('canvas'));
    /** Whether the wheel over the picture reaches it. */
    const takes = () => {
      const picture = el.querySelector('canvas')!;
      const wheel = vi.fn();
      picture.addEventListener('wheel', wheel, { once: true });
      picture.dispatchEvent(new WheelEvent('wheel', { deltaY: 100, bubbles: true }));
      return wheel.mock.calls.length > 0;
    };
    canvas = await createStructCanvas(el, { scroll: 'page', canvasHost: standIn([put]) });
    await vi.waitFor(() => expect(el.querySelector('canvas')?.style.touchAction).toBe('pan-y'));
    expect(takes()).toBe(false);
    el.querySelector('canvas')!.dispatchEvent(new MouseEvent('mousedown', { bubbles: true }));
    expect(el.querySelector('canvas')!.style.touchAction).toBe('none');
    await canvas.dispose();
    el.replaceChildren();
    canvas = await createStructCanvas(el, { canvasHost: standIn([put]) });
    await vi.waitFor(() => expect(canvas!.plugin.canvas.value.status).toBe('ready'));
    expect(el.querySelector('canvas')!.style.touchAction).toBe('');
    expect(takes()).toBe(true);
  });

  it('says why there is no canvas, with Retry, and a load that failed in the console', async () => {
    const error = vi.spyOn(console, 'error').mockImplementation(() => {});
    const no = () => {
      throw new Error('WebGL is off');
    };
    canvas = await createStructCanvas(el, {
      loads: [{ kind: 'url', url: 'ftp://nowhere/x.cif' }],
      canvasHost: standIn([no]),
    });
    await vi.waitFor(() => expect(el.querySelector('[role="alert"]')?.textContent).toContain('WebGL is off'));
    expect(await canvas.loaded).toMatchObject([{ ok: false }]);
    expect(error).toHaveBeenCalledTimes(1);
    el.querySelector('button')!.click();
    await vi.waitFor(() => expect(canvas!.plugin.canvas.value.status).toBe('ready'));
    expect(el.querySelector('[role="alert"]')).toBeNull();
  });
});

it('a file of unknown hosts, with nobody to ask: no, at once, its host and how to allow it said', async () => {
  const spec = FullStructPluginSpec();
  const config = { ...spec.config, security: { host: 'app', app: { file: { hosts: [], unknownHosts: 'ask' } } } };
  canvas = await createStructCanvas(el, { canvasHost: standIn([]), spec: { ...spec, config: config as never } });
  const download = { kind: 'download', params: { url: 'https://models.example.org/a.cif' } };
  const file = { root: { kind: 'root', children: [download] }, metadata: { version: '1', timestamp: '' } };
  const r = await canvas.plugin.commands.run('data.load-mvs', { data: JSON.stringify(file) });
  expect(r).toMatchObject({ ok: false, detail: { code: 'struct.security.host-unconfirmed' } });
  expect((r as { message: string }).message).toMatch(/models\.example\.org.*security\.app\.file\.hosts/);
});

describe('its background (viewer › Hosts › The canvas alone)', () => {
  const made = async (page: string | undefined, options = {}) => {
    await canvas?.dispose();
    document.body.style.background = page ?? '';
    canvas = await createStructCanvas(el, { canvasHost: standIn([]), ...options });
    await canvas.plugin.settle();
    return canvas.plugin.models;
  };
  it('is the page’s: light, dark, white where it has none; the look keeps its own', async () => {
    const none = await made(undefined);
    expect(none.canvas.shownBackground().value).toBe(0xffffff);
    const light = await made('#f4efe6');
    expect(light.canvas.shownBackground().value).toBe(0xf4efe6);
    const dark = await made('rgb(16, 24, 32)');
    expect(dark.canvas.shownBackground().value).toBe(0x101820);
    expect(dark.canvas.look().value.background.color).toBe(dark.canvas.defaults().background.color);
    expect(dark.canvas.backgroundSet().value).toBe(false);
    // the element's own, and one half transparent over what is behind it
    el.style.background = 'rgba(255, 0, 0, 0.5)';
    expect((await made('#102030')).canvas.shownBackground().value).toBe(0x881018);
    el.style.background = '#203040';
    expect((await made('#102030')).canvas.shownBackground().value).toBe(0x203040);
  });

  it('one a document says is shown, the look’s own black too; without it the page’s again, followed', async () => {
    const base = ScenePluginSpec();
    const spec = { ...base, features: [...base.features, ...MvsFeatures] };
    document.documentElement.style.setProperty('--page', '#102030');
    const { canvas: shown } = await made(undefined, { background: 'var(--page)', spec });
    const drawn = () => (canvas!.plugin as StructPluginInternals).host.engine.canvas3d!.props.renderer.backgroundColor;
    const say = async (...children: object[]) => {
      const data = { kind: 'single', root: { kind: 'root', children }, metadata: { version: '1', timestamp: '' } };
      const r = await canvas!.plugin.commands.run('data.load-mvs', { data: JSON.stringify(data), document: 'page' });
      expect(r).toMatchObject({ ok: true });
      await canvas!.plugin.settle();
      return drawn();
    };
    const back = (color: string) => ({ kind: 'canvas', params: { background_color: color } });
    // (the page's own color said: the canvas has nothing to change)
    expect(await say(back('#102030'))).toBe(0x102030);
    expect(await say()).toBe(0x102030);
    expect(await say(back('black'))).toBe(0);
    expect(await say(back('navy'))).toBe(0x000080);
    expect(await say(back('#102030'))).toBe(0x102030);
    expect(await say(back('black'))).toBe(0);
    expect(await say()).toBe(0x102030);
    document.documentElement.style.setProperty('--page', '#203040');
    await vi.waitFor(() => expect(shown.shownBackground().value).toBe(0x203040));
    document.documentElement.removeAttribute('style');
  });

  it('the option wins: a color, or transparent with no checkers', async () => {
    expect((await made('#102030', { background: '#ff0000' })).canvas.shownBackground().value).toBe(0xff0000);
    const clear = await made('#102030', { background: 'transparent' });
    expect(clear.canvas.look().value.background.transparent).toBe(true);
    expect(clear.settings.get('device')).toMatchObject({ checkeredTransparentBackground: false });
    vi.stubGlobal('CSS', { supports: () => false });
    await expect(createStructCanvas(el, { background: 'nonsense' })).rejects.toThrow('nonsense');
  });

  it('a page’s color is followed, and read again when the page says so', async () => {
    document.documentElement.style.setProperty('--page', '#102030');
    const named = await made(undefined, { background: 'var(--page)' });
    const now = () => canvas!.plugin.models.canvas.shownBackground().value;
    expect(named.canvas.shownBackground().value).toBe(0x102030);
    document.documentElement.style.setProperty('--page', '#203040');
    await vi.waitFor(() => expect(now()).toBe(0x203040));
    document.documentElement.removeAttribute('style');
    // none given: what is behind it as it was made, until asked again
    await made('#f4efe6');
    document.body.style.background = '#304050';
    canvas!.readBackground();
    expect(now()).toBe(0x304050);
  });

  it('a session’s or a MolViewSpec’s own shows instead', async () => {
    const saved = await made('#102030');
    await canvas!.plugin.commands.run('canvas.set', { look: { background: { color: 0x00ff00 } } });
    expect(saved.canvas.shownBackground().value).toBeUndefined();
    const file = await canvas!.plugin.api.session.save({});
    if (!file.ok) throw new Error(file.message);
    const opened = await made('#102030');
    expect(opened.canvas.shownBackground().value).toBe(0x102030);
    const { name, bytes } = file.value!;
    const run = canvas!.plugin.commands.run('session.open', { file: { name, bytes }, confirm: true });
    expect(await run).toMatchObject({ ok: true });
    await canvas!.plugin.settle();
    expect(opened.canvas.look().value.background.color).toBe(0x00ff00);
    expect(opened.canvas.shownBackground().value).toBeUndefined();
    const m = await made('#102030', { spec: FullStructPluginSpec(Canvas) });
    const { plugin } = canvas!;
    const mvs = {
      metadata: { version: '1' },
      root: { kind: 'root', children: [{ kind: 'canvas', params: { background_color: '#0000ff' } }] },
    };
    expect(await plugin.commands.run('data.load-mvs', { data: JSON.stringify(mvs) })).toMatchObject({ ok: true });
    await plugin.settle();
    expect(m.canvas.look().value.background.color).toBe(0x0000ff);
    expect(m.canvas.shownBackground().value).toBeUndefined();
  });
});
