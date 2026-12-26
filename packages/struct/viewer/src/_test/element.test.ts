// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it, vi } from 'vitest';
import { flush } from '@molstar/ui/dom';
import { railGroup } from '@molstar/ui/shell/layout';
import { MinimalStructPluginSpec } from '@molstar/struct-plugin';
import { fixtureAssets, manualClock } from '@molstar/struct-plugin/testing';
import { createStructViewerElementClass, defineStructViewerElement, type StructViewerElement } from '../element.js';
import { createStructViewerHost, type StructViewerHostInit } from '../host.js';
import { viewerChunks } from './fixture.js';

// `<struct-viewer>` (viewer › Hosts › The custom element; F-API-6, EC-245): defined once; its attributes are v5's URL
// parameters (options at creation, loads as they change); moved it keeps its viewer, removed it disposes it.

const tag = 'struct-viewer-test';
const made: StructViewerHostInit[] = [];
const create = (target: HTMLElement, init: StructViewerHostInit) => {
  made.push(init);
  return createStructViewerHost(target, {
    pluginSpec: MinimalStructPluginSpec(),
    ...init,
    ports: { assets: fixtureAssets(), clock: manualClock() },
    canvasHost: null,
  });
};
customElements.define(tag, createStructViewerElementClass({ create }));

const live: HTMLElement[] = [];
afterEach(async () => {
  for (const el of live.splice(0)) {
    const v = (el as StructViewerElement).viewer;
    el.remove();
    await v?.dispose();
  }
  made.length = 0;
});

async function element(attributes: Record<string, string>) {
  await viewerChunks();
  const el = document.createElement(tag) as StructViewerElement;
  for (const [k, v] of Object.entries(attributes)) el.setAttribute(k, v);
  document.body.append(el);
  live.push(el);
  const host = await el.ready;
  flush();
  return { el, host };
}

/** The loads the element's viewer runs from now on, as `[args, origin]` (the plugin's `load` wrapped). */
function loadsOf(el: StructViewerElement) {
  const runs: unknown[] = [];
  const host = el.viewer!;
  const loadAs = host.loadAs;
  (host as { loadAs: typeof loadAs }).loadAs = (origin, ...l) => {
    runs.push(...l);
    return loadAs(origin, ...l);
  };
  return runs;
}

describe('<struct-viewer>', () => {
  it('is defined once: a second definition keeps the first', () => {
    expect(defineStructViewerElement({ tag, create })).toBe(false);
    expect(customElements.get(tag)).toBeDefined();
  });

  it('makes its viewer in itself with the attributes as options and loads; a load attribute changed loads it', async () => {
    const spy = vi.spyOn(console, 'error').mockImplementation(() => {});
    // ids no fixture holds: a load fails at once (the status line's), what it was asked is the point
    const { el, host } = await element({ 'hide-controls': '', theme: 'dark', 'pixel-scale': '1.5', pdb: '9zzz' });
    expect(el.querySelector('[data-struct-viewer]')).toBe(host.viewer.root);
    // its defaults a stylesheet of no specificity, never inline: the page's rules win
    expect(el.getAttribute('style')).toBeNull();
    expect(getComputedStyle(el).display).toBe('block');
    const page = document.createElement('style');
    page.textContent = `${tag} { display: flex; position: absolute; }`;
    document.head.append(page);
    expect(getComputedStyle(el).display).toBe('flex');
    expect(getComputedStyle(el).position).toBe('absolute');
    page.remove();
    expect(made[0].options).toEqual({ panel: 'hidden', theme: 'dark', pixelScale: 1.5 });
    expect(host.viewer.shell.railShown.value).toBe(false);
    expect(host.viewer.theme.value).toBe('dark');
    expect(host.plugin.models.settings.get('device').pixelScale).toBe(1.5);

    // the theme and the panel follow their attributes
    el.setAttribute('theme', 'light');
    el.removeAttribute('hide-controls');
    await host.viewer.settle();
    expect(host.viewer.theme.value).toBe('light');
    expect(host.viewer.shell.railShown.value).toBe(true);
    // the page loads something: Scene, until `view` says another
    expect(host.shown.value).toBe('core.tab.scene');
    el.setAttribute('view', 'help');
    await host.viewer.settle();
    expect(host.shown.value).toBe('core.tab.help');
    spy.mockRestore();
  });

  it("load attributes changed together load once; only what is new loads; changes keep F-URL-1's order", async () => {
    const { el, host } = await element({ pdb: '9zzz' });
    const tick = () => new Promise((r) => setTimeout(r, 0));
    await tick(); // the first load, the attributes' at creation
    const loads = loadsOf(el);
    // `url` then `url-format` in one task: one load with both
    el.setAttribute('url', 'https://x.test/a.cif');
    el.setAttribute('url-format', 'mmcif');
    await tick();
    // a modifier changes no earlier load's identity: nothing loads again
    el.setAttribute('assembly', '1');
    await tick();
    // an entry list with one id loaded already: only the new one
    el.setAttribute('pdb', '9zzz,7zzz');
    await tick();
    // two changes in two tasks while a load runs: in the order they came
    el.setAttribute('emdb', 'EMD-1');
    await new Promise((r) => setTimeout(r, 0));
    el.setAttribute('afdb', 'Q8W3K0');
    await host.viewer.settle();
    await tick();
    expect(loads).toEqual([
      { kind: 'url', url: 'https://x.test/a.cif', format: 'mmcif' },
      { kind: 'entry', source: 'pdb', ids: ['7zzz'], assembly: '1' },
      { kind: 'emdb', id: 'EMD-1' },
      { kind: 'entry', source: 'afdb', ids: ['Q8W3K0'], assembly: '1' },
    ]);
  });

  it("its loads are the page's markup, origin url: an embedding's policy holds (no private network)", async () => {
    const { el, host } = await element({});
    // the embedded defaults (the plugin's, in a page), not the app's
    expect(host.plugin.config.security.host).toBe('embedded');
    const runs: { id: string; origin: unknown; result?: { ok: boolean; code?: string } }[] = [];
    const commands = host.plugin.commands as unknown as { run: (...a: unknown[]) => Promise<any> };
    const run = commands.run.bind(commands);
    commands.run = async (id: unknown, args: unknown, o: { origin?: unknown } = {}) => {
      const result = await run(id, args, o);
      runs.push({ id: id as string, origin: o.origin, result });
      return result;
    };
    el.setAttribute('url', 'https://10.0.0.1/a.cif');
    await new Promise((r) => setTimeout(r, 0));
    await host.viewer.settle();
    const load = runs.find((r) => r.id === 'data.load-url');
    expect(load?.origin).toBe('url');
    expect(load?.result).toMatchObject({ ok: false, detail: { code: 'struct.security.location-refused' } });
    // the same address as the host's own call is not refused by the policy (it is the host's code, trusted)
    const [own] = await host.loadAs('host', { kind: 'url', url: 'https://10.0.0.1/b.cif' });
    expect(own.ok ? undefined : own.detail?.code).not.toBe('struct.security.location-refused');
  });

  it('option attributes set between connect and ready apply once the viewer exists', async () => {
    await viewerChunks();
    const gated = `${tag}-gated`;
    let open!: () => void;
    const gate = new Promise<void>((r) => (open = r));
    let asked!: () => void;
    const making = new Promise<void>((r) => (asked = r));
    customElements.define(
      gated,
      createStructViewerElementClass({
        create: async (target, init) => {
          asked();
          await gate;
          return create(target, init);
        },
      }),
    );
    const el = document.createElement(gated) as StructViewerElement;
    document.body.append(el);
    live.push(el);
    await making;
    // the viewer is being made: these come after its options were read
    el.setAttribute('theme', 'dark');
    el.setAttribute('hide-controls', '');
    el.setAttribute('pixel-scale', '1.5');
    open();
    const host = await el.ready;
    await host.viewer.settle();
    expect(host.viewer.theme.value).toBe('dark');
    expect(host.viewer.shell.railShown.value).toBe(false);
    expect(host.plugin.models.log.entries.value.map((e) => e.text)).toContainEqual(
      expect.stringMatching(/pixelScale changed while the viewer was made/),
    );
  });

  it('an attribute changed later: a width opens no panel, what cannot be applied is said', async () => {
    const { el, host } = await element({ 'hide-controls': '' });
    const size = () => railGroup(host.viewer.shell.layout.value)?.size;
    el.setAttribute('panel-width', '400');
    await host.viewer.settle();
    expect([host.shown.value, size()]).toEqual([undefined, 400]);
    const said = () => host.plugin.models.log.entries.value.map((e) => e.text);
    for (const [name, value, words] of [
      ['panel-width', 'wide', "'wide' is not a number"],
      ['panel-width', '99999', 'from 180 to 1200'],
      ['theme', 'drak', "'drak' is not one of"],
      ['pixel-scale', '2', 'pixel-scale is read as the viewer is made'],
      ['background', '#ff0000', 'background is read as the viewer is made'],
    ]) {
      el.setAttribute(name, value);
      await host.viewer.settle();
      expect(said().at(-1), `${name}=${value}`).toContain(words);
    }
    expect([host.shown.value, size()]).toEqual([undefined, 400]);
  });

  it('an attribute taken away: the theme and the width it comes with, the tab stays and that is said', async () => {
    const { el, host } = await element({ theme: 'dark', 'panel-width': '400', view: 'scene' });
    const size = () => railGroup(host.viewer.shell.layout.value)?.size;
    expect([host.viewer.theme.value, size()]).toEqual(['dark', 400]);
    for (const name of ['theme', 'panel-width', 'view']) el.removeAttribute(name);
    await host.viewer.settle();
    expect([host.viewer.theme.value, size()]).toEqual(['auto', 340]);
    expect(host.shown.value).toBe('core.tab.scene');
    expect(host.plugin.models.log.entries.value.at(-1)?.text).toContain('the tab that is open stays');
  });

  it('an attribute nearly one of its own is said with it; the page’s are the page’s', async () => {
    const { host } = await element({
      'panel-widht': '400',
      'data-panel': 'x',
      id: 'mine',
      title: 'T',
      'x-of-mine': '',
    });
    host.plugin.models.log.flush();
    const said = host.plugin.models.log.entries.value.map((e) => e.text).filter((t) => t.includes('no attribute'));
    expect(said).toHaveLength(1);
    expect(said[0]).toContain("'panel-widht'; did you mean 'panel-width'?");
  });

  it('moved within the page keeps its viewer; removed disposes it; a new spec makes it again', async () => {
    const { el, host } = await element({});
    const other = document.createElement('div');
    document.body.append(other);
    other.append(el);
    await Promise.resolve();
    expect(el.viewer).toBe(host);

    el.spec = { plugin: MinimalStructPluginSpec() };
    const again = await el.ready;
    expect(again).not.toBe(host);
    expect((await host.plugin.commands.run('view.open' as never, { view: 'scene' } as never)).ok).toBe(false);

    el.remove();
    other.remove();
    await new Promise((r) => setTimeout(r, 0));
    expect(el.viewer).toBeUndefined();
    expect((await again.plugin.commands.run('view.open' as never, { view: 'scene' } as never)).ok).toBe(false);
  });

  it('a viewer that fails to make rejects ready and fires error', async () => {
    const failing = `${tag}-failing`;
    customElements.define(
      failing,
      createStructViewerElementClass({
        create: async () => {
          throw new Error('no viewer here');
        },
      }),
    );
    const spy = vi.spyOn(console, 'error').mockImplementation(() => {});
    const el = document.createElement(failing) as StructViewerElement;
    const errors: unknown[] = [];
    el.addEventListener('error', (e) => errors.push((e as CustomEvent).detail.error));
    document.body.append(el);
    live.push(el);
    await expect(el.ready).rejects.toThrow('no viewer here');
    expect(errors).toHaveLength(1);
    spy.mockRestore();
  });
});
