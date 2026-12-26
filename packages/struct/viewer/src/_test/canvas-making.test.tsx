// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { BehaviorSubject } from '@molstar/core/reactive';
import { flush } from '@molstar/ui/dom';
import type { StructPlugin } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { testStructPlugin } from '@molstar/struct-plugin/testing';
import { standInCanvasHost } from '@molstar/struct-plugin/testing-canvas';
import { type CanvasHostMaker, createStructViewer, type StructViewer } from '../index.js';

// The viewer before its canvas (viewer › Ports › Canvas host): there and usable while the canvas is made; a canvas that
// cannot be made is said on the stage with Retry; a viewer gone meanwhile leaves nothing.

let plugin: StructPlugin;
let el: HTMLElement;
let viewer: StructViewer | undefined;
beforeEach(async () => {
  plugin = await testStructPlugin({
    replace: true,
    features: DefaultStructPluginSpec().features,
  });
  el = document.createElement('div');
  document.body.append(el);
});
afterEach(async () => {
  await viewer?.dispose();
  viewer = undefined;
  await plugin.dispose();
  el.remove();
});

/** A canvas maker whose canvases are made when the test says, one gate a canvas. */
function gated() {
  const gates: { done(): void; fail(e: Error): void }[] = [];
  const disposed = vi.fn();
  const xr = { isSupported: new BehaviorSubject(true), isPresenting: new BehaviorSubject(false) };
  const maker: CanvasHostMaker = () => {
    const standIn = standInCanvasHost();
    const gate = new Promise<void>((done, fail) => gates.push({ done, fail }));
    return {
      ...standIn.host,
      async create(options) {
        await gate;
        const made = await standIn.host.create(options);
        Object.assign((made.canvas3d as unknown as { xr: object }).xr, xr);
        return { ...made, dispose: () => (disposed(), made.dispose()) };
      },
    };
  };
  return { maker, gates, disposed };
}

const button = (label: string) =>
  [...el.querySelectorAll<HTMLButtonElement>('button')].find(
    (b) => b.getAttribute('aria-label') === label || b.textContent?.trim() === label,
  );

describe('the viewer before its canvas', () => {
  it('is made with the canvas on its way: a load goes ahead, a press waits, settle too', async () => {
    const { maker, gates } = gated();
    viewer = await createStructViewer(plugin, el, undefined, { canvasHost: maker });
    flush();
    expect(el.querySelector('[data-struct-viewer] [data-msui-stage]')).toBeTruthy();
    expect(plugin.canvas.value.status).toBe('making');
    expect(el.querySelector('[data-canvas-failed]')).toBeNull();
    const bytes = new Uint8Array(readFileSync(resolve(process.cwd(), 'data/examples/1crn.cif')));
    expect((await plugin.api.data.loadFiles({ files: [{ name: '1crn.cif', bytes }] })).ok).toBe(true);
    flush();
    const reset = viewer.run('camera.reset');
    let settled = false;
    const quiet = viewer.settle().then(() => (settled = true));
    // the press is a run under way (what its button shows as working), not refused
    await vi.waitFor(() => expect(plugin.commands.runs.value.some((r) => r.command.id === 'camera.reset')).toBe(true));
    expect(settled).toBe(false);
    gates[0].done();
    expect(await reset).toMatchObject({ ok: true });
    await quiet;
    expect(plugin.views.value).toHaveLength(1);
    expect(viewer.xr.supported.value).toBe(true);
  });

  it('no graphics: the viewer is there, the stage says why with Retry, the Log has it; Retry makes the canvas', async () => {
    const { maker, gates } = gated();
    viewer = await createStructViewer(plugin, el, undefined, { canvasHost: maker });
    gates[0].fail(new Error('WebGL is off'));
    await viewer.settle();
    flush();
    const said = el.querySelector('[data-canvas-failed]')!;
    expect(said.querySelector('[role="alert"]')!.textContent).toContain('The canvas could not be made: WebGL is off');
    expect(plugin.models.log.latest('The canvas could not be made: WebGL is off')?.code).toBe(
      'struct.view.create-failed',
    );
    // still not made: said again, by the run too
    button('Retry')!.click();
    await vi.waitFor(() => expect(gates).toHaveLength(2));
    flush();
    expect(el.querySelector('[data-canvas-failed]')).toBeNull();
    gates[1].fail(new Error('WebGL is off'));
    await viewer.settle();
    flush();
    expect(el.querySelector('[data-canvas-failed]')).toBeTruthy();
    const retry = viewer.run('view.retry-canvas');
    gates[2].done();
    expect(await retry).toMatchObject({ ok: true });
    flush();
    expect(el.querySelector('[data-canvas-failed]')).toBeNull();
    expect(plugin.canvas.value.status).toBe('ready');
    expect(plugin.commands.describe('view.retry-canvas')).toMatchObject({ available: false });
  });

  it('gone while the canvas is made: the page goes at once, the canvas is disposed, another viewer gets its own', async () => {
    const first = gated();
    const gone = await createStructViewer(plugin, el, undefined, { canvasHost: first.maker });
    const disposing = gone.dispose();
    await vi.waitFor(() => expect(el.childElementCount).toBe(0));
    first.gates[0].done();
    await disposing;
    expect(first.disposed).toHaveBeenCalledOnce();
    expect(gone.xr.supported.value).toBe(false);
    expect(plugin.canvas.value.status).toBe('none');
    expect(plugin.models.log.latest('The canvas could not be made')).toBeUndefined();
    const second = gated();
    viewer = await createStructViewer(plugin, el, undefined, { canvasHost: second.maker });
    second.gates[0].done();
    await viewer.settle();
    expect(plugin.views.value).toHaveLength(1);
  });
});
