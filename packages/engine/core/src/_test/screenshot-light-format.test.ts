/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// @vitest-environment jsdom

import { Subject } from 'rxjs';
import { describe, expect, it, vi } from 'vitest';
import type { LightMode } from '@molstar/graphics/canvas3d/light-mode';
import type { PluginContext } from '@molstar/engine/context';
import type { Task } from '@molstar/core/task';
import { ViewportScreenshotHelper } from '../util/viewport-screenshot.js';

// The image export's format follows the light mode until another is picked: JPEG HDR in the HDR mode, PNG otherwise.
// A copy is a PNG in any format: the clipboard takes no other image. On a stand-in plugin (the light mode, the settings
// event and the task runner the helper reads; no canvas: the drawing is stubbed).

function standIn(mode: LightMode) {
  const settingsUpdated = new Subject<void>();
  const plugin = {
    lightMode: mode,
    events: { canvas3d: { settingsUpdated } },
    log: { message: () => {}, error: () => {} },
    runTask: <T>(task: Task<T>) => task.run(),
  };
  const set = (m: LightMode) => {
    plugin.lightMode = m;
    settingsUpdated.next();
  };
  return { helper: new ViewportScreenshotHelper(plugin as unknown as PluginContext), set };
}

describe('the screenshot helper’s format', () => {
  it('is JPEG HDR in the HDR light mode and PNG out of it, from the start', () => {
    const { helper, set } = standIn('hdr');
    expect(helper.values.format).toEqual({ name: 'jpeg-hdr', params: { quality: 0.9, headroom: 4 } });
    set('natural');
    expect(helper.values.format.name).toBe('png');
    set('hdr');
    expect(helper.values.format.name).toBe('jpeg-hdr');
    helper.dispose();
  });

  it('stays PNG for a transparent image in the HDR light mode (JPEG keeps no alpha)', () => {
    const { helper, set } = standIn('hdr');
    expect(helper.values.format.name).toBe('jpeg-hdr');
    helper.behaviors.values.next({ ...helper.values, transparent: true });
    expect(helper.values.format.name).toBe('png');
    set('natural');
    set('hdr');
    expect(helper.values.format.name).toBe('png');
    helper.behaviors.values.next({ ...helper.values, transparent: false });
    expect(helper.values.format.name).toBe('jpeg-hdr');
    helper.dispose();
  });

  it('stays as picked, whatever the light mode', () => {
    const { helper, set } = standIn('classic');
    expect(helper.values.format.name).toBe('png');
    helper.behaviors.values.next({ ...helper.values, format: { name: 'jpeg', params: { quality: 0.8 } } });
    set('hdr');
    set('classic');
    expect(helper.values.format).toEqual({ name: 'jpeg', params: { quality: 0.8 } });
    helper.dispose();
  });

  it('is read once a capture, and kept while it runs: a light mode changed meanwhile followed when it ends', async () => {
    const { helper, set } = standIn('classic');
    let drawn!: () => void;
    const draw = vi.fn(() => new Promise<undefined>((resolve) => (drawn = () => resolve(undefined))));
    const h = helper as unknown as { draw: typeof draw; canvas: HTMLCanvasElement };
    h.draw = draw;
    h.canvas.toBlob = (cb, type) => cb(new Blob([], { type }));
    const blob = helper.getImageBlob();
    await vi.waitFor(() => expect(draw).toHaveBeenCalled());
    // the light mode changed while the image is drawn: the format as the capture read it
    set('hdr');
    expect(helper.values.format.name).toBe('png');
    drawn();
    expect((await blob).type).toBe('image/png');
    // the capture over: the light mode followed
    expect(helper.values.format.name).toBe('jpeg-hdr');
    // the values set again with the light mode and transparency as they were: the format kept (another one picked stays)
    helper.behaviors.values.next({ ...helper.values, format: { name: 'webp', params: {} } as never });
    expect(helper.values.format.name).toBe('webp');
    helper.dispose();
  });

  it('copies a PNG in the HDR mode, the standard image only', async () => {
    const { helper } = standIn('hdr');
    const draw = vi.fn(async () => undefined);
    const h = helper as unknown as { draw: typeof draw; canvas: HTMLCanvasElement };
    h.draw = draw;
    h.canvas.toBlob = (cb, type) => cb(new Blob([], { type }));
    const written: Record<string, Blob>[] = [];
    vi.stubGlobal(
      'ClipboardItem',
      class {
        constructor(readonly items: Record<string, Blob>) {}
      },
    );
    vi.stubGlobal('navigator', {
      clipboard: {
        write: async (items: { items: Record<string, Blob> }[]) => written.push(...items.map((i) => i.items)),
      },
    });
    await helper.copyToClipboard();
    expect(draw).toHaveBeenCalledWith(expect.anything(), { name: 'png', params: {} });
    expect(written.map((i) => Object.keys(i))).toEqual([['image/png']]);
    expect(written[0]['image/png'].type).toBe('image/png');
    helper.dispose();
  });
});
