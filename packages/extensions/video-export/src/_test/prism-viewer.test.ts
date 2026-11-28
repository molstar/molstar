/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * Developed in collaboration with Anyfold <https://anyfold.ai/>
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { ApiModuleKey } from '@molstar/prism-viewer/api/area';
import { DefaultPrismViewerSpec } from '@molstar/prism-viewer/default-spec';
import { createPrismViewerHeadless } from '@molstar/prism-viewer/headless';
import type { LazyViewerExtension, ViewerExtension } from '@molstar/prism-viewer/spec';
import type { PrismViewer } from '@molstar/prism-viewer/viewer';
import { afterEach, describe, expect, it, vi } from 'vitest';
import { Mp4OutputFormat, WebMOutputFormat } from 'mediabunny';
import { cropOf, FormatCodecs, VideoExportExtension } from '../prism-viewer.js';
import { LazyVideoExport, VideoCommands, VideoOperations } from '../prism-viewer-stub.js';

// The video export in the Prism viewer on a headless viewer (parity.md §6): no canvas, so no frame is rendered (WebGL
// and WebCodecs are the browser's); what is tested is the stub, the load, the checks before rendering and the refusals.

// The canvas' hold, made to wait for a context that does not come back until its signal aborts.
const hold = vi.hoisted(() => ({ calls: 0 }));
vi.mock('@molstar/prism-viewer/sources/canvas-presence', () => ({
  holdCanvas: (_plugin: unknown, o: { signal?: AbortSignal } = {}) => {
    hold.calls++;
    return new Promise((_resolve, reject) => o.signal?.addEventListener('abort', () => reject(o.signal!.reason)));
  },
}));

const viewers: PrismViewer[] = [];
afterEach(async () => {
  for (const v of viewers.splice(0)) await v.dispose();
});

async function viewer(ext: ViewerExtension | LazyViewerExtension, modules?: readonly ApiModuleKey[]) {
  const base = DefaultPrismViewerSpec();
  const v = await createPrismViewerHeadless({
    spec: { ...base, extensions: [...(base.extensions ?? []), ext] },
    ...(modules ? { modules } : {}),
  });
  viewers.push(v);
  return v;
}

describe('the video-export extension in the Prism viewer', () => {
  it('is a stub until first used: its operations and commands are there before it loads', async () => {
    const v = await viewer(LazyVideoExport);
    expect(v.extensions.status('video-export')?.value).toBe('stub');
    for (const op of Object.values(VideoOperations)) expect(v.api.describe(op.id)?.definition.title).toBe(op.title);
    for (const id of Object.values(VideoCommands)) expect(v.managers.commands.get(id)).toBeDefined();
    // Without a canvas the export cannot run, and says so before loading anything.
    const r = await v.api.run('video.export', {});
    expect(r.ok || r.code).toBe('unavailable');
    expect(v.extensions.status('video-export')?.value).toBe('stub');
    // Cancelling (nothing runs) loads it, and the real operation answers.
    const c = await v.api.run('video.cancel', {});
    expect(c.ok && c.unchanged).toBe(true);
    expect(v.extensions.status('video-export')?.value).toBe('loaded');
  });

  it('loads as its stub declares it', async () => {
    const ext = await LazyVideoExport.load();
    expect(ext).toBe(VideoExportExtension);
    const v = await viewer(LazyVideoExport);
    expect(await v.extensions.load('video-export')).toBe(true);
    for (const op of LazyVideoExport.stub.operations ?? []) {
      const def = v.api.describe(op.id)?.definition;
      expect(def?.title).toBe(op.title);
      expect(def?.undoable).toBe(op.undoable);
      expect(def?.modules).toEqual(op.modules);
    }
    for (const c of LazyVideoExport.stub.commands ?? []) expect(v.managers.commands.get(c.id)?.title).toBe(c.title);
    expect(ext.skills?.map((s) => s.id)).toEqual(LazyVideoExport.stub.skills?.map((s) => s.id));
    // Still no canvas: the loaded operation refuses too, saying why.
    const r = await v.api.video!.export({});
    expect(r.ok ? 'ok' : r.code).toBe('unavailable');
    expect(r.ok ? '' : r.message).toMatch(/canvas/);
  });

  it('checks the animation and the size before it needs the canvas', async () => {
    // A host that says it has a canvas, on a plugin that has none: the checks come first, then the refusal.
    const v = await viewer(VideoExportExtension, ['canvas', 'files', 'network']);
    const video = v.api.video!;
    const options = (v.api.describe('video.export')?.params.animation as PD.Select<string>).options;
    expect(options.map(([n]) => n)).toEqual(
      expect.arrayContaining(['built-in.animate-camera-spin', 'built-in.animate-camera-rock']),
    );
    expect((await video.export({ animation: 'no-such-animation' })).ok).toBe(false);
    // Snapshots need some.
    const snapshots = await video.export({ animation: 'built-in.animate-state-snapshots' });
    expect(snapshots.ok ? 'ok' : snapshots.code).toBe('blocked');
    const params = await video.export({ params: { noSuchParam: 1 } });
    expect(params.ok ? 'ok' : params.code).toBe('invalid');
    const size = await video.export({ size: 'custom', width: 64, height: 64 });
    expect(size.ok ? 'ok' : size.code).toBe('invalid');
    // A codec its format cannot hold.
    const codec = await video.export({ format: 'webm', codec: 'avc' });
    expect(codec.ok ? 'ok' : codec.code).toBe('invalid');
    const spin = await video.export({ animation: 'built-in.animate-camera-spin', duration: 2, fps: 24 });
    expect(spin.ok ? 'ok' : spin.code).toBe('unavailable');
    // Not a step: an export changes nothing the history keeps.
    expect(v.managers.history.steps.value.length).toBe(0);
  });

  it('can be stopped while it waits for the canvas', async () => {
    const v = await viewer(VideoExportExtension, ['canvas', 'files', 'network']);
    // A canvas whose context was released and does not come back.
    const plugin = v.plugin as unknown as { canvas3d: unknown; helpers: { viewportScreenshot: unknown } };
    plugin.canvas3d = {};
    plugin.helpers.viewportScreenshot = {};
    const running = v.api.video!.export({ animation: 'built-in.animate-camera-spin', duration: 1, fps: 24 });
    await new Promise((r) => setTimeout(r, 0));
    expect(hold.calls).toBe(1);
    // A second export is refused while the first waits; Stop ends the wait.
    const second = await v.api.video!.export({ animation: 'built-in.animate-camera-spin', duration: 1, fps: 24 });
    expect(second.ok ? 'ok' : second.code).toBe('blocked');
    const c = await v.api.video!.cancel();
    expect(c.ok && !c.unchanged).toBe(true);
    const r = await running;
    expect(r.ok ? 'ok' : r.code).toBe('aborted');
    plugin.canvas3d = undefined;
    plugin.helpers.viewportScreenshot = undefined;
  });

  it('brings its commands and its skill', async () => {
    const v = await viewer(VideoExportExtension);
    for (const id of Object.values(VideoCommands)) expect(v.managers.commands.get(id)).toBeDefined();
    expect(VideoExportExtension.skills?.[0].tools.map((t) => t.operation)).toEqual(['video.export', 'video.cancel']);
    const r = await v.api.video!.cancel();
    expect(r.ok && r.unchanged).toBe(true);
  });

  it("offers each format's codecs as the encoder's outputs hold them", () => {
    expect([...FormatCodecs.mp4].sort()).toEqual(
      new Mp4OutputFormat()
        .getSupportedVideoCodecs()
        .filter((c) => c !== 'prores')
        .sort(),
    );
    expect([...FormatCodecs.webm].sort()).toEqual(new WebMOutputFormat().getSupportedVideoCodecs().sort());
  });

  it('renders the crop it is given, kept inside the frame; the whole frame without one', () => {
    expect(cropOf(undefined)).toEqual({ x: 0, y: 0, width: 1, height: 1 });
    expect(cropOf({ x: 0.2, y: 0.1, width: 0.5, height: 0.6 })).toEqual({ x: 0.2, y: 0.1, width: 0.5, height: 0.6 });
    expect(cropOf({ x: 0.9, y: -1, width: 0.5, height: 0 })).toMatchObject({ x: 0.9, y: 0, height: 0.05 });
  });
});
