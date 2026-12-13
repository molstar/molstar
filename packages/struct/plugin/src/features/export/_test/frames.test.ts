/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { afterAll, beforeAll, beforeEach, describe, expect, it } from 'vitest';
import type { SceneTestPlugin } from '../../../models/_test/scene-fixture.js';
import { sceneTestPlugin } from '../../../models/_test/scene-fixture.js';
import { standInCanvasHost } from '../../canvas/_test/stand-in.js';
import { frameRegion } from '../render.js';
import { fakeImagePass, pixelAt, withImagePass } from './fake-pass.js';

// The frame renderer below `export.image` (plugin › Canvas › Image, The frame renderer): the plan resolved and the
// pass prepared once, each frame raw RGBA on demand, the overlays drawn in; for a run that holds the export lane.

let p: SceneTestPlugin;
beforeAll(async () => {
  p = await sceneTestPlugin();
});
afterAll(() => p.dispose());
beforeEach(() => p.plugin.detachCanvas());

describe('the frame renderer', () => {
  it('with no view it rejects (struct.view.none); a refused size rejects with the refusal, before any render', async () => {
    await expect(p.models.export.frames({ size: 'hd' })).rejects.toMatchObject({ code: 'struct.view.none' });
    const fake = fakeImagePass();
    await p.plugin.attachCanvas(withImagePass(standInCanvasHost(), fake).host);
    await expect(p.models.export.frames({ size: { width: 17000, height: 17000 } })).rejects.toMatchObject({
      code: 'struct.export.too-large',
    });
    expect(fake.calls).toHaveLength(0);
  });

  it('resolves once; each frame sets the props again and reads the scene as RGBA, the overlays in the props', async () => {
    const fake = fakeImagePass();
    await p.plugin.attachCanvas(withImagePass(standInCanvasHost(), fake).host);
    const frames = await p.models.export.frames({ size: { width: 64, height: 48 }, overlays: { axes: true } });
    expect([frames.width, frames.height, frames.plan.width]).toEqual([64, 48, 64]);
    const props = fake.props.length;
    const a = await frames.frame();
    const b = await frames.frame();
    expect(a.length).toBe(64 * 48 * 4);
    // the content's pixel at the middle is the pass's
    expect([...a.subarray((24 * 64 + 32) * 4, (24 * 64 + 32) * 4 + 4)]).toEqual([...pixelAt(32, 24)]);
    expect(b).toEqual(a);
    // two reads; the props resolved once and set again before each frame (the pass is shared: a preview may run
    // between frames), the same each time
    expect(fake.calls).toHaveLength(2);
    expect(fake.props.length).toBe(props + 2);
    expect(fake.props.at(-1)).toEqual(fake.props[props - 1]);
    const axes = (fake.props.at(-1)!.cameraHelper as { axes: { name: string } }).axes;
    expect(axes.name).not.toBe('off');
  });

  it("a drawn crop every frame; sides rounded down to the encoder's alignment (1291 → 1290 for H.264)", async () => {
    expect(frameRegion(1291, 721, 'none', 2)).toEqual({ x: 0, y: 0, width: 1290, height: 720, rounded: true });
    expect(frameRegion(1290, 720, 'auto', 2)).toEqual({ x: 0, y: 0, width: 1290, height: 720, rounded: false });
    const fake = fakeImagePass();
    await p.plugin.attachCanvas(withImagePass(standInCanvasHost(), fake).host);
    const frames = await p.models.export.frames({
      size: { width: 201, height: 100 },
      crop: { x: 0.5, y: 0, width: 0.5, height: 1 },
      align: 2,
    });
    expect([frames.width, frames.height]).toEqual([100, 100]);
    const px = await frames.frame();
    expect(px.length).toBe(100 * 100 * 4);
    expect(fake.calls.at(-1)?.options?.region).toEqual({ x: 101, y: 0, width: 100, height: 100 });
  });

  it("a crop's sides made even outward (a pixel more of the frame), at the frame's edge from its start; an image's not", async () => {
    // 577 high from 100: 578, the box grown at its end; nothing cut, so nothing to say
    const box = { x: 0.1, y: 0.1, width: 0.5, height: 0.577 };
    expect(frameRegion(1000, 1000, box, 2)).toEqual({ x: 100, y: 100, width: 500, height: 578, rounded: false });
    // ending at the frame's edge: grown at its start
    const edge = { x: 0.509, y: 0, width: 0.491, height: 1 };
    expect(frameRegion(1000, 1000, edge, 2)).toEqual({ x: 508, y: 0, width: 492, height: 1000, rounded: false });
    // with its Expand (3 px a side), then made even: 506 × 583 → 506 × 584
    expect(frameRegion(1000, 1000, { ...box, expand: 3 }, 2)).toEqual({
      x: 97,
      y: 97,
      width: 506,
      height: 584,
      rounded: false,
    });
    // the whole of an odd side: inward (its edge), said
    expect(frameRegion(1001, 1000, { x: 0, y: 0, width: 1, height: 1 }, 2)).toMatchObject({
      width: 1000,
      rounded: true,
    });
    const fake = fakeImagePass();
    await p.plugin.attachCanvas(withImagePass(standInCanvasHost(), fake).host);
    const frames = await p.models.export.frames({
      size: { width: 1000, height: 1000 },
      crop: box,
      format: 'rgba',
      align: 2,
    });
    expect([frames.width, frames.height]).toEqual([500, 578]);
    // an image's crop as drawn: no encoder's alignment
    const image = await p.plugin.commands.run('export.image', {
      size: { width: 1000, height: 1000 },
      crop: box,
      format: 'rgba',
    });
    expect(image.ok, image.message).toBe(true);
    expect((image.value as Uint8Array).length).toBe(500 * 577 * 4);
  });

  it('a draft (a sample read for what it draws): no multi-sampling, the path tracer off; a frame otherwise as asked', async () => {
    const fake = fakeImagePass();
    await p.plugin.attachCanvas(withImagePass(standInCanvasHost(), fake).host);
    const props = () => fake.props.at(-1) as { multiSample: { mode: string }; illumination: { enabled: boolean } };
    await (await p.models.export.frames({ size: { width: 64, height: 48 }, draft: true })).frame();
    expect(props().multiSample.mode).toBe('off');
    expect(props().illumination.enabled).toBe(false);
    await (await p.models.export.frames({ size: { width: 64, height: 48 } })).frame();
    expect(props().multiSample.mode).toBe('on');
  });

  it('an aborted signal stops a frame between tiles', async () => {
    const fake = fakeImagePass();
    await p.plugin.attachCanvas(withImagePass(standInCanvasHost(), fake).host);
    const frames = await p.models.export.frames({ size: { width: 64, height: 48 } });
    const stop = new AbortController();
    stop.abort();
    await expect(frames.frame(stop.signal)).rejects.toThrow('Aborted');
  });
});
