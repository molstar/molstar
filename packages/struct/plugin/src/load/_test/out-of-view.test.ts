/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A load out of view beside a camera somebody placed (plugin › Loading, Out of view); on a real canvas:
// `features/camera/_test/placed-webgpu.test.ts`.

import { afterEach, beforeEach, describe, expect, it } from 'vitest';
import type { LoadEvent } from '../types.js';
import type { StructPluginInternals } from '../../plugin.js';
import { standInCanvasHost } from '../../testing-canvas.js';
import { close, entry, makeFull, person, serve, server } from './held-server.js';

beforeEach(serve);
afterEach(close);

async function scene(target: number[]) {
  server.open = true;
  const p = (await makeFull()) as StructPluginInternals;
  const { host, canvas3d } = standInCanvasHost();
  await p.attachCanvas(host);
  await entry(p, '1crn', person);
  await p.settle();
  const [x, y, z] = target;
  await p.commands.run('camera.set', { camera: { position: [x, y, z + 100], target: [x, y, z] } }, person);
  Object.assign(canvas3d, { isCameraPlaced: true });
  const heard: LoadEvent['outOfView'][] = [];
  p.registry.listen('loaded', (e) => heard.push((e as LoadEvent).outOfView));
  return { p, heard };
}

describe('a load beside a camera somebody placed', () => {
  it('out of view: a person’s is shown; another’s, or with the behavior off, is said', async () => {
    const { p, heard } = await scene([300, 0, 0]);
    expect(await entry(p, '1cbs', person)).toMatchObject({ message: 'Loaded 1CBS' });
    const said = { message: 'Loaded 1GRM; out of view', value: { outOfView: true } };
    await p.commands.run('camera.set', { camera: { position: [300, 0, 100], target: [300, 0, 0] } }, person);
    expect(await entry(p, '1grm', { origin: 'script' })).toMatchObject(said);
    await p.behaviors.setEnabled('camera.behavior.frame-on-load', false);
    await p.commands.run('history.undo');
    expect(await entry(p, '1grm', person)).toMatchObject(said);
    expect(heard).toEqual(['shown', 'left', 'left']);
  });

  it('in view: nothing is said, nothing moves', async () => {
    const { p, heard } = await scene([9, 9, 7]);
    const r = await p.commands.run('data.load-entry', { ids: '1crn', copy: true }, { origin: 'script' });
    expect(r).toMatchObject({ message: 'Loaded 1CRN' });
    expect(heard).toEqual([undefined]);
  });
});
