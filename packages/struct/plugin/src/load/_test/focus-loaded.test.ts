/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `focus.behavior.loaded-already` (plugin › Loading, Loaded already): asked for again by a person, a structure that is
// there to be seen is brought into view as Focus does; a script's or a page's call only gets the answer.

import { afterEach, beforeEach, describe, expect, it } from 'vitest';
import type { StructPlugin } from '../../plugin.js';
import { standInCanvasHost } from '../../testing-canvas.js';
import { close, entry, makeFull, person, serve, server, steps } from './held-server.js';

beforeEach(serve);
afterEach(close);

const url = (p: StructPlugin, o: object) => p.commands.run('data.load-url', { url: 'https://a.test/1crn.cif' }, o);
const ways = [
  ['its address', url],
  ['its entry', (p: StructPlugin, o: object) => entry(p, '1crn', o)],
  ['an index', (p: StructPlugin, o: object) => p.commands.run('data.load-entry', { ids: 'P12345', source: 'ix' }, o)],
] as const;

async function scene(ids = '1crn') {
  server.open = true;
  const p = await makeFull();
  const canvas = standInCanvasHost(undefined, { deferredReset: true });
  await p.attachCanvas(canvas.host);
  let time = 0;
  const rest = async () => {
    await p.settle();
    for (let i = 0; i < 40; i++) canvas.canvas3d.tick((time += 16) as never);
    await p.settle();
  };
  expect(await entry(p, ids, person)).toMatchObject({ ok: true });
  await rest();
  await p.commands.run('camera.set', { camera: { position: [300, 0, 0], target: [200, 0, 0] } }, person);
  await rest();
  const place = () => {
    const s = canvas.canvas3d.camera.getSnapshot();
    return [...s.position, ...s.target].map((x) => Math.round(x));
  };
  const focused = () =>
    (p.models as unknown as { focus: { state?: { structures: string[] } } }).focus.state?.structures;
  return { p, rest, place, focused, ids: p.models.scene.roots.value.map((n) => n.id) };
}

describe('a structure loaded already', () => {
  it.each(ways)('comes into view for a person, and the camera goes back, asked for by %s', async (_way, load) => {
    const { p, rest, place, focused, ids } = await scene();
    const [from, before] = [place(), steps(p).length];
    expect(await load(p, person)).toMatchObject({
      result: { changed: false },
      message: expect.stringMatching(/is loaded already: Load a copy$/),
    });
    await rest();
    expect(focused()).toEqual(ids);
    expect(place()).not.toEqual(from);
    expect(steps(p)).toHaveLength(before);
    await p.commands.run('focus.clear', {}, person);
    await rest();
    expect(place()).toEqual(from);
  });

  it.each([
    ['a page’s call', {}],
    ['a script’s', { origin: 'script' }],
    ['an agent’s', { origin: 'person', pressed: false }],
  ] as const)('is only said for %s: no camera moved', async (_who, who) => {
    const { p, rest, place, focused } = await scene();
    const from = place();
    for (const [, load] of ways) expect(await load(p, who)).toMatchObject({ result: { changed: false } });
    await rest();
    expect([focused(), place()]).toEqual([undefined, from]);
  });

  it('several: together; hidden in part: what is hidden stays hidden; one hidden among them: not that one', async () => {
    const { p, rest, focused, ids } = await scene('1crn 1cbs');
    await entry(p, '1crn 1cbs', person);
    await rest();
    expect(focused()).toEqual(ids);
    await p.commands.run('focus.clear', {}, person);
    const [part] = p.models.scene.children(ids[0], 'components').value;
    await p.commands.run('scene.set-visibility', { node: part.id, visible: false }, person);
    await entry(p, '1crn', person);
    await rest();
    expect([focused(), p.models.scene.get(part.id)?.visible]).toEqual([[ids[0]], false]);
    await p.commands.run('focus.clear', {}, person);
    await p.commands.run('data.load-url', { url: 'https://a.test/1crn.cif', copy: true }, person);
    await p.commands.run('scene.set-visibility', { node: ids[0], visible: false }, person);
    await url(p, person);
    await rest();
    expect(focused()).toEqual([p.models.scene.roots.value.at(-1)!.id]);
  });

  it('a map is only said to be there', async () => {
    const { p, rest, place, focused } = await scene();
    const map = () => p.commands.run('data.load-url', { url: 'https://a.test/map.ccp4' }, person);
    expect(await map()).toMatchObject({ ok: true });
    await rest();
    const from = place();
    expect(await map()).toMatchObject({ result: { changed: false } });
    await rest();
    expect([focused(), place()]).toEqual([undefined, from]);
  });
});
