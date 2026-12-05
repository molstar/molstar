/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import type { StructPlugin } from '@molstar/struct-plugin';
import { manualClock, testStructPlugin } from '@molstar/struct-plugin/testing';
import { standInCanvasHost } from '@molstar/struct-plugin/testing-canvas';
import { afterEach, describe, expect, it, vi } from 'vitest';
import { DebugHelpers } from '../struct-plugin.js';

// Debug helpers' Struct* plugin part (the package's `_spec`, Plugin part), lazy, on the default spec with the stand-in
// view; the helpers themselves (scenes of the graphics layer) replaced by recording ones: what is registered on each
// canvas's registry, and when.

vi.mock('../struct/helpers.js', async (importOriginal) => {
  const real = await importOriginal<typeof import('../struct/helpers.js')>();
  return {
    ...real,
    makeHelpers: (_ctx: unknown, _parent: unknown, props: object) =>
      real.DebugHelperNames.map((name) => [name, { name, props }] as const),
  };
});

/** A debug registry that records what it is given. */
function fakeRegistry() {
  const events: string[] = [];
  const entries = new Map<string, unknown>();
  const props: object[] = [];
  return {
    events,
    entries,
    props,
    registry: {
      ctx: {},
      parent: {},
      register: (name: string) => (events.push(`register ${name}`), entries.set(name, {})),
      unregister: (name: string) => (events.push(`unregister ${name}`), entries.delete(name)),
      setProps: (p: object) => props.push(p),
    },
  };
}

let plugin: StructPlugin | undefined;
afterEach(async () => {
  await plugin?.dispose();
  plugin = undefined;
});

async function setup() {
  plugin = await testStructPlugin({
    features: DefaultStructPluginSpec().features,
    replace: true,
    extensions: [DebugHelpers],
    clock: manualClock(),
  });
  const fake = fakeRegistry();
  const standIn = standInCanvasHost();
  Object.assign(standIn.canvas3d, { debugRegistry: fake.registry });
  return { plugin, fake, standIn };
}

const run = (p: StructPlugin, args: object) =>
  p.commands.run('debug-helpers.set' as never, args as never, { origin: 'person' } as never) as Promise<{
    ok: boolean;
    detail?: { code?: string };
  }>;
const options = (p: StructPlugin) =>
  (p.models.ext['debug-helpers'] as { debug: { options: { value: Record<string, boolean> } } } | undefined)?.debug
    .options.value;

describe('debug helpers (Struct* plugin part)', () => {
  it('is lazy and off: the command listed from the stub, the first run loads it, all eight options false', async () => {
    const { plugin: p } = await setup();
    const state = () => p.extensions.list.value.find((e) => e.id === 'debug-helpers')?.state;
    expect(state()).toBe('stub');
    expect(p.commands.get('debug-helpers.set')).toBeDefined();
    expect(options(p)).toBeUndefined();
    expect((await run(p, {})).ok).toBe(true);
    expect(state()).toBe('loaded');
    const o = options(p)!;
    expect(Object.keys(o)).toHaveLength(8);
    expect(Object.values(o).every((v) => v === false)).toBe(true);
  });

  it('registers the five helpers on the canvas attached, passes the options as they change, unregisters when it goes', async () => {
    const { plugin: p, fake, standIn } = await setup();
    await run(p, {});
    await p.attachCanvas(standIn.host);
    expect(fake.events).toEqual([
      'register bounding-sphere',
      'register clip-object',
      'register mesh',
      'register image',
      'register direct-volume',
    ]);
    expect(fake.props.at(-1)).toMatchObject({ objectBoundingSpheres: false, meshNormals: false });
    expect((await run(p, { objectBoundingSpheres: true, meshNormals: true })).ok).toBe(true);
    expect(options(p)).toMatchObject({ objectBoundingSpheres: true, meshNormals: true, imageEdges: false });
    expect(fake.props.at(-1)).toMatchObject({ objectBoundingSpheres: true, meshNormals: true, imageEdges: false });
    // a command that changes nothing writes nothing
    const n = fake.props.length;
    await run(p, { meshNormals: true });
    expect(fake.props.length).toBe(n);
    await p.dispose();
    plugin = undefined;
    expect(fake.entries.size).toBe(0);
  });

  it('a canvas attached after the load gets the helpers with the options already set', async () => {
    const { plugin: p, fake, standIn } = await setup();
    await run(p, { clipObjects: true });
    expect(fake.events).toEqual([]);
    await p.attachCanvas(standIn.host);
    expect(fake.entries.size).toBe(5);
    expect(fake.props.at(-1)).toMatchObject({ clipObjects: true });
  });
});
