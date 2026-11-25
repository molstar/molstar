/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { BehaviorSubject, Subject } from 'rxjs';
import { describe, expect, it } from 'vitest';
import type { Canvas3D, Canvas3DContext } from '@molstar/graphics/canvas3d/canvas3d';
import type { Representation } from '@molstar/graphics/repr/representation';
import { PluginContext } from '@molstar/plugin/context';
import { Cartoon } from '@molstar/plugin/registry/structure/cartoon';
import { PluginStateObject } from '@molstar/plugin/state/objects';
import { Mmcif } from '@molstar/plugin/state/formats/trajectory/mmcif';

// Attaching a canvas after a load, detaching it keeping the scene (`attachCanvas3d`, `detachCanvas3d`), on a canvas
// stand-in that records what it is given (a real one draws in the native GL suite: the headless plugin's attach test).

function canvasStandIn() {
  const added: Representation.Any[] = [];
  const removed: Representation.Any[] = [];
  const updated: Representation.Any[] = [];
  const streams = {
    click: new Subject<never>(),
    drag: new Subject<never>(),
    hover: new Subject<never>(),
    resize: new Subject<never>(),
    keyDown: new Subject<never>(),
    keyUp: new Subject<never>(),
    isPresenting: new BehaviorSubject(false),
    requestFailed: new Subject<string>(),
    contextChanged: new Subject<never>(),
    outOfMemory: new Subject<string>(),
    representationFailed: new Subject<never>(),
  };
  const canvas3d = {
    interaction: { click: streams.click, drag: streams.drag, hover: streams.hover },
    input: { resize: streams.resize, keyDown: streams.keyDown, keyUp: streams.keyUp },
    xr: { isPresenting: streams.isPresenting, requestFailed: streams.requestFailed },
    contextChanged: streams.contextChanged,
    outOfMemory: streams.outOfMemory,
    representationFailed: streams.representationFailed,
    add: (r: Representation.Any) => added.push(r),
    remove: (r: Representation.Any) => removed.push(r),
    update: (r: Representation.Any) => updated.push(r),
    commit: () => {},
    syncVisibility: () => {},
    requestResize: () => {},
    cancelAnimationFrame: () => {},
    dispose: () => {},
  } as unknown as Canvas3D;
  const observed = () => Object.values(streams).filter((s) => s.observed).length;
  return { canvas3d, context: { dispose: () => {} } as unknown as Canvas3DContext, added, removed, updated, observed };
}

async function loadedPlugin() {
  const plugin = new PluginContext({ registry: [Mmcif, Cartoon], behaviors: [] });
  await plugin.init();
  const cif = readFileSync(new URL('../../../../../data/examples/1cbs_updated.cif', import.meta.url), 'utf8');
  const data = await plugin.builders.data.rawData({ data: cif });
  const trajectory = await plugin.builders.structure.parseTrajectory(data, 'mmcif');
  const model = await plugin.builders.structure.createModel(trajectory);
  const structure = await plugin.builders.structure.createStructure(model);
  const polymer = await plugin.builders.structure.tryCreateComponentStatic(structure, 'polymer');
  const cartoon = await plugin.builders.structure.representation.addRepresentation(polymer!, { type: 'cartoon' });
  return { plugin, structure, cartoon };
}

const reprOf = (plugin: PluginContext, ref: string) => {
  const obj = plugin.state.data.cells.get(ref)!.obj;
  if (!PluginStateObject.isRepresentation3D(obj)) throw new Error('not a representation');
  return obj.data.repr;
};

describe('attachCanvas3d after a load', () => {
  it('adds the representations that exist, their visibility kept', async () => {
    const { plugin, cartoon } = await loadedPlugin();
    plugin.state.data.updateCellState(cartoon.ref, { isHidden: true });
    expect(plugin.canvas3d).toBeUndefined();

    const canvas = canvasStandIn();
    plugin.attachCanvas3d(canvas.canvas3d, canvas.context);
    const repr = reprOf(plugin, cartoon.ref);
    expect(canvas.added).toEqual([repr]);
    expect(repr.state.visible).toBe(false);
    expect(repr.state.syncManually).toBe(true);
    expect(plugin.canvas3d).toBe(canvas.canvas3d);
    await plugin.canvas3dInitialized;
    plugin.dispose();
  });

  it('adds what is made after it (the sync behavior), and refuses a second canvas', async () => {
    const plugin = new PluginContext({ registry: [Mmcif, Cartoon], behaviors: [] });
    await plugin.init();
    const canvas = canvasStandIn();
    plugin.attachCanvas3d(canvas.canvas3d, canvas.context);
    expect(canvas.added).toEqual([]);
    expect(() => plugin.attachCanvas3d(canvasStandIn().canvas3d, canvas.context)).toThrow(/already attached/);
    plugin.dispose();
  });
});

describe('detachCanvas3d', () => {
  it('keeps the scene: representations removed from the canvas, not destroyed, its streams no longer followed', async () => {
    const { plugin, cartoon } = await loadedPlugin();
    const canvas = canvasStandIn();
    plugin.attachCanvas3d(canvas.canvas3d, canvas.context);
    expect(canvas.observed()).toBeGreaterThan(0);

    const repr = reprOf(plugin, cartoon.ref);
    const detached = plugin.detachCanvas3d();
    expect(detached).toEqual({ canvas3d: canvas.canvas3d, canvas3dContext: canvas.context });
    expect(canvas.removed).toEqual([repr]);
    expect(canvas.observed()).toBe(0);
    expect(plugin.canvas3d).toBeUndefined();
    expect(plugin.canvas3dContext).toBeUndefined();
    expect(plugin.state.data.cells.get(cartoon.ref)!.status).toBe('ok');
    expect(reprOf(plugin, cartoon.ref)).toBe(repr);
    expect(repr.renderObjects.length).toBeGreaterThan(0);
    expect(plugin.detachCanvas3d()).toBeUndefined();

    // attaching again draws the scene
    const again = canvasStandIn();
    plugin.attachCanvas3d(again.canvas3d, again.context);
    expect(again.added).toEqual([repr]);
    plugin.dispose();
    expect(again.observed()).toBe(0);
  });
});
