/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it } from 'vitest';
import { computeIsosurface, type IsosurfaceGrid } from '../isosurface.js';
import { IsosurfaceClient, serveIsosurface } from '../isosurface-worker.js';

const N = 10;

function createGrid(): IsosurfaceGrid {
  const data = Float32Array.from({ length: N ** 3 }, (_, i) => Math.sin(i % N) + Math.cos(Math.floor(i / N)));
  return { data, dimensions: [N, N, N] };
}

describe('an isosurface client', () => {
  const ports: MessagePort[] = [];
  afterEach(() => {
    for (const port of ports.splice(0)) port.close();
  });

  function connect(serve = true) {
    const { port1, port2 } = new MessageChannel();
    ports.push(port1, port2);
    if (serve) serveIsosurface(port2);
    return { client: new IsosurfaceClient(port1), port: port1, other: port2 };
  }

  const params = { isoLevel: 0.4, groups: true };

  it('gives what the function gives: served, without a port, after a failure', async () => {
    const expected = await computeIsosurface(createGrid(), params);
    expect(expected.vertexCount).toBeGreaterThan(0);

    const served = connect();
    expect(await served.client.addGrid(createGrid()).compute(params)).toEqual(expected);
    expect(served.client.isLocal).toBe(false);

    const local = new IsosurfaceClient();
    expect(local.isLocal).toBe(true);
    expect(await local.addGrid(createGrid()).compute(params)).toEqual(expected);

    // refused before it served: a grid to transfer was not sent, so nothing is lost
    const { client, port } = connect(false);
    const result = client.addGrid(createGrid(), { transfer: true }).compute(params);
    (port as any).onerror({ message: 'refused' });
    expect(client.isLocal).toBe(true);
    expect(await result).toEqual(expected);
  });

  it('sends a grid once, moved only if told to', async () => {
    const { client, other } = connect();
    const serve = other.onmessage!;
    const kinds: string[] = [];
    other.onmessage = (e) => {
      kinds.push(e.data.kind);
      serve.call(other, e);
    };
    const copied = createGrid();
    const handle = client.addGrid(copied);
    await handle.compute(params);
    await handle.compute({ isoLevel: 0.1 });
    expect(copied.data.length).toBe(N ** 3);
    expect(kinds).toEqual(['isosurface-grid', 'isosurface-compute', 'isosurface-compute']);

    const moved = createGrid();
    const handle2 = client.addGrid(moved, { transfer: true });
    const surface = await handle2.compute(params);
    expect(surface!.vertexCount).toBeGreaterThan(0);
    expect(moved.data.length).toBe(0);
    handle2.release();
    await expect(handle2.compute(params)).rejects.toThrow('released');
  });

  it('computes one request of a surface at a time, of those waiting the latest', async () => {
    const { client } = connect();
    const handle = client.addGrid(createGrid());
    const levels = [0.1, 0.2, 0.3, 0.4];
    const results = await Promise.all(levels.map((isoLevel) => handle.compute({ isoLevel }, { surface: 'a' })));
    expect(results.map((r) => !!r)).toEqual([true, false, false, true]);
    expect(results[3]).toEqual(await computeIsosurface(createGrid(), { isoLevel: 0.4 }));
    // and the next one after them
    expect(await handle.compute({ isoLevel: 0.2 }, { surface: 'a' })).toBeDefined();
  });

  it('rejects with an abort, an error of the other end, its disposal', async () => {
    const { client, port } = connect();
    const handle = client.addGrid(createGrid());
    const abort = new AbortController();
    const aborted = handle.compute(params, { signal: abort.signal });
    abort.abort(new Error('not needed'));
    await expect(aborted).rejects.toThrow('not needed');

    const bad = client.addGrid({ data: new Float32Array(3), dimensions: [2, 2, 2] });
    await expect(bad.compute(params)).rejects.toThrow('3 values for a grid of 2 × 2 × 2');

    // a grid moved to a worker that fails is lost
    const moved = client.addGrid(createGrid(), { transfer: true });
    await moved.compute(params);
    (port as any).onerror({});
    await expect(moved.compute(params)).rejects.toThrow('lost with its worker');
    expect(await handle.compute(params)).toBeDefined();

    const waiting = handle.compute(params);
    const other = connect(false);
    const never = other.client.addGrid(createGrid()).compute(params);
    other.client.dispose();
    await expect(never).rejects.toThrow('disposed');
    expect(await waiting).toBeDefined();
  });
});
