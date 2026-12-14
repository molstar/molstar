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

  /** The kinds of the messages that arrive at `port` */
  function hear(port: MessagePort) {
    const kinds: string[] = [];
    port.addEventListener('message', (e) => kinds.push(e.data?.kind));
    return kinds;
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
    port.dispatchEvent(new Event('error'));
    expect(client.isLocal).toBe(true);
    expect(await result).toEqual(expected);
  });

  it('sends a grid once, moved only if told to', async () => {
    const { client, other } = connect();
    const kinds = hear(other);
    const copied = createGrid();
    const handle = client.addGrid(copied);
    await handle.compute(params);
    await handle.compute({ isoLevel: 0.1 });
    expect(copied.data.length).toBe(N ** 3);
    expect(kinds).toEqual(['isosurface-hello', 'isosurface-grid', 'isosurface-compute', 'isosurface-compute']);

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
    port.dispatchEvent(new Event('error'));
    await expect(moved.compute(params)).rejects.toThrow('lost with its worker');
    expect(await handle.compute(params)).toBeDefined();

    const waiting = handle.compute(params);
    const other = connect(false);
    const never = other.client.addGrid(createGrid()).compute(params);
    other.client.dispose();
    await expect(never).rejects.toThrow('disposed');
    expect(await waiting).toBeDefined();
  });

  it('is one of any number on a port, beside its other messages', async () => {
    const { client, port, other } = connect();
    const expected = await computeIsosurface(createGrid(), params);
    const heard: unknown[] = [];
    port.onmessage = (e) => heard.push(e.data);
    expect(await client.addGrid(createGrid()).compute(params)).toEqual(expected);

    // made once the worker said it serves, its grid and request of the same numbers as the other's
    const second = new IsosurfaceClient(port);
    const level = { isoLevel: 0.1 };
    const [a, b] = await Promise.all([
      client.addGrid(createGrid()).compute(params),
      second.addGrid(createGrid()).compute(level),
    ]);
    expect(a).toEqual(expected);
    expect(b).toEqual(await computeIsosurface(createGrid(), level));
    expect(second.isLocal).toBe(false);

    // its end is not the other's
    second.dispose();
    expect(await client.addGrid(createGrid()).compute(params)).toEqual(expected);

    for (const message of [null, 'text', { kind: 'other' }]) {
      other.postMessage(message);
      port.postMessage(message);
    }
    expect(await client.addGrid(createGrid()).compute(params)).toEqual(expected);
    expect(heard.filter((m: any) => !m?.kind?.startsWith('isosurface-'))).toEqual([null, 'text', { kind: 'other' }]);
  });

  it('hears an abort from the moment of the request: while the worker starts, while another is computed', async () => {
    const starting = connect(false).client.addGrid(createGrid());
    const abort = new AbortController();
    const early = starting.compute(params, { signal: abort.signal });
    abort.abort(new Error('early'));
    await expect(early).rejects.toThrow('early');

    for (const client of [connect().client, new IsosurfaceClient()]) {
      const handle = client.addGrid(createGrid());
      const abort = new AbortController();
      const first = handle.compute(params, { surface: 'a' });
      const waiting = handle.compute(params, { surface: 'a', signal: abort.signal });
      abort.abort(new Error('waiting'));
      await expect(waiting).rejects.toThrow('waiting');
      expect(await first).toBeDefined();
      // and none is left in the way
      expect(await handle.compute(params, { surface: 'a' })).toBeDefined();
    }
  });

  it('rejects a request that cannot be posted, and no other', async () => {
    const { client } = connect();
    const handle = client.addGrid(createGrid());
    const uncloneable = { isoLevel: 0.4, transform: (() => 0) as never };
    const gone = createGrid();
    structuredClone(gone.data, { transfer: [gone.data.buffer as ArrayBuffer] });
    const results = await Promise.allSettled([
      handle.compute(params),
      handle.compute(uncloneable, { surface: 'a' }),
      handle.compute(params, { surface: 'a' }),
      client.addGrid(gone, { transfer: true }).compute(params),
      handle.compute(params),
    ]);
    expect(results.map((r) => r.status)).toEqual(['fulfilled', 'rejected', 'fulfilled', 'rejected', 'fulfilled']);
    expect(client.isLocal).toBe(false);
  });

  it('computes here what was asked when its port closes or its worker fails meanwhile', async () => {
    const expected = await computeIsosurface(createGrid(), params);
    const closed = connect();
    const a = closed.client.addGrid(createGrid()).compute(params);
    closed.other.close();
    expect(await a).toEqual(expected);
    expect(closed.client.isLocal).toBe(true);

    for (const type of ['error', 'messageerror']) {
      const { client, port } = connect();
      const handle = client.addGrid(createGrid());
      await handle.compute(params);
      const inFlight = handle.compute(params);
      port.dispatchEvent(new Event(type));
      expect(client.isLocal).toBe(true);
      expect(await inFlight).toEqual(expected);
    }
  });

  it('keeps a grid released until the surfaces asked of it are settled', async () => {
    const served = connect();
    const kinds = hear(served.other);
    const late = connect(false);
    // served, not serving yet, without a worker
    for (const client of [served.client, late.client, new IsosurfaceClient()]) {
      for (const _ of [0, 1]) {
        const handle = client.addGrid(createGrid());
        const results = [1, 2, 3].map(() => handle.compute(params, { surface: 'a' }));
        const other = handle.compute(params);
        handle.release();
        await expect(handle.compute(params)).rejects.toThrow('released');
        if (client === late.client) serveIsosurface(late.other);
        expect((await Promise.all([...results, other])).map((r) => !!r)).toEqual([true, false, true, true]);
      }
    }
    // the worker's let go too, after the last of its surfaces
    expect(kinds.filter((k) => k === 'isosurface-release').length).toBe(2);
    expect(kinds.lastIndexOf('isosurface-release')).toBe(kinds.length - 1);
  });

  it('disposed, rejects what runs here too, and its worker drops what it holds of it', async () => {
    const local = new IsosurfaceClient();
    const handle = local.addGrid(createGrid());
    const results = [handle.compute(params, { surface: 'a' }), handle.compute(params, { surface: 'a' })];
    local.dispose();
    for (const r of results) await expect(r).rejects.toThrow('disposed');
    await expect(handle.compute(params)).rejects.toThrow('disposed');

    const { client, port, other } = connect();
    const asked: any[] = [];
    other.addEventListener('message', (e) => asked.push(e.data));
    const held = client.addGrid(createGrid());
    await held.compute(params);
    const last = held.compute(params);
    client.dispose();
    await expect(last).rejects.toThrow('disposed');
    // asked again in its name, the grid is not there
    const request = { ...asked.find((m) => m.kind === 'isosurface-compute'), request: 99 };
    const reply = new Promise<any>((resolve) => {
      port.addEventListener('message', (e) => e.data.request === 99 && resolve(e.data));
    });
    port.postMessage(request);
    expect((await reply).message).toContain('no isosurface grid');
    expect(asked.map((m) => m.kind)).toContain('isosurface-end');
  });

  it('sends the part of a buffer its grid is a view of, and leaves the rest alone', async () => {
    const { client, other } = connect();
    const received: ArrayBuffer[] = [];
    other.addEventListener(
      'message',
      (e) => e.data.kind === 'isosurface-grid' && received.push(e.data.grid.data.buffer),
    );
    const expected = await computeIsosurface(createGrid(), params);
    const { data } = createGrid();
    const createView = () => {
      const all = new Float32Array(4 * data.length);
      all.set(data, data.length);
      return { all, grid: { data: all.subarray(data.length, 2 * data.length), dimensions: [N, N, N] as const } };
    };
    for (const transfer of [false, true]) {
      const { all, grid } = createView();
      expect(await client.addGrid(grid, { transfer }).compute(params)).toEqual(expected);
      expect(all.length).toBe(4 * data.length);
    }
    expect(received.map((b) => b.byteLength)).toEqual([data.byteLength, data.byteLength]);

    // moved, a buffer is empty for its other views too
    const grid = createGrid();
    const view = new Uint8Array(grid.data.buffer);
    expect(await client.addGrid(grid, { transfer: true }).compute(params)).toEqual(expected);
    expect(view.length).toBe(0);
  });
});
