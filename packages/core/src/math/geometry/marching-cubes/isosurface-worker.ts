/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Isosurfaces computed on another thread: `serveIsosurface` there, an `IsosurfaceClient` here. Who makes the worker is
// its user's matter: a worker's module is one call, `serveIsosurface(self)`, built as the user's build does it. Nothing
// here starts one, and without one the client computes on its own thread.

import {
  computeIsosurface,
  getIsosurfaceBuffers,
  type Isosurface,
  type IsosurfaceGrid,
  type IsosurfaceOptions,
  type IsosurfaceParams,
} from './isosurface.js';

/** What both sides speak through: a `Worker`, a worker's `self`, a `MessagePort`, Node's `parentPort` and `Worker` */
export interface IsosurfacePort {
  postMessage(message: any, options?: any): void;
}

type Request =
  | { kind: 'isosurface-grid'; id: number; grid: IsosurfaceGrid }
  | { kind: 'isosurface-release'; id: number }
  | { kind: 'isosurface-compute'; request: number; id: number; params: IsosurfaceParams; progress: boolean }
  | { kind: 'isosurface-abort'; request: number };

type Reply =
  | { kind: 'isosurface-ready' }
  | { kind: 'isosurface-progress'; request: number; done: number; total: number }
  | { kind: 'isosurface-result'; request: number; surface: Isosurface }
  | { kind: 'isosurface-error'; request: number; message: string };

/** The messages of `port` to `handler`, and its failure, if it can, to `onError` */
function listen(port: IsosurfacePort, handler: (data: any) => void, onError?: (error: Error) => void) {
  const p = port as any;
  if (typeof p.addEventListener !== 'function' && typeof p.on === 'function') {
    // Node's `Worker`
    p.on('message', handler);
    if (onError) {
      p.on('error', onError);
      p.on('exit', () => onError(new Error('the isosurface worker ended')));
    }
    return;
  }
  p.onmessage = (event: { data: unknown }) => handler(event.data);
  if (onError) {
    p.onerror = (event: { message?: string }) =>
      onError(new Error(event?.message || 'the isosurface worker failed or could not start'));
  }
}

/** Computes the isosurfaces asked for over `port` (an `IsosurfaceClient` at its other end), holding the grids given */
export function serveIsosurface(port: IsosurfacePort) {
  const grids = new Map<number, IsosurfaceGrid>();
  const running = new Map<number, AbortController>();
  const reply = (message: Reply, transfer: ArrayBuffer[] = []) => port.postMessage(message, { transfer });

  const compute = async (message: Request & { kind: 'isosurface-compute' }) => {
    const { request, id, params, progress } = message;
    const abort = new AbortController();
    running.set(request, abort);
    try {
      const grid = grids.get(id);
      if (!grid) throw new Error(`no isosurface grid ${id}`);
      const onProgress = progress
        ? (done: number, total: number) => reply({ kind: 'isosurface-progress', request, done, total })
        : undefined;
      const surface = await computeIsosurface(grid, params, { signal: abort.signal, onProgress });
      reply({ kind: 'isosurface-result', request, surface }, getIsosurfaceBuffers(surface));
    } catch (e) {
      // whoever aborted knows
      if (!abort.signal.aborted) {
        reply({ kind: 'isosurface-error', request, message: e instanceof Error ? e.message : String(e) });
      }
    } finally {
      running.delete(request);
    }
  };

  listen(port, (message: Request) => {
    switch (message?.kind) {
      case 'isosurface-grid':
        grids.set(message.id, message.grid);
        break;
      case 'isosurface-release':
        grids.delete(message.id);
        break;
      case 'isosurface-compute':
        compute(message);
        break;
      case 'isosurface-abort':
        running.get(message.request)?.abort();
        break;
    }
  });
  reply({ kind: 'isosurface-ready' });
}

export interface IsosurfaceRequestOptions extends IsosurfaceOptions {
  /**
   * The surface asked for, by a name of the caller's: one request of a name is computed at a time, and of those waiting
   * only the latest, the others giving `undefined`. Why: a level dragged asks faster than it is answered
   */
  readonly surface?: string;
}

/** A grid of an `IsosurfaceClient`, held until released */
export interface IsosurfaceGridHandle {
  /** `computeIsosurface` of the grid; `undefined` where a later request of the same `surface` took its place */
  compute(params: IsosurfaceParams, options?: IsosurfaceRequestOptions): Promise<Isosurface | undefined>;
  release(): void;
}

interface Pending {
  readonly grid: HeldGrid;
  readonly params: IsosurfaceParams;
  readonly options: IsosurfaceRequestOptions;
  resolve(surface: Isosurface | undefined): void;
  reject(reason: unknown): void;
}

interface HeldGrid {
  readonly id: number;
  /** none once transferred */
  grid?: IsosurfaceGrid;
  transfer: boolean;
  sent: boolean;
  released: boolean;
}

/**
 * Asks for isosurfaces over a port to `serveIsosurface`. Without a port, or after its failure, they are computed on this
 * thread, pausing, with the same results. The port stays its owner's, who ends the worker after `dispose`. Requests wait
 * for the other end to serve: a worker that starts and never does leaves them waiting
 */
export class IsosurfaceClient {
  private state: 'starting' | 'ready' | 'local' | 'disposed';
  private nextId = 1;
  private readonly requests = new Map<number, Pending>();
  /** asked before the worker said it is there: nothing is sent, so a grid to transfer is not lost with a refused one */
  private early: Pending[] = [];
  private readonly surfaces = new Map<string, { waiting?: () => void; drop?: () => void }>();

  constructor(private readonly port?: IsosurfacePort) {
    this.state = port ? 'starting' : 'local';
    if (port) {
      listen(
        port,
        (message) => this.receive(message),
        () => this.fail(),
      );
    }
  }

  /** Whether the surfaces are computed on this thread */
  get isLocal() {
    return this.state === 'local';
  }

  /**
   * A grid to ask surfaces of. It is copied to the worker at its first use, or with `transfer` moved there: its array is
   * then empty here, and lost with a worker that fails
   */
  addGrid(grid: IsosurfaceGrid, options: { transfer?: boolean } = {}): IsosurfaceGridHandle {
    const held: HeldGrid = {
      id: this.nextId++,
      grid,
      transfer: !!options.transfer,
      sent: false,
      released: false,
    };
    return {
      compute: (params, options = {}) => this.request(held, params, options),
      release: () => {
        if (held.released) return;
        held.released = true;
        held.grid = undefined;
        if (held.sent && this.state === 'ready') this.send({ kind: 'isosurface-release', id: held.id });
      },
    };
  }

  private request(grid: HeldGrid, params: IsosurfaceParams, options: IsosurfaceRequestOptions) {
    const run = () => this.run(grid, params, options);
    const { surface } = options;
    if (surface === undefined) return run();

    const current = this.surfaces.get(surface);
    if (!current) {
      const entry = {};
      this.surfaces.set(surface, entry);
      return this.runSurface(surface, run);
    }
    current.drop?.();
    return new Promise<Isosurface | undefined>((resolve) => {
      current.drop = () => resolve(undefined);
      current.waiting = () => resolve(this.runSurface(surface, run));
    });
  }

  /** `run`, then what waits for the same surface */
  private async runSurface(surface: string, run: () => Promise<Isosurface | undefined>) {
    try {
      return await run();
    } finally {
      const { waiting } = this.surfaces.get(surface)!;
      if (waiting) {
        this.surfaces.set(surface, {});
        waiting();
      } else {
        this.surfaces.delete(surface);
      }
    }
  }

  private run(grid: HeldGrid, params: IsosurfaceParams, options: IsosurfaceRequestOptions) {
    return new Promise<Isosurface | undefined>((resolve, reject) => {
      options.signal?.throwIfAborted();
      this.start({ grid, params, options, resolve, reject });
    });
  }

  private start(pending: Pending) {
    const { grid, params, options, resolve, reject } = pending;
    if (this.state === 'disposed') {
      reject(new Error('the isosurface client was disposed'));
    } else if (grid.released) {
      reject(new Error('the isosurface grid was released'));
    } else if (this.state === 'local') {
      if (!grid.grid) {
        reject(new Error('the isosurface grid was lost with its worker'));
      } else {
        // always pausing: this thread may have more to do
        computeIsosurface(grid.grid, params, { signal: options.signal, onProgress: options.onProgress ?? noop }).then(
          resolve,
          reject,
        );
      }
    } else if (this.state === 'starting') {
      this.early.push(pending);
    } else {
      this.sendRequest(pending);
    }
  }

  private sendRequest(pending: Pending) {
    const { grid, params, options } = pending;
    if (!grid.sent) {
      const { buffer } = grid.grid!.data;
      // a shared buffer is neither copied nor moved
      const transfer = grid.transfer && buffer instanceof ArrayBuffer ? [buffer] : [];
      this.send({ kind: 'isosurface-grid', id: grid.id, grid: grid.grid! }, transfer);
      grid.sent = true;
      if (grid.transfer) grid.grid = undefined;
    }
    const request = this.nextId++;
    const { signal } = options;
    const abort = () => {
      if (this.requests.delete(request)) this.send({ kind: 'isosurface-abort', request });
      pending.reject(signal!.reason);
    };
    const done = () => signal?.removeEventListener('abort', abort);
    this.requests.set(request, {
      ...pending,
      resolve: (surface) => {
        done();
        pending.resolve(surface);
      },
      reject: (reason) => {
        done();
        pending.reject(reason);
      },
    });
    signal?.addEventListener('abort', abort);
    this.send({ kind: 'isosurface-compute', request, id: grid.id, params, progress: !!options.onProgress });
  }

  private send(message: Request, transfer: ArrayBuffer[] = []) {
    this.port!.postMessage(message, { transfer });
  }

  private receive(message: Reply) {
    if (message?.kind === 'isosurface-ready') {
      if (this.state === 'starting') {
        this.state = 'ready';
        this.startEarly();
      }
      return;
    }
    const pending = this.requests.get(message?.request);
    if (!pending) return;
    switch (message.kind) {
      case 'isosurface-progress':
        pending.options.onProgress?.(message.done, message.total);
        return;
      case 'isosurface-result':
        this.requests.delete(message.request);
        pending.resolve(message.surface);
        return;
      case 'isosurface-error':
        this.requests.delete(message.request);
        pending.reject(new Error(message.message));
        return;
    }
  }

  /** The worker is gone or never came: what it was asked is computed here */
  private fail() {
    if (this.state !== 'local' && this.state !== 'disposed') this.stop('local');
  }

  /** Rejects what is not answered yet and anything asked later */
  dispose() {
    this.stop('disposed');
  }

  private stop(state: 'local' | 'disposed') {
    this.state = state;
    const asked = [...this.requests.values()];
    this.requests.clear();
    for (const pending of asked) this.start(pending);
    this.startEarly();
  }

  private startEarly() {
    const { early } = this;
    this.early = [];
    for (const pending of early) {
      if (pending.options.signal?.aborted) pending.reject(pending.options.signal.reason);
      else this.start(pending);
    }
  }
}

function noop() {}
