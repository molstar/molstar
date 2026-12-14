/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Isosurfaces computed on another thread: `serveIsosurface` there, an `IsosurfaceClient` here. Who makes the worker is
// its user's matter: a worker's module is one call, `serveIsosurface(self)`, built as the user's build does it. Nothing
// here starts one, and without one the client computes on its own thread.
//
// Any number of clients may ask over one port, and other messages may pass through it: both ends add listeners, never
// take the port's handlers, every message has a `kind` of its own and the id of the client it is of, and the rest are
// left alone.

import { UUID } from '@molstar/core/util/uuid';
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

/** From a client; `client` is its id */
type Request = { client: string } & (
  | { kind: 'isosurface-hello' }
  | { kind: 'isosurface-grid'; id: number; grid: IsosurfaceGrid }
  | { kind: 'isosurface-release'; id: number }
  | { kind: 'isosurface-compute'; request: number; id: number; params: IsosurfaceParams; progress: boolean }
  | { kind: 'isosurface-abort'; request: number }
  /** the client is done: what it asked for is aborted, its grids let go */
  | { kind: 'isosurface-end' }
);

type Reply =
  /** to a client's hello, and to all (no `client`) as the serving starts: a hello sent before may not have been heard */
  | { kind: 'isosurface-ready'; client?: string }
  | { kind: 'isosurface-progress'; client: string; request: number; done: number; total: number }
  | { kind: 'isosurface-result'; client: string; request: number; surface: Isosurface }
  | { kind: 'isosurface-error'; client: string; request: number; message: string };

/**
 * Hears the messages of `port`, and `ends`, the events after which no more come, beside whoever else listens to it;
 * returns what stops it
 */
function listen(port: IsosurfacePort, onMessage: (data: any) => void, ends: readonly string[], onEnd: () => void) {
  const p = port as any;
  // all but Node's `Worker`, an event emitter
  const isTarget = typeof p.addEventListener === 'function';
  const listeners: [string, (x: any) => void][] = [
    ['message', isTarget ? (event: { data: unknown }) => onMessage(event.data) : onMessage],
    ...ends.map((type): [string, () => void] => [type, onEnd]),
  ];
  for (const [type, f] of listeners) isTarget ? p.addEventListener(type, f) : p.on(type, f);
  // a `MessagePort` delivers nothing to its listeners until started
  p.start?.();
  return () => {
    for (const [type, f] of listeners) isTarget ? p.removeEventListener(type, f) : p.off(type, f);
  };
}

/** Computes the isosurfaces asked for over `port` (`IsosurfaceClient`s at its other end), holding the grids given */
export function serveIsosurface(port: IsosurfacePort) {
  const clients = new Map<string, { grids: Map<number, IsosurfaceGrid>; running: Map<number, AbortController> }>();
  const getClient = (id: string) => {
    let client = clients.get(id);
    if (!client) clients.set(id, (client = { grids: new Map(), running: new Map() }));
    return client;
  };
  const end = (id: string) => {
    for (const abort of clients.get(id)?.running.values() ?? []) abort.abort();
    clients.delete(id);
  };
  const reply = (message: Reply, transfer: ArrayBuffer[] = []) => port.postMessage(message, { transfer });

  const compute = async (message: Request & { kind: 'isosurface-compute' }) => {
    const { client, request, id, params, progress } = message;
    const { grids, running } = getClient(client);
    const abort = new AbortController();
    running.set(request, abort);
    try {
      const grid = grids.get(id);
      if (!grid) throw new Error(`no isosurface grid ${id}`);
      const onProgress = progress
        ? (done: number, total: number) => reply({ kind: 'isosurface-progress', client, request, done, total })
        : undefined;
      const surface = await computeIsosurface(grid, params, { signal: abort.signal, onProgress });
      if (abort.signal.aborted) return;
      reply({ kind: 'isosurface-result', client, request, surface }, getIsosurfaceBuffers(surface));
    } catch (e) {
      // whoever aborted knows
      if (abort.signal.aborted) return;
      reply({ kind: 'isosurface-error', client, request, message: e instanceof Error ? e.message : String(e) });
    } finally {
      running.delete(request);
    }
  };

  listen(
    port,
    (message: Request) => {
      switch (message?.kind) {
        case 'isosurface-hello':
          reply({ kind: 'isosurface-ready', client: message.client });
          break;
        case 'isosurface-grid':
          getClient(message.client).grids.set(message.id, message.grid);
          break;
        case 'isosurface-release':
          clients.get(message.client)?.grids.delete(message.id);
          break;
        case 'isosurface-compute':
          compute(message);
          break;
        case 'isosurface-abort':
          clients.get(message.client)?.running.get(message.request)?.abort();
          break;
        case 'isosurface-end':
          end(message.client);
          break;
      }
    },
    ['close'],
    () => [...clients.keys()].forEach(end),
  );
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
  /** Lets the grid go once the surfaces already asked of it are settled; asked later they are refused */
  release(): void;
}

interface HeldGrid {
  readonly id: number;
  /** none once moved to the worker, or let go */
  grid?: IsosurfaceGrid;
  readonly transfer: boolean;
  sent: boolean;
  released: boolean;
  /** the requests of it not settled yet */
  requests: number;
}

/** A surface asked for, until it is settled (`IsosurfaceClient.settle`) */
interface Asked {
  readonly id: number;
  readonly grid: HeldGrid;
  readonly params: IsosurfaceParams;
  readonly options: IsosurfaceRequestOptions;
  readonly resolve: (surface: Isosurface | undefined) => void;
  readonly reject: (reason: unknown) => void;
  readonly onAbort: () => void;
  /** computed by the worker, or here with what stops it; neither while it waits */
  state?: 'sent' | AbortController;
}

/**
 * Asks for isosurfaces over a port to `serveIsosurface`, beside any other clients of it. Without a port, or after its
 * failure (an `error`, its `close`, a message that cannot be read), they are computed on this thread, pausing, with the
 * same results. Every request settles, but for a worker that says nothing: one that starts and never serves, or that is
 * terminated before `dispose` (a page is not told), leaves its requests waiting. The port stays its owner's
 */
export class IsosurfaceClient {
  private state: 'starting' | 'ready' | 'local' | 'disposed';
  private readonly id = UUID.create22() as string;
  private nextId = 1;
  /** all not settled yet by id, in the order asked */
  private readonly asked = new Map<number, Asked>();
  /** per named surface the request under way and the one to follow it */
  private readonly surfaces = new Map<string, { current: Asked; waiting?: Asked }>();
  private readonly unlisten?: () => void;

  constructor(private readonly port?: IsosurfacePort) {
    this.state = port ? 'starting' : 'local';
    if (!port) return;
    this.unlisten = listen(
      port,
      (message) => this.receive(message),
      ['error', 'messageerror', 'close', 'exit'],
      () => this.fail(),
    );
    // answered where the worker serves already
    this.tell({ kind: 'isosurface-hello', client: this.id });
  }

  /** Whether the surfaces are computed on this thread */
  get isLocal() {
    return this.state === 'local';
  }

  /**
   * A grid to ask surfaces of, copied to the worker at its first use. With `transfer` its buffer is moved there: its
   * array, and any other view of the buffer, is then empty here, and the grid is lost with a worker that fails. An array
   * that is a view of a part of its buffer is copied, that part alone, with `transfer` too: the rest is not the grid's
   */
  addGrid(grid: IsosurfaceGrid, options: { transfer?: boolean } = {}): IsosurfaceGridHandle {
    const held: HeldGrid = {
      id: this.nextId++,
      grid,
      transfer: !!options.transfer,
      sent: false,
      released: false,
      requests: 0,
    };
    return {
      compute: (params, options = {}) => this.ask(held, params, options),
      release: () => {
        if (held.released) return;
        held.released = true;
        this.letGo(held);
      },
    };
  }

  /** Rejects what is not settled yet, computed there or here, and anything asked later; the worker lets its grids go */
  dispose() {
    if (this.state === 'disposed') return;
    this.leave('disposed');
    // none follows another: `start` refuses it
    for (const asked of [...this.asked.values()]) this.settle(asked, () => asked.reject(new Error(Disposed)));
  }

  private ask(grid: HeldGrid, params: IsosurfaceParams, options: IsosurfaceRequestOptions) {
    return new Promise<Isosurface | undefined>((resolve, reject) => {
      const { signal, surface } = options;
      signal?.throwIfAborted();
      if (this.state === 'disposed') throw new Error(Disposed);
      if (grid.released) throw new Error('the isosurface grid was released');

      const onAbort = () => this.drop(asked, signal!.reason);
      const asked: Asked = { id: this.nextId++, grid, params, options, resolve, reject, onAbort };
      grid.requests += 1;
      this.asked.set(asked.id, asked);
      signal?.addEventListener('abort', onAbort);

      const entry = surface === undefined ? undefined : this.surfaces.get(surface);
      if (entry) {
        const { waiting } = entry;
        entry.waiting = asked;
        if (waiting) this.settle(waiting, () => waiting.resolve(undefined));
      } else {
        if (surface !== undefined) this.surfaces.set(surface, { current: asked });
        this.start(asked);
      }
    });
  }

  /** The one end of a request: lets go what it holds and starts the one that waits for it */
  private settle(asked: Asked, end: () => void) {
    if (!this.asked.delete(asked.id)) return;
    const { grid, options, onAbort } = asked;
    options.signal?.removeEventListener('abort', onAbort);
    end();
    grid.requests -= 1;
    this.letGo(grid);

    const { surface } = options;
    const entry = surface === undefined ? undefined : this.surfaces.get(surface);
    if (!entry) return;
    if (entry.waiting === asked) {
      entry.waiting = undefined;
    } else if (entry.current === asked) {
      const { waiting } = entry;
      if (waiting) {
        this.surfaces.set(surface!, { current: waiting });
        this.start(waiting);
      } else {
        this.surfaces.delete(surface!);
      }
    }
  }

  /** Rejects a request and stops its computation */
  private drop(asked: Asked, reason: unknown) {
    const { state } = asked;
    this.settle(asked, () => asked.reject(reason));
    if (state === 'sent') this.tell({ kind: 'isosurface-abort', client: this.id, request: asked.id });
    else state?.abort();
  }

  private letGo(grid: HeldGrid) {
    if (!grid.released || grid.requests > 0) return;
    grid.grid = undefined;
    if (grid.sent && this.state === 'ready') this.tell({ kind: 'isosurface-release', client: this.id, id: grid.id });
    grid.sent = false;
  }

  private start(asked: Asked) {
    // nothing is sent before the worker serves, so a grid to move is not lost with one that never starts
    if (this.state === 'starting') return;
    try {
      if (this.state === 'disposed') throw new Error(Disposed);
      if (this.state === 'ready') this.send(asked);
      else this.compute(asked);
    } catch (e) {
      this.settle(asked, () => asked.reject(e));
    }
  }

  /** Throws where the message cannot be posted (parameters or a grid that cannot be cloned): its own request's failure */
  private send(asked: Asked) {
    const { grid, params, options } = asked;
    const client = this.id;
    if (!grid.sent) {
      const { dimensions, axisOrder } = grid.grid!;
      let { data } = grid.grid!;
      const { buffer } = data;
      const transfer: ArrayBuffer[] = [];
      // a shared buffer is neither copied nor moved
      if (buffer instanceof ArrayBuffer) {
        const isPart = data.byteLength !== buffer.byteLength;
        // a clone of a view is one of its whole buffer
        if (isPart) data = data.slice() as typeof data;
        if (isPart || grid.transfer) transfer.push(data.buffer as ArrayBuffer);
        this.post({ kind: 'isosurface-grid', client, id: grid.id, grid: { data, dimensions, axisOrder } }, transfer);
        if (!isPart && grid.transfer) grid.grid = undefined;
      } else {
        this.post({ kind: 'isosurface-grid', client, id: grid.id, grid: { data, dimensions, axisOrder } });
      }
      grid.sent = true;
    }
    this.post({
      kind: 'isosurface-compute',
      client,
      request: asked.id,
      id: grid.id,
      params,
      progress: !!options.onProgress,
    });
    asked.state = 'sent';
  }

  private compute(asked: Asked) {
    const { grid, params, options } = asked;
    if (!grid.grid) throw new Error('the isosurface grid was lost with its worker');
    const abort = new AbortController();
    asked.state = abort;
    // with options always, thus pausing: this thread may have more to do
    computeIsosurface(grid.grid, params, { signal: abort.signal, onProgress: options.onProgress }).then(
      (surface) => this.settle(asked, () => asked.resolve(surface)),
      (e) => this.settle(asked, () => asked.reject(e)),
    );
  }

  private post(message: Request, transfer: ArrayBuffer[] = []) {
    this.port!.postMessage(message, { transfer });
  }

  /** Posts what no request waits for: a port that cannot is one without anything to tell */
  private tell(message: Request) {
    try {
      this.post(message);
    } catch {
      // gone
    }
  }

  private receive(message: Reply) {
    if (message?.kind === 'isosurface-ready') {
      if (this.state !== 'starting' || (message.client !== undefined && message.client !== this.id)) return;
      this.state = 'ready';
      this.startAll();
      return;
    }
    if (message?.client !== this.id) return;
    const asked = this.asked.get(message.request);
    if (!asked) return;
    switch (message.kind) {
      case 'isosurface-progress':
        try {
          asked.options.onProgress?.(message.done, message.total);
        } catch (e) {
          // as where it is computed here: the request's failure, not the port's listener's
          this.drop(asked, e);
        }
        return;
      case 'isosurface-result':
        this.settle(asked, () => asked.resolve(message.surface));
        return;
      case 'isosurface-error':
        this.settle(asked, () => asked.reject(new Error(message.message)));
        return;
    }
  }

  /** The worker is gone or never came: what it was asked is computed here */
  private fail() {
    if (this.state === 'local' || this.state === 'disposed') return;
    this.leave('local');
    this.startAll();
  }

  private leave(state: 'local' | 'disposed') {
    const hadWorker = this.state === 'starting' || this.state === 'ready';
    this.state = state;
    // aborts what the worker computes for this client; one that failed another's message may still be there
    if (hadWorker) this.tell({ kind: 'isosurface-end', client: this.id });
    this.unlisten?.();
    for (const asked of this.asked.values()) {
      if (asked.state instanceof AbortController) asked.state.abort();
      asked.state = undefined;
    }
  }

  /** Starts, in the order asked, all that does not wait for another of its surface */
  private startAll() {
    for (const asked of [...this.asked.values()]) {
      const { surface } = asked.options;
      if (surface === undefined || this.surfaces.get(surface)?.current === asked) {
        if (this.asked.has(asked.id) && !asked.state) this.start(asked);
      }
    }
  }
}

const Disposed = 'the isosurface client was disposed';
