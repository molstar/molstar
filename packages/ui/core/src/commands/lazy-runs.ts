/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Lazy runs (commands §4.2.1): a command whole but its run (the stub: id, title, params, `when`, `check`, …: the one
// definition), and a chunk loaded at the first run that gives the runs by id. Why: an app's commands it rarely runs cost
// the bundle their definitions only, and a stub never disagrees with its code. DOM-free, generic over the definition
// (`CommandDefinition` or a host's own with a `run`).

/** A command without its run: the definition, all of it. */
export type CommandStub<D extends { run: unknown }> = Omit<D, 'run'>;

/** What a chunk gives: each stub's run by its id. */
export type CommandRuns<D extends { run: unknown }> = Readonly<Record<string, D['run']>>;

/**
 * Why a lazy run failed: the chunk did not load, its `make` threw, it has no run for the id, the owner went during the
 * load.
 */
export type LazyRunFailure = 'load-failed' | 'make-failed' | 'missing-run' | 'disposed';

export interface LazyRunsOptions {
  /** False once the owner is gone: a load that settles after makes nothing (`disposed`). */
  alive?(): boolean;
  /**
   * The error each failure throws (a host's coded error, so a run's outcome carries its code, commands §4.6). Default: an
   * `Error` with `code` `commands.lazy.<failure>`.
   */
  error?(failure: LazyRunFailure, info: { readonly id: string; readonly cause?: unknown }): Error;
}

const Messages: Readonly<Record<LazyRunFailure, (id: string, cause: unknown) => string>> = {
  'load-failed': (id, cause) =>
    `The code of "${id}" could not be loaded: ${cause instanceof Error ? cause.message : String(cause)}`,
  'make-failed': (id, cause) =>
    `The code of "${id}" could not be made: ${cause instanceof Error ? cause.message : String(cause)}`,
  'missing-run': (id) => `The loaded code has no run for "${id}".`,
  disposed: (id) => `"${id}" was removed while its code loaded.`,
};

function defaultError(failure: LazyRunFailure, info: { readonly id: string; readonly cause?: unknown }): Error {
  const e = new Error(
    Messages[failure](info.id, info.cause),
    info.cause === undefined ? undefined : { cause: info.cause },
  );
  return Object.assign(e, { code: `commands.lazy.${failure}` });
}

/** What `loading` gives, or, once `signal` aborts first, its reason thrown: a load that never settles holds no run. */
function unlessAborted<T>(loading: Promise<T>, signal: AbortSignal): Promise<T> {
  return new Promise<T>((resolve, reject) => {
    const abort = () => reject(signal.reason);
    signal.addEventListener('abort', abort, { once: true });
    loading.then(resolve, reject).finally(() => signal.removeEventListener('abort', abort));
  });
}

/**
 * The stubs with a run each (commands §4.2.1). `load` fetches the chunk at the first run and keeps it (two first runs
 * share one load, each failing with its own id; a failed load is not kept, so the next run tries again); `make` gives
 * its runs once, only while `alive` (a throw is `make-failed`, tried again next run). An id the chunk lacks is `missing-run`, never a
 * `TypeError`. A run whose signal aborts while it loads ends with the signal's reason and never runs; the load goes on
 * for the others.
 */
export function lazyRuns<
  D extends { readonly id: string; run: (args: any, ctx: any, signal: AbortSignal, options: any) => unknown },
  M,
>(
  stubs: readonly CommandStub<D>[],
  load: () => Promise<M>,
  make: (chunk: M) => CommandRuns<D>,
  options: LazyRunsOptions = {},
): D[] {
  const error = options.error ?? defaultError;
  let loading: Promise<M> | undefined;
  let runs: CommandRuns<D> | undefined;
  const runOf = async (id: string, signal: AbortSignal): Promise<D['run']> => {
    signal.throwIfAborted();
    // one load for every waiting run; each run's error names its own id
    loading ??= load().catch((cause: unknown) => {
      loading = undefined;
      throw cause;
    });
    let chunk: M;
    try {
      chunk = await unlessAborted(loading, signal);
    } catch (cause) {
      signal.throwIfAborted();
      throw error('load-failed', { id, cause });
    }
    if (options.alive && !options.alive()) throw error('disposed', { id });
    try {
      runs ??= make(chunk);
    } catch (cause) {
      throw error('make-failed', { id, cause });
    }
    const run = Object.hasOwn(runs, id) ? runs[id] : undefined;
    if (typeof run !== 'function') throw error('missing-run', { id });
    return run;
  };
  return stubs.map((s) => {
    const run = async (args: unknown, ctx: unknown, signal: AbortSignal, options: unknown) => {
      const loaded = await runOf(s.id, signal);
      signal.throwIfAborted();
      return loaded(args, ctx, signal, options);
    };
    return { ...s, run } as unknown as D;
  });
}
