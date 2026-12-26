/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { PluginContext } from '@molstar/engine/context';
import type { PendingWorkEntry } from '@molstar/engine/util/pending-work';
import { type CoreConfig, CoreConfigDefaults } from '../config.js';
import type { EngineBridge } from './bridge.js';
import { abortedError, codedError } from './errors.js';
import type { EngineLoop } from './loop.js';
import { engineCommandName } from './command-names.js';
import { isManualClock, type StructClock } from './ports.js';

/**
 * Settle (plugin › Settle): resolves when every source of pending work is idle. The engine has no single quiescence
 * signal, so each source is listed and read: the engine's state updates, its tasks, its commands in flight, the focus
 * representation's and volume streaming's updates, the immediates and timers it scheduled, the bridge's writes, a canvas
 * being made, and
 * (with `frames`, unless the clock is paused) a frame asked for and not drawn; the plugin adds its own (its commands, lazy parts, properties).
 */
export type PendingKind =
  | 'command'
  | 'engine-update'
  | 'task'
  | 'lazy'
  | 'bridge'
  | 'property'
  | 'focus'
  | 'streaming'
  | 'derived'
  | 'canvas'
  | 'frame'
  | 'scheduled';

export interface PendingWork {
  readonly kind: PendingKind;
  readonly label: string;
}

export interface SettleOptions {
  /** Default `config.settle.timeoutMs`; `Infinity` waits for ever. */
  timeoutMs?: number;
  /** The caller's cancellation: settle rejects with `aborted`. */
  signal?: AbortSignal;
  /** Wait for the frames asked for too (default `config.settle.frames`). */
  frames?: boolean;
  /** `reject` (default) with `struct.plugin.settle-timeout`; `resolve` returns the pending work. */
  onTimeout?: 'reject' | 'resolve';
}

export interface SettleResult {
  readonly settled: boolean;
  readonly pending: readonly PendingWork[];
}

/** `config.settle`'s defaults: the plugin's configuration holds them (plugin › Configuration). */
export const DefaultSettleConfig: SettleConfig = CoreConfigDefaults().settle;

export type SettleConfig = CoreConfig['settle'];

/** One source of pending work. */
export interface SettleSource {
  /** Adds what is pending now to `out`. */
  collect(out: PendingWork[], frames: boolean): void;
  /** Moves forward work that waits on the plugin (a frame on a manual clock). */
  drive?(frames: boolean): void;
  /** Told when what it collects may have changed; returns the unlisten. */
  onChange?(fn: () => void): () => void;
}

/** The engine's sources: its state updates, its pending work, the bridge's writes, and the frames of its canvas. */
export function engineSettleSources(
  engine: PluginContext,
  bridge: EngineBridge,
  loop: EngineLoop,
  clock: StructClock,
  config: SettleConfig = DefaultSettleConfig,
  onClockPaused?: () => void,
): SettleSource[] {
  // a paused clock is told once per pause, not once per settle (plugin › Settle)
  let toldPaused = false;
  return [
    {
      collect(out) {
        if (engine.state.data.behaviors.isUpdating.value || engine.state.behaviors.behaviors.isUpdating.value) {
          out.push({ kind: 'engine-update', label: 'engine state update' });
        }
        if (bridge.pendingWrites > 0) out.push({ kind: 'bridge', label: `${bridge.pendingWrites} changed cells` });
      },
      onChange: (fn) => bridge.onChange(fn),
    },
    {
      collect(out) {
        for (const e of engine.pendingWork.list()) out.push(pendingOf(e));
      },
      onChange: (fn) => engine.pendingWork.onChange(fn),
    },
    {
      collect(out, frames) {
        if (!clock.paused) toldPaused = false;
        // a held clock's frames are its holder's to step (plugin › Ports, The held clock)
        if (!frames || !loop.hasWork || (clock as { held?: boolean }).held) return;
        if (!clock.paused) {
          out.push({ kind: 'frame', label: 'a frame asked for' });
        } else if (!toldPaused) {
          toldPaused = true;
          onClockPaused?.();
        }
      },
      drive(frames) {
        if (!frames || !loop.hasWork || clock.paused || (clock as { held?: boolean }).held) return;
        loop.requestFrame();
        if (isManualClock(clock)) clock.step(config.frameMs);
      },
      onChange: (fn) => bridge.onChange(fn),
    },
  ];
}

function pendingOf(e: PendingWorkEntry): PendingWork {
  // an engine command is counted by its id: named by its place in `PluginCommands` (`State.Update`)
  if (e.kind === 'command') return { kind: 'command', label: `engine ${engineCommandName(e.label) ?? e.label}` };
  return { kind: e.kind, label: e.label };
}

/** What is pending now, in the sources' order. */
export function collectPending(sources: readonly SettleSource[], frames: boolean): PendingWork[] {
  const out: PendingWork[] = [];
  for (const s of sources) s.collect(out, frames);
  return out;
}

/**
 * Waits until no source has pending work, read twice a macrotask apart (work queued by the last one's end is seen).
 * A timeout names what is still pending; an abort rejects with `aborted`. Waits on real timers.
 */
export async function settleSources(
  sources: readonly SettleSource[],
  options?: SettleOptions,
  config: SettleConfig = DefaultSettleConfig,
): Promise<SettleResult> {
  const frames = options?.frames ?? config.frames;
  const timeoutMs = options?.timeoutMs ?? config.timeoutMs;
  const signal = options?.signal;
  const deadline = Number.isFinite(timeoutMs) ? performance.now() + timeoutMs : Infinity;

  for (;;) {
    if (signal?.aborted) throw abortedError(signal.reason);
    let pending = collectPending(sources, frames);
    if (pending.length === 0) {
      await macrotask();
      pending = collectPending(sources, frames);
      if (pending.length === 0) {
        if (signal?.aborted) throw abortedError(signal.reason);
        return { settled: true, pending };
      }
    }
    if (performance.now() >= deadline) {
      if (options?.onTimeout === 'resolve') return { settled: false, pending };
      throw settleTimeout(timeoutMs, pending);
    }
    for (const s of sources) s.drive?.(frames);
    await nextChange(sources, Math.min(config.pollMs, deadline - performance.now()), signal);
  }
}

function settleTimeout(timeoutMs: number, pending: readonly PendingWork[]) {
  const names = pending.map((p) => `${p.kind}: ${p.label}`).join('; ');
  // under fake timers the waits never end on their own: said where the timeout is read
  const hint = timersFaked() ? ' (settle needs real timers)' : '';
  const error = codedError('struct.plugin.settle-timeout', `Not settled after ${timeoutMs} ms${hint}: ${names}`, names);
  return Object.assign(error, { pending });
}

/** The test runner's fake timers (`@sinonjs/fake-timers`, Vitest's) mark the functions they install with their clock. */
function timersFaked() {
  return typeof (setTimeout as unknown as { clock?: unknown }).clock === 'object';
}

function macrotask() {
  return new Promise<void>((resolve) => setTimeout(resolve, 0));
}

/** Resolves when a source tells a change, after `ms`, or when `signal` aborts. */
function nextChange(sources: readonly SettleSource[], ms: number, signal: AbortSignal | undefined) {
  return new Promise<void>((resolve) => {
    const offs: (() => void)[] = [];
    let timer: ReturnType<typeof setTimeout> | undefined;
    const done = () => {
      for (const off of offs) off();
      offs.length = 0;
      if (timer !== undefined) clearTimeout(timer);
      signal?.removeEventListener('abort', done);
      resolve();
    };
    for (const s of sources) {
      const off = s.onChange?.(done);
      if (off) offs.push(off);
    }
    signal?.addEventListener('abort', done);
    timer = setTimeout(done, Math.max(0, ms));
  });
}
