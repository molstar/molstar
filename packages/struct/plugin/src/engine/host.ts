/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { PluginContext } from '@molstar/engine/context';
import type { PluginSpec } from '@molstar/engine/spec';
import { EngineBridge, type EngineBridgeOptions } from './bridge.js';
import { EngineLoop } from './loop.js';
import {
  type AssetManagerProvider,
  type AssetReadSeam,
  assetsPort,
  type HoldableClock,
  holdableClock,
  manualClock,
  type StructClock,
} from './ports.js';
import {
  DefaultSettleConfig,
  engineSettleSources,
  type SettleConfig,
  type SettleOptions,
  type SettleResult,
  type SettleSource,
  settleSources,
} from './settle.js';
import { composeEngineSpec, createEngine, type EnginePart } from './spec.js';
import { DefaultViewsConfig, EngineViews, type ViewsConfig } from './views.js';

/**
 * The wrapped engine with what the plugin binds it through (plugin › Engine): the engine (private: never on the public
 * surface), the bridge, the loop on the clock port, the views and settle. Made by `createEngineHost`, disposed in
 * reverse (views, bridge, loop, engine).
 */
export interface EngineHost {
  readonly engine: PluginContext;
  readonly bridge: EngineBridge;
  readonly loop: EngineLoop;
  readonly views: EngineViews;
  /** The clock port, holdable (plugin › Ports, The held clock); its stepper's settle is bound by the plugin. */
  readonly clock: HoldableClock & { settle?: (signal?: AbortSignal, timeoutMs?: number) => Promise<void> };
  /** Each dynamic behavior with the parts that list it. */
  readonly behaviors: readonly { readonly id: string; readonly by: readonly string[] }[];
  /** Waits for the engine's sources and `extra` (the plugin's own: its commands, lazy parts, properties). */
  settle(options?: SettleOptions, extra?: readonly SettleSource[]): Promise<SettleResult>;
  dispose(): void;
}

export interface EngineHostOptions {
  /** The spec's parts, in order (features, then extensions). */
  readonly parts: readonly EnginePart[];
  readonly assets?: AssetManagerProvider;
  /** The read policy's seam over the assets port. */
  readonly readSeam?: AssetReadSeam;
  /** Default: a manual clock. */
  readonly clock?: StructClock;
  readonly finalize?: (spec: PluginSpec) => PluginSpec;
  readonly settle?: Partial<SettleConfig>;
  /** Told once per pause when settle skips a frame because the clock is paused (plugin › Settle). */
  readonly onClockPaused?: () => void;
  readonly views?: Partial<ViewsConfig>;
  /** The canvas's click slop (`config.interaction.clickSlopPx`), see `EngineBridgeOptions`. */
  readonly clickSlopPx?: EngineBridgeOptions['clickSlopPx'];
}

export async function createEngineHost(options: EngineHostOptions): Promise<EngineHost> {
  const composed = composeEngineSpec(options.parts, {
    assetManager: assetsPort(options.assets, options.readSeam),
    finalize: options.finalize,
  });
  const engine = await createEngine(composed.spec);
  const clock = holdableClock(options.clock ?? manualClock());
  const settleConfig = { ...DefaultSettleConfig, ...options.settle };
  const bridge = new EngineBridge(engine, options.clickSlopPx ? { clickSlopPx: options.clickSlopPx } : {});
  const loop = new EngineLoop(engine, clock, bridge.canvas);
  const views = new EngineViews(engine, bridge, loop, { ...DefaultViewsConfig, ...options.views });
  const sources = [
    views.settleSource,
    ...engineSettleSources(engine, bridge, loop, clock, settleConfig, options.onClockPaused),
  ];
  let disposed = false;

  return {
    engine,
    bridge,
    loop,
    views,
    clock,
    behaviors: composed.behaviors,
    settle: (settleOptions, extra) =>
      settleSources(extra?.length ? [...extra, ...sources] : sources, settleOptions, settleConfig),
    dispose() {
      if (disposed) return;
      disposed = true;
      views.dispose();
      bridge.dispose();
      loop.dispose();
      engine.dispose();
    },
  };
}
