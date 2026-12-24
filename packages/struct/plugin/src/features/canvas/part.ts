/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A canvas part (plugin › Canvas › Parts): one post-processing effect or one optional pass of the canvas's context. A
// composition names each as the part (`parts/<id>.ts`: its code in the start), as its lazy loader (`parts/lazy.ts`: a
// declaration, the code fetched at the first use), or not at all. The types only: neither form's code is reached here.

import type { PluginRegistryEntry } from '@molstar/engine/spec';
import type { ScreenEffect } from '@molstar/graphics/canvas3d/effects/effect';
import type { PassKind } from '@molstar/graphics/canvas3d/passes/pass-set';
import type { DeviceSettings } from './device.js';
import type { CanvasLook } from './look.js';

/** What a part is known by: an effect's id (its key in the canvas's post-processing props) or a pass's kind. */
interface CanvasPartId {
  readonly kind: 'effect' | 'pass';
  readonly id: string;
}

/** The part itself: what it registers with the engine. */
export interface CanvasPart extends CanvasPartId {
  readonly entry: PluginRegistryEntry;
}

/** What is asked of the canvas: a loader says by it whether its part is needed. */
export interface CanvasUse {
  readonly look: CanvasLook;
  readonly device: DeviceSettings;
  /** For an image (always multi-sampled), not the canvas. */
  readonly image?: boolean;
}

/** An output chain's effect by what orders it: its place in the effects' order is shown before it loads. */
export type ChainPlace = Pick<ScreenEffect, 'param' | 'stage' | 'order' | 'classes' | 'after' | 'before'>;

/** A part's lazy loader. */
export interface LazyCanvasPart extends CanvasPartId {
  readonly title: string;
  /** Whether `use` draws with it: it loads then. */
  needed(use: CanvasUse): boolean;
  load(): Promise<CanvasPart>;
  readonly chain?: ChainPlace;
}

export type AnyCanvasPart = CanvasPart | LazyCanvasPart;

export const isLazyPart = (p: AnyCanvasPart): p is LazyCanvasPart => 'load' in p;
export const isEagerPart = (p: AnyCanvasPart): p is CanvasPart => 'entry' in p;

export const effectPart = (effect: { readonly id: string }): CanvasPart => ({
  kind: 'effect',
  id: effect.id,
  entry: { canvas3d: { effects: [effect as never] } },
});

export const passPart = (id: PassKind, pass: unknown): CanvasPart => ({
  kind: 'pass',
  id,
  entry: { canvas3d: { passes: { [id]: pass } } },
});
