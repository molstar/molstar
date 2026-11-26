/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What the package does not have yet (the `loci` entry, the stock formats and presets as named values): declarations
// the examples still compile against.

import type { ResolvedTarget, StructPlugin } from '@molstar/struct-plugin';
import type { StructPreset } from '@molstar/struct-plugin/features/look/presets';
import type { StructExtension } from '@molstar/struct-plugin';

/** An engine registry entry (a format, a representation): the type `StructExtension.engine.registry` lists. */
export type PluginRegistryEntry = NonNullable<NonNullable<StructExtension['engine']>['registry']>[number];

/** `@molstar/model`'s Loci: made only by the `loci` entry, never stored or exchanged. */
export interface Loci {
  readonly __engine: 'loci';
}

/** `@molstar/struct-plugin/loci`: the one entry that imports `@molstar/model`. */
export declare function toLoci(plugin: Pick<StructPlugin, 'targets'>, resolved: ResolvedTarget): Loci;

export declare const MmcifFormat: PluginRegistryEntry;
export declare const BcifFormat: PluginRegistryEntry;
export declare const CartoonRepr: PluginRegistryEntry;
export declare const BallAndStickRepr: PluginRegistryEntry;
export declare const CartoonPreset: StructPreset;
export declare const BallAndStickPreset: StructPreset;
