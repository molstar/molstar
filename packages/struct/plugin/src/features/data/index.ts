/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The `data` feature: the formats the engine reads (mmCIF and BinaryCIF by default). Its load commands are the
// loading area's (`data.load-*`), added beside these entries.

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { PluginRegistryEntry } from '@molstar/plugin/spec';
import { Mmcif } from '@molstar/plugin/state/formats/trajectory/mmcif';
import { optional } from '../../models/scene-edit.js';
import { type BuiltInFeature, featureWithOptions, type StructFeature } from '../../spec.js';

export interface DataOptions {
  /** The formats' engine entries; default mmCIF (which reads BinaryCIF too). */
  readonly formats?: readonly PluginRegistryEntry[];
}

const DataParams = { formats: optional(PD.Value<readonly PluginRegistryEntry[]>([])) };

export function dataFeature(options: DataOptions = {}): StructFeature {
  return {
    id: 'data',
    title: 'Data',
    engine: { registry: options.formats ?? [Mmcif] },
  };
}

export const Data: BuiltInFeature<DataOptions> = featureWithOptions<DataOptions>(dataFeature(), DataParams, (_, o) =>
  dataFeature(o),
);
