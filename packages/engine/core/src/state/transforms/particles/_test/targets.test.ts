/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { expect, it, vi } from 'vitest';
import { Task } from '@molstar/core/task';
import { CustomProperties, CustomPropertyDescriptor } from '@molstar/model/model/custom-property';
import { Particle, type ParticleList, type ParticleTarget } from '@molstar/model/model/particles/particle-list';
import { Grid, type Volume } from '@molstar/model/model/volume';
import { PluginStateObject as SO } from '../../../objects.js';
import { ParticleListWithTargets } from '../ops.js';

const Values = CustomPropertyDescriptor({ name: 'values' });

/** A volume with something made of its values, and whether that was let go */
function createVolume() {
  const customProperties = new CustomProperties();
  const dispose = vi.fn();
  customProperties.add(Values);
  customProperties.assets(Values, [{ dispose }]);
  const volume = { grid: Grid.One, instances: [], customProperties, _propertyData: {} } as unknown as Volume;
  return { volume, dispose };
}

it('what is made of a volume loaded as a target is let go with the list, of one given by the parent not', async () => {
  const [given, loaded] = [createVolume(), createVolume()];
  const plugin = {
    managers: { asset: { resolve: () => Task.constant('', { data: '', dispose: () => {} }) } },
    dataFormats: {
      binaryExtensions: new Set(),
      get: () => ({ label: 'Test', parseRaw: async () => ({ volume: loaded.volume }) }),
    },
    log: { warn: () => {} },
  };
  const list = Particle.create({
    coordinates: new Float32Array(6),
    targets: Int32Array.of(0, 0),
    targetMapping: new Map<number, ParticleTarget>([[0, { kind: 'volume', volume: given.volume }]]),
  });
  const file = { name: 'map.test', file: { name: 'map.test' } };
  const params = {
    targets: [{ targetId: 1, source: { name: 'file', params: { file, format: 'test' } } }],
    files: [],
    includeParent: true,
  };
  const cache = {};
  const { apply, dispose } = ParticleListWithTargets.definition;
  const task = (apply as any)({ a: new SO.Particle.List(list), params, cache }, plugin) as Task<{ data: ParticleList }>;
  const { data } = await task.run();
  expect([...data.targetMapping!.values()].map((t) => (t as { volume: Volume }).volume)).toEqual([
    given.volume,
    loaded.volume,
  ]);
  expect(loaded.dispose).not.toHaveBeenCalled();
  (dispose as any)({ cache }, plugin);
  expect(loaded.dispose).toHaveBeenCalledTimes(1);
  expect(given.dispose).not.toHaveBeenCalled();
});
