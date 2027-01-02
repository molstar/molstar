/**
 * Copyright (c) 2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { CustomPropertyDescriptor } from '@molstar/model/model/custom-property';
import { type Model, Structure } from '@molstar/model/model/structure';
import { CustomModelProperty } from '@molstar/model/props/common/custom-model-property';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { describe, expect, it } from 'vitest';
import { framesOf, hemeCif, modelsOfCif, recordingAssets, structureOfModels } from '../../../testing.js';
import { withSecondModel } from '../../../testing-cifs.js';
import { trackProperty } from '../track-property.js';

// `trackProperty`'s version (plugin › Sequence › Tracks): of the values of every model of a structure.

/** A property of the entries given, its value the one its props name. */
function make(...entries: string[]) {
  const params = { set: PD.Numeric(1) };
  const provider = CustomModelProperty.createProvider({
    label: 'Test',
    descriptor: CustomPropertyDescriptor({ name: 'test-track-property' }),
    type: 'per-model',
    defaultParams: params,
    getParams: () => params,
    isApplicable: () => true,
    obtain: async (_ctx, model: Model, { set }) => ({ value: entries.includes(model.entryId) ? { set } : undefined }),
  });
  const track = trackProperty(provider, 'the values', 'files.test');
  const { manager } = recordingAssets(() => undefined)();
  return {
    provider,
    version: (data?: Structure) => track.version({ structure: 's', data } as never),
    read: async (data: Structure) => track.prepare({ structure: 's', data, assets: manager } as never),
  };
}
const entry = (id: string) => hemeCif().replace(/HEME/g, id);

describe('the version of a track of a model property', () => {
  it('another once any model has a value, or another one; the same while none changes', async () => {
    const { provider, version, read } = make('1ABC');
    const [[none], [first, second]] = [
      await modelsOfCif(entry('2ABC')),
      await modelsOfCif(withSecondModel(entry('1ABC'))),
    ];
    const data = await structureOfModels(none, first, second);
    const seen = [version(data)];
    await read(data);
    seen.push(version(data));
    expect(version(data)).toBe(seen[1]);
    // set for the last model alone: gone, then read
    provider.set(second, { set: 2 });
    seen.push(version(data));
    await read(data);
    seen.push(version(data));
    expect(new Set(seen).size).toBe(4);
    // of whichever structure of them, none of them standing for the others
    expect(version(Structure.create(data.units))).toBe(seen[3]);
    expect(version()).toBeUndefined();
  });

  it('asked in vain: the same (drawn again for it, a band would ask again, without end)', async () => {
    const { version, read } = make();
    const data = await structureOfModels(...(await modelsOfCif(withSecondModel(entry('1ABC')))));
    const before = version(data);
    await read(data);
    expect(version(data)).toBe(before);
  });

  it('the frames that move a model: its values', async () => {
    const { version, read } = make('1ABC');
    const [model] = await modelsOfCif(entry('1ABC'));
    const [one, two] = framesOf(model).map((m) => Structure.ofModel(m));
    await read(one);
    expect(version(two)).toBe(version(one));
  });
});
