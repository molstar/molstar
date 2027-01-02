/**
 * Copyright (c) 2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import type { Model, Structure } from '@molstar/model/model/structure';
import type { CustomModelProperty } from '@molstar/model/props/common/custom-model-property';
import { ensureModelProperty } from '../model-property.js';

describe('a property a theme reads for each model', () => {
  it('references each model, of a failed read too: detaching gives back no other’s', async () => {
    // one another representation holds
    const references = new Map([['held', 1]]);
    const models = ['first', 'held', 'not applicable'].map((id) => ({ id, sourceData: {}, _staticPropertyData: {} }));
    const provider: { -readonly [k in keyof CustomModelProperty.Provider<any, any>]: any } = {
      defaultParams: {},
      props: () => ({}),
      isApplicable: ({ id }: Model) => id !== 'not applicable',
      ref: ({ id }: Model, add: boolean) => references.set(id, (references.get(id) ?? 0) + (add ? 1 : -1)),
      attach: async () => {
        throw new Error('not read');
      },
      get: () => ({ value: undefined }),
    } as never;
    const { attach, detach } = ensureModelProperty(provider);
    const structure = { models } as unknown as Structure;
    await expect(attach({} as never, { structure })).rejects.toThrow(/^not read$/);
    expect([...references]).toEqual([
      ['held', 2],
      ['first', 1],
      ['not applicable', 1],
    ]);
    // one given by hand meanwhile: what was referenced is given back
    provider.isApplicable = () => true;
    detach({ structure });
    expect([...references]).toEqual([
      ['held', 1],
      ['first', 0],
      ['not applicable', 0],
    ]);
    // no structure: nothing to read
    await attach({} as never, {});
    detach({});
  });
});
