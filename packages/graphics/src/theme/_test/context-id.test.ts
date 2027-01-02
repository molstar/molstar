/**
 * Copyright (c) 2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import type { Structure } from '@molstar/model/model/structure';
import type { CustomModelProperty } from '@molstar/model/props/common/custom-model-property';
import { modelPropertyHash } from '../context-id.js';

describe('the context hash of a property of models', () => {
  it('changes with any model’s values, and not with the models that share them', () => {
    const provider = { get: (value: unknown) => ({ value }) } as unknown as CustomModelProperty.Provider<any, any>;
    // models that are their values
    const hash = (...models: (object | undefined)[]) => modelPropertyHash({ models } as unknown as Structure, provider);
    const [a, b, c] = [{}, {}, {}];
    const first = hash(a, b);
    expect(hash(a, b)).toBe(first);
    expect(hash(a, c)).not.toBe(first);
    expect(hash(c, b)).not.toBe(first);
    expect(hash(a, undefined)).not.toBe(first);
    expect(modelPropertyHash(undefined, provider)).toBe(-1);
  });
});
