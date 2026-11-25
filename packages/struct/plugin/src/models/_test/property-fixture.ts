/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { CustomPropertyDescriptor } from '@molstar/model/model/custom-property';
import { CustomStructureProperty } from '@molstar/model/props/common/custom-structure-property';
import type { Structure } from '@molstar/model/model/structure/structure/structure';

/**
 * A computed structure property for the lifecycle's tests: counts its computations; `gated` waits for `open()`;
 * `fails` rejects; `applies` decides where it applies.
 */
export function countingProperty(
  name: string,
  options: { gated?: boolean; fails?: boolean; applies?: (s: Structure) => boolean } = {},
) {
  let computed = 0;
  let release: (() => void)[] = [];
  const provider = CustomStructureProperty.createProvider({
    label: `Test ${name}`,
    descriptor: CustomPropertyDescriptor({ name }),
    type: 'local',
    defaultParams: {},
    getParams: () => ({}),
    isApplicable: options.applies ?? (() => true),
    obtain: async (ctx) => {
      if (options.gated) await new Promise<void>((resolve) => release.push(resolve));
      await ctx.runtime.update({ message: 'computing' });
      if (options.fails) throw new Error('the service is down');
      computed++;
      return { value: computed };
    },
  });
  return {
    provider: provider as typeof provider & { defaultParams: PD.Params },
    computed: () => computed,
    open() {
      const r = release;
      release = [];
      for (const f of r) f();
    },
  };
}
