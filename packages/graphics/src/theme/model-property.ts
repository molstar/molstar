/**
 * Copyright (c) 2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { Model } from '@molstar/model/model/structure';
import { CustomModelProperty } from '@molstar/model/props/common/custom-model-property';
import type { CustomProperty } from '@molstar/model/props/common/custom-property';
import type { ThemeDataContext } from './theme.js';

/** The `ensureCustomProperties` of a theme that colors each model of a structure by its own values of a property. */
export function ensureModelProperty(provider: CustomModelProperty.Provider<any, any>) {
  // each, for which it has no value too: what it applies to, or is given by hand, may be other when it is detached
  const reference = (models: readonly Model[], add: boolean) => {
    for (const model of models) provider.ref(model, add);
  };
  return {
    attach: async (ctx: CustomProperty.Context, { structure }: ThemeDataContext) => {
      if (!structure) return;
      // all before the first read, which may fail: `detach` gives back each
      reference(structure.models, true);
      await CustomModelProperty.attachToModels(ctx, provider, structure.models);
    },
    detach: ({ structure }: ThemeDataContext) => {
      if (structure) reference(structure.models, false);
    },
  };
}
