/**
 * Copyright (c) 2018-2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Michal Malý <michal.maly@ibt.cas.cz>
 * @author Jiří Černý <jiri.cerny@ibt.cas.cz>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { NtCTubeTypes as NTT } from './types.js';
import { Dnatco, DnatcoParams } from '@molstar/dnatco-extension/property';
import { CustomPropertyDescriptor } from '@molstar/model/model/custom-property';
import { Model } from '@molstar/model/model/structure';
import { CustomProperty } from '@molstar/model/props/common/custom-property';
import { CustomModelProperty } from '@molstar/model/props/common/custom-model-property';
import { PropertyWrapper } from '@molstar/model/props/common/wrapper';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';

export const NtCTubeParams = { ...DnatcoParams };
export type NtCTubeParams = typeof NtCTubeParams;
export type NtCTubeProps = PD.Values<NtCTubeParams>;
export type NtCTubeData = PropertyWrapper<NTT.Data | undefined>;

async function fromCif(
  ctx: CustomProperty.Context,
  model: Model,
  props: NtCTubeProps,
): Promise<CustomProperty.Data<NtCTubeData>> {
  const info = PropertyWrapper.createInfo();
  const data = Dnatco.getCifData(model);
  if (data === undefined) return { value: { info, data: undefined } };

  const steps = Dnatco.getStepsFromCif(model, data.steps, data.stepsSummary);
  return { value: { info, data: { data: steps } } };
}

export const NtCTubeProvider: CustomModelProperty.Provider<NtCTubeParams, NtCTubeData> =
  CustomModelProperty.createProvider({
    label: 'NtC Tube',
    descriptor: CustomPropertyDescriptor({
      name: 'ntc-tube',
    }),
    type: 'static',
    defaultParams: NtCTubeParams,
    getParams: (data: Model) => NtCTubeParams,
    isApplicable: (data: Model) => Dnatco.isApplicable(data),
    obtain: async (ctx: CustomProperty.Context, data: Model, props: Partial<NtCTubeProps>) => {
      const p = { ...PD.getDefaultValues(NtCTubeParams), ...props };
      return fromCif(ctx, data, p);
    },
  });
