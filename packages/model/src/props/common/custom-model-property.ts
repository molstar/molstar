/**
 * Copyright (c) 2019-2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Task } from '@molstar/core/task';
import type { ModelFormat } from '@molstar/model/formats/format';
import type { Model } from '@molstar/model/model/structure';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { ValueBox } from '@molstar/core/util';
import type { CustomProperty } from './custom-property.js';
import { CustomPropertyDescriptor } from '@molstar/model/model/custom-property';
import { stringToWords } from '@molstar/core/util/string';

export { CustomModelProperty };

namespace CustomModelProperty {
  export interface Provider<Params extends PD.Params, Value> extends CustomProperty.Provider<Model, Params, Value> {}

  export interface ProviderBuilder<Params extends PD.Params, Value> {
    readonly label: string;
    readonly descriptor: CustomPropertyDescriptor;
    /** Hides property in UI (in production) and always attaches */
    readonly isHidden?: boolean;
    readonly defaultParams: Params;
    readonly getParams: (data: Model) => Params;
    readonly isApplicable: (data: Model) => boolean;
    readonly obtain: (
      ctx: CustomProperty.Context,
      data: Model,
      props: PD.Values<Params>,
    ) => Promise<CustomProperty.Data<Value>>;
    readonly type: Type;
  }

  /**
   * Whose a value is:
   * - `static`: of the models of a file with one topology, and of the frames from coordinates that move them
   * - `per-model`: of a model of a file, and of the frames from coordinates that move it
   * - `dynamic`: of a model or a frame alone
   */
  export type Type = 'static' | 'per-model' | 'dynamic';

  // (`Model.getNumInFile`, which cannot be imported: `model.ts` makes properties as it loads)
  const numInFile = (model: Model) => model.modelNumInFile ?? model.modelNum;

  /** What holds a model's values of `per-model` properties, by name: one for it and the frames that move it. */
  export function perModelData(model: Model): { [name: string]: unknown } {
    // (by number, no key made of it: themes read a value for each residue)
    const byNum: { [num: number]: { [name: string]: unknown } } = (model._staticPropertyData.__PerModel__ ??= {});
    return (byNum[numInFile(model)] ??= Object.create(null));
  }

  export function createProvider<Params extends PD.Params, Value>(
    builder: ProviderBuilder<Params, Value>,
  ): CustomProperty.Provider<Model, Params, Value> {
    const descriptorName = builder.descriptor.name;
    const { type } = builder;
    const bagOf = (data: Model): { [name: string]: unknown } =>
      type === 'per-model'
        ? perModelData(data)
        : type === 'static'
          ? data._staticPropertyData
          : data._dynamicPropertyData;
    // models with the topology of the previous one share `customProperties`, but not every value
    const assetOwner = (data: Model) =>
      type === 'static' ? undefined : type === 'per-model' ? `${numInFile(data)}` : data.id;

    const get = (data: Model) => {
      const bag = bagOf(data);
      if (!(descriptorName in bag)) {
        (bag[descriptorName] as CustomProperty.Container<PD.Values<Params>, Value>) = {
          props: { ...PD.getDefaultValues(builder.getParams(data)) },
          data: ValueBox.create(undefined),
        };
      }
      return bag[descriptorName] as CustomProperty.Container<PD.Values<Params>, Value>;
    };
    const set = (data: Model, props: PD.Values<Params>, value: Value | undefined) => {
      const property = get(data);
      (bagOf(data)[descriptorName] as CustomProperty.Container<PD.Values<Params>, Value>) = {
        props,
        data: ValueBox.withValue(property.data, value),
      };
    };

    return {
      label: builder.label,
      descriptor: builder.descriptor,
      isHidden: builder.isHidden,
      getParams: (data: Model) => {
        const params = PD.clone(builder.getParams(data));
        PD.setDefaultValues(params, get(data).props);
        return params;
      },
      defaultParams: builder.defaultParams,
      isApplicable: builder.isApplicable,
      attach: async (ctx: CustomProperty.Context, data: Model, props: Partial<PD.Values<Params>> = {}, addRef) => {
        if (addRef) data.customProperties.reference(builder.descriptor, true);
        const property = get(data);
        const p = PD.merge(builder.defaultParams, property.props, props);
        if (property.data.value && PD.areEqual(builder.defaultParams, property.props, p)) return;
        const { value, assets } = await builder.obtain(ctx, data, p);
        data.customProperties.add(builder.descriptor);
        data.customProperties.assets(builder.descriptor, assets, assetOwner(data));
        set(data, p, value);
      },
      ref: (data: Model, add: boolean) => data.customProperties.reference(builder.descriptor, add),
      get: (data: Model) => get(data)?.data,
      set: (data: Model, props: Partial<PD.Values<Params>> = {}, value?: Value) => {
        const property = get(data);
        const p = PD.merge(builder.defaultParams, property.props, props);
        if (!PD.areEqual(builder.defaultParams, property.props, p)) {
          // this invalidates property.value
          set(data, p, value);
          // dispose of assets
          data.customProperties.assets(builder.descriptor, undefined, assetOwner(data));
        }
      },
      props: (data: Model) => get(data).props,
    };
  }

  /** An ask in vain: when, with which props, and whether it failed or there was no value. */
  type Ask = { at: number; props: unknown; failed: boolean };
  /** The last ask in vain of a file, or of one model of a file (its `perModelData`), by property. */
  const Asked = new WeakMap<Provider<any, any>, WeakMap<object, Ask>>();
  /** How long it is not asked again: representations attach on every update. */
  const AskAgainMs = 60_000;

  function askedOf(provider: Provider<any, any>) {
    let asked = Asked.get(provider);
    if (!asked) Asked.set(provider, (asked = new WeakMap()));
    return asked;
  }

  /** The last ask in vain for a model, less than a minute ago (by a clock that is never set back), with its props. */
  function lastAsk(provider: Provider<any, any>, model: Model): Ask | undefined {
    const asked = askedOf(provider);
    const since = performance.now() - AskAgainMs;
    const props = provider.props(model);
    return [model.sourceData, perModelData(model)]
      .map((of) => asked.get(of))
      .filter((ask) => ask && ask.at > since && PD.areEqual(provider.defaultParams, ask.props, props))
      .sort((a, b) => b!.at - a!.at)[0];
  }

  const hasValue = (provider: Provider<any, any>, model: Model) => provider.get(model).value !== undefined;

  /**
   * Whether `attachToModels` has something to read, or to fail for: a model without a value, asked in vain a moment ago
   * only where that failed and no other has a value.
   */
  export function isToAttach(provider: Provider<any, any>, models: readonly Model[]): boolean {
    const isSomeRead = models.some((m) => hasValue(provider, m));
    return models.some((m) => {
      if (!provider.isApplicable(m) || hasValue(provider, m)) return false;
      const last = lastAsk(provider, m);
      return !last || (last.failed && !isSomeRead);
    });
  }

  /**
   * Attaches a property to each of `models` it applies to, one after the other: those of one file share its download.
   * A file whose first model cannot be read is not asked for the others (an entry the server does not know). What was
   * asked in vain less than a minute ago is asked again only where no model has a value. Fails where one failed and none
   * has a value.
   */
  export async function attachToModels(
    ctx: CustomProperty.Context,
    provider: Provider<any, any>,
    models: readonly Model[],
  ): Promise<void> {
    const isRead = (model: Model) => hasValue(provider, model);
    const applicable = models.filter((model) => provider.isApplicable(model));
    const last = new Set(applicable.filter((model) => lastAsk(provider, model)));
    const failed = new Map<ModelFormat, unknown>();
    for (const again of [false, true]) {
      for (const model of applicable) {
        const { sourceData } = model;
        if (last.has(model) !== again || isRead(model) || failed.has(sourceData)) continue;
        if (again && models.some(isRead)) break;
        // (the props of the ask: those set while it is under way are another)
        const ask = { props: provider.props(model), failed: false };
        try {
          await provider.attach(ctx, model);
          if (isRead(model)) continue;
        } catch (error) {
          if (Task.isAbort(error)) throw error;
          ask.failed = true;
          if (!applicable.some((other) => other.sourceData === sourceData && isRead(other)))
            failed.set(sourceData, error);
        }
        // the model's own too: one of the file with other props may be the file's last
        for (const of of failed.has(sourceData) ? [sourceData, perModelData(model)] : [perModelData(model)])
          askedOf(provider).set(of, { ...ask, at: performance.now() });
      }
    }
    if (failed.size > 0 && !models.some(isRead)) throw failed.values().next().value;
  }

  export function createSimple<T>(name: string, type: Type, defaultValue?: T) {
    const defaultParams = { value: PD.Value(defaultValue, { isHidden: true }) };
    return createProvider({
      label: stringToWords(name),
      descriptor: CustomPropertyDescriptor({ name }),
      isHidden: true,
      type,
      defaultParams,
      getParams: () => ({ value: PD.Value(defaultValue, { isHidden: true }) }),
      isApplicable: () => true,
      obtain: async (ctx: CustomProperty.Context, data: Model, props: Partial<PD.Values<typeof defaultParams>>) => {
        return { ...PD.getDefaultValues(defaultParams), ...props };
      },
    });
  }
}
