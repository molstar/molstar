/**
 * Copyright (c) 2020-2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Model } from '@molstar/model/model/structure';
import type { ModelFormat } from '../../format.js';
import type { CustomPropertyDescriptor } from '@molstar/model/model/custom-property';
import { CustomModelProperty } from '../../../props/common/custom-model-property.js';

class FormatRegistry<T> {
  private map = new Map<ModelFormat['kind'], (model: Model) => T | undefined>();
  private applicable = new Map<ModelFormat['kind'], (model: Model) => boolean>();

  add(kind: ModelFormat['kind'], obtain: (model: Model) => T | undefined, applicable?: (model: Model) => boolean) {
    this.map.set(kind, obtain);
    if (applicable) this.applicable.set(kind, applicable);
  }

  remove(kind: ModelFormat['kind']) {
    this.map.delete(kind);
    this.applicable.delete(kind);
  }

  get(kind: ModelFormat['kind']) {
    return this.map.get(kind);
  }

  isApplicable(model: Model) {
    if (!this.map.has(model.sourceData.kind)) return false;
    const isApplicable = this.applicable.get(model.sourceData.kind);
    return isApplicable ? isApplicable(model) : true;
  }
}

export { FormatPropertyProvider };

interface FormatPropertyProvider<T> {
  readonly descriptor: CustomPropertyDescriptor;
  readonly formatRegistry: FormatRegistry<T>;
  isApplicable(model: Model): boolean;
  get(model: Model): T | undefined;
  set(model: Model, value: T): void;
  delete(model: Model): void;
}

namespace FormatPropertyProvider {
  export function create<T>(
    descriptor: CustomPropertyDescriptor,
    options?: {
      /** Of a model or a frame alone; else of the models of a topology */
      asDynamic?: boolean;
      /** Of a model of a file and the frames that move it (properties.md §1) */
      perModel?: boolean;
      cachePerFormat?: boolean;
    },
  ): FormatPropertyProvider<T> {
    const { name } = descriptor;
    const formatRegistry = new FormatRegistry<T>();
    const formatCache = new WeakMap<ModelFormat, T | undefined>();

    const storeOf = (model: Model): { [name: string]: any } =>
      options?.asDynamic
        ? model._dynamicPropertyData
        : options?.perModel
          ? CustomModelProperty.perModelData(model)
          : model._staticPropertyData;

    function obtainValue(model: Model, obtain: (model: Model) => T | undefined) {
      if (!options?.cachePerFormat) return obtain(model);

      if (!formatCache.has(model.sourceData)) formatCache.set(model.sourceData, obtain(model));
      return formatCache.get(model.sourceData);
    }

    return {
      descriptor,
      formatRegistry,
      isApplicable(model: Model) {
        return formatRegistry.isApplicable(model);
      },
      get(model: Model): T | undefined {
        const store = storeOf(model);

        // Presence in the store, not `customProperties`: models with the topology of the previous one share its
        // `customProperties` and static data, but each has its own dynamic data, so `has(descriptor)` would hide the
        // value of every model after the first one asked.
        if (name in store) return store[name];

        const obtain = formatRegistry.get(model.sourceData.kind);
        if (!obtain) return;

        store[name] = obtainValue(model, obtain);
        model.customProperties.add(descriptor);
        return store[name];
      },
      set(model: Model, value: T) {
        storeOf(model)[name] = value;
      },
      delete(model: Model) {
        delete storeOf(model)[name];
      },
    };
  }
}
