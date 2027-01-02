/**
 * Copyright (c) 2026-2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { SyncRuntimeContext } from '@molstar/core/task/execution/synchronous';
import type { AssetManager } from '@molstar/core/util/assets';
import type { Model } from '@molstar/model/model/structure/model';
import { CustomModelProperty } from '@molstar/model/props/common/custom-model-property';
import { codedError } from '../../reporting/errors.js';
import { oneLine, quoted } from '../../security/text.js';
import type { SequenceTrackProvider } from '../../spec.js';
import { untilStopped } from './stopped.js';

/**
 * A model property a track draws (plugin › Sequence › Tracks): the track's `prepare` and `version`.
 *
 * `prepare`: read for each model it applies to, as a theme's is (`CustomModelProperty.attachToModels`: one that cannot
 * be read fails it only alone), one read whichever tracks ask, and referenced once, so the hover line that waits for a
 * reference says what the track does. `what` names it in a failure ("the validation report"), with where it comes from.
 * `signal` ends the wait, not the read: it is every track's.
 *
 * `version`: of every model's values, other once one's are read or set again.
 */
export function trackProperty<V>(
  provider: CustomModelProperty.Provider<any, V>,
  what: string,
  from: string,
): Required<Pick<SequenceTrackProvider, 'prepare' | 'version'>> {
  const referenced = new WeakSet<Model>();
  /** By the models' ids: structures of the same models (two assemblies) share a read. */
  const reading = new Map<string, Promise<void>>();
  const read = async (models: readonly Model[], assetManager: AssetManager) => {
    try {
      await CustomModelProperty.attachToModels({ runtime: SyncRuntimeContext, assetManager }, provider, models);
    } catch (e) {
      const entries = new Set(models.filter(provider.isApplicable).map((m) => quoted(oneLine(m.entryId, 80))));
      throw codedError(
        'struct.properties.failed',
        `Could not get ${what} of ${[...entries].join(', ')} from ${from}: ${e instanceof Error ? e.message : e}`,
      );
    }
    for (const model of models) {
      if (!referenced.has(model)) provider.ref(model, true);
      referenced.add(model);
    }
  };
  return {
    prepare({ data, assets, signal }) {
      if (!data) return undefined;
      const { models } = data;
      if (models.every((m) => referenced.has(m)) && !CustomModelProperty.isToAttach(provider, models)) return undefined;
      const key = models.map((m) => m.id).join();
      let r = reading.get(key);
      if (!r) reading.set(key, (r = read(models, assets).finally(() => reading.delete(key))));
      return untilStopped(r, signal);
    },
    version: ({ data }) =>
      data?.models
        .map((model) => {
          const { id, version, value } = provider.get(model);
          // asked in vain: as before (drawn again for it, the band would ask again)
          return value === undefined ? '' : `${id}:${version}`;
        })
        .join(),
  };
}
