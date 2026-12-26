/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { SyncRuntimeContext } from '@molstar/core/task/execution/synchronous';
import type { AssetManager } from '@molstar/core/util/assets';
import type { Model } from '@molstar/model/model/structure/model';
import type { CustomModelProperty } from '@molstar/model/props/common/custom-model-property';
import { codedError } from '../../reporting/errors.js';
import { oneLine, quoted } from '../../security/text.js';
import { untilStopped } from './stopped.js';

/**
 * A model property a track draws (plugin › Sequence › Tracks), for its `prepare`: read for each model that has none
 * (its file's, or fetched through `assets`), one read a model whichever tracks ask, and referenced once, so the hover
 * line that waits for a reference says what the track does. Undefined: nothing to read. `what` names it in a failure
 * ("the validation report"), with where it comes from. `signal` ends the wait, not the read: it is every track's.
 */
export function trackProperty<V>(provider: CustomModelProperty.Provider<any, V>, what: string, from: string) {
  const referenced = new WeakSet<Model>();
  const reading = new WeakMap<Model, Promise<void>>();
  const read = async (model: Model, assetManager: AssetManager) => {
    try {
      await provider.attach({ runtime: SyncRuntimeContext, assetManager }, model);
    } catch (e) {
      throw codedError(
        'struct.properties.failed',
        `Could not get ${what} of ${quoted(oneLine(model.entryId, 80))} from ${from}: ${e instanceof Error ? e.message : e}`,
      );
    }
    if (!referenced.has(model)) provider.ref(model, true);
    referenced.add(model);
  };
  return (
    models: readonly Model[] | undefined,
    assets: AssetManager,
    signal?: AbortSignal,
  ): Promise<void> | undefined => {
    const missing = models?.filter((m) => !referenced.has(m) || !provider.get(m)?.value);
    if (!missing?.length) return undefined;
    const all = Promise.all(
      missing.map((m) => {
        let r = reading.get(m);
        if (!r) reading.set(m, (r = read(m, assets).finally(() => reading.delete(m))));
        return r;
      }),
    );
    return untilStopped(all, signal).then(() => undefined);
  };
}
