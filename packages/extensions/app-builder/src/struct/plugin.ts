/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The export's Struct* plugin part, loaded (the package's `_spec`, From the viewer): `export.app`. Imported only by the
// stub's `load`.

import type { PluginContext } from '@molstar/engine/context';
import { codedError, type StructCommand, type StructExtension } from '@molstar/struct-plugin';
import { AppCommandId, AppExportId } from './ids.js';
import { makeApp } from './make.js';
import { AppExportParams } from './params.js';
import type { AppExportArgs, AppExportOptions, AppPackage } from './types.js';

const Engines = new WeakMap<object, PluginContext>();

export const appExtension = (options: AppExportOptions = {}): StructExtension => ({
  id: AppExportId,
  title: 'Web page',
  engineHook({ engine, models }) {
    Engines.set(models, engine);
    return () => void Engines.delete(models);
  },
  commands(ctx) {
    const command: StructCommand<AppExportArgs, AppPackage> = {
      id: AppCommandId,
      title: 'Export a web page',
      category: 'Export',
      // (beside the lane: the save it begins with takes its turn there; it changes nothing and saves no file)
      effect: 'read',
      holds: true,
      params: AppExportParams,
      when: () =>
        ctx.models.scene.roots.value.length
          ? true
          : { message: 'Nothing is loaded', code: 'struct.command.nothing-loaded' },
      async run(args, { assets }, signal, run) {
        const engine = Engines.get(ctx.models);
        if (!engine) throw codedError('struct.extension.failed', 'The export has no engine');
        let done = 0;
        const data = await makeApp(
          { ctx, engine, assets: assets ?? engine.managers.asset },
          args,
          options,
          signal,
          (label) => run.onProgress?.({ current: done++, max: 5, label }),
        );
        const { gaps, file } = data;
        const but = gaps.length ? `, but not all of it is in the page: ${gaps.map((g) => g.what).join(', ')}` : '';
        return { data, changed: false, message: `Made ${file.name}${but}` };
      },
    };
    return [command];
  },
});
