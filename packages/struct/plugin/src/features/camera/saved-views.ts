/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Named views (plugin › Canvas › Camera, Saved views): `camera.save-view` keeps the camera of a view under a name in
// the document (`plugin.models.savedViews`, the `camera-views` checkpoint level: undone, redone); a host or a view
// restores one with `camera.set { camera }`. A name again replaces its camera. The camera feature's lazy chunk (its
// stub and the model in `index.ts`, `model.ts`).

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { StructCommand } from '../../commands/types.js';
import { optional, sameValue, Unchanged } from '../../models/scene-edit.js';
import { codedError } from '../../reporting/errors.js';
import type { StructFeatureContext } from '../../spec.js';
import { type SavedView, type SavedViewsModel, toCameraState } from './model.js';

export function savedViewCommands(ctx: StructFeatureContext, model: SavedViewsModel): StructCommand[] {
  const { engine, config } = ctx;
  const save: StructCommand<{ name: string; view?: string }, SavedView> = {
    id: 'camera.save-view',
    title: 'Save view',
    category: 'Camera',
    effect: 'commit',
    view: true,
    needs: ['camera'],
    params: () => ({ name: PD.Text(''), view: optional(PD.Text(config.views.defaultId)) }),
    check: (args) => ((args.name as string).trim() ? undefined : 'A view needs a name'),
    async run(args) {
      const id = args.view ?? config.views.defaultId;
      if (id !== config.views.defaultId) throw codedError('struct.view.not-found', `No view '${args.view}'`);
      const name = args.name.trim();
      // the camera drawn, else the model's (pending headless)
      const c = engine.canvas3d;
      const camera = c
        ? toCameraState(c.camera.getSnapshot(), c.camera.near, c.camera.far)
        : ctx.models.camera.view(id).value;
      const saved: SavedView = { name, camera };
      const list = model.state.value;
      const at = list.findIndex((v) => v.name === name);
      if (at >= 0 && sameValue(list[at].camera, camera))
        return { ...Unchanged(`'${name}' is this view already`), data: saved };
      const next = at >= 0 ? list.map((v, i) => (i === at ? saved : v)) : [...list, saved];
      model.set(next);
      const label = `Save view '${name}'`;
      return {
        changed: true,
        message: at >= 0 ? `Replaced the view '${name}'` : `Saved the view '${name}'`,
        label,
        data: saved,
      };
    },
  };
  return [save];
}
