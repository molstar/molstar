/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Asset } from '@molstar/core/util/assets';
import type { Structure } from '@molstar/model/model/structure';
import { PluginContext } from '@molstar/engine/context';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';

/** A plugin without a UI on a canvas in `container`, with `id` loaded from the PDB as its default representation */
export async function createViewer(container: HTMLDivElement, id: string) {
  const canvas = document.createElement('canvas');
  canvas.style.position = 'absolute';
  canvas.style.inset = '0';
  container.appendChild(canvas);

  const plugin = new PluginContext(DefaultPluginSpec());
  await plugin.init();
  if (!(await plugin.initViewerAsync(canvas, container))) throw new Error('No WebGL or WebGPU here');

  const data = await plugin.builders.data.download({
    url: Asset.Url(`https://files.rcsb.org/download/${id}.cif`),
  });
  const trajectory = await plugin.builders.structure.parseTrajectory(data, 'mmcif');
  await plugin.builders.structure.hierarchy.applyPreset(trajectory, 'default');
  const structure = plugin.managers.structure.hierarchy.current.structures[0]?.cell.obj?.data as Structure | undefined;
  if (!structure) throw new Error(`${id}: no structure`);
  return { plugin, canvas3d: plugin.canvas3d!, structure };
}
