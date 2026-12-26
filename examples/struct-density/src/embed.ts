/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { MinimalStructPluginSpec } from '@molstar/struct-plugin';
import { Hover, Volume } from '@molstar/struct-plugin/default';
import { createStructCanvas } from '@molstar/struct-viewer/canvas';
import { createStructUi } from '@molstar/struct-viewer/ui';

/** The ligand's part of the experiment's map (2Fo-Fc), as PDBe's density server cuts it. */
export const LigandMap = 'https://www.ebi.ac.uk/pdbe/densities/x-ray/1cbs/box/18.5,20,13.8/25.4,31.8,28.1?detail=6';

/** The structure, its density, and one slider for it: no viewer, no panel. */
export async function embed(structure: string, map = LigandMap) {
  const { plugin } = await createStructCanvas('picture', {
    spec: { features: [...MinimalStructPluginSpec().features!, Hover, Volume] },
    background: 'var(--paper)',
  });
  // by the names a person would say: followed from now on, there or not yet
  const level = plugin.value('density', 'isovalue');
  const ligand = plugin.value('ligand', 'color');

  // the viewer's controls, in the page's elements
  const ui = createStructUi(plugin);
  ui.control(level, 'level', { label: 'Contour' });
  ui.control(plugin.value('density', 'color'), 'map-color', { compact: true, label: 'Color of the map' });

  // the page's own element on the same kind of value
  const own = document.getElementById('ligand-color') as HTMLInputElement;
  own.oninput = () => ligand.onChange(own.value);
  own.onchange = () => void ligand.commit();
  ligand.value.subscribe((color) => (own.value = color ?? own.value));

  const { commands, api } = plugin;
  await api.data.loadUrl({ url: structure, preset: 'empty' });
  // the ligand as sticks, the protein a hint of itself
  await commands.run('representation.set', { target: 'polymer', type: 'cartoon', params: { alpha: 0.2 } });
  await commands.run('representation.set', { target: 'ligand', type: 'ball-and-stick' });
  const density = await api.data.loadVolume({
    url: map,
    format: 'dscif',
    entry: 0,
    isoLevel: { value: 1.5, unit: 'sigma' },
  });
  const drawn = density.ok && density.value?.made.find((m) => m.kind === 'volume-representation');
  const mesh = { visuals: ['wireframe'], sizeFactor: 1, colorTheme: { name: 'uniform', params: { value: 0x3b7dd8 } } };
  if (drawn) await commands.run('volume.set-representation', { ref: drawn.ref, params: mesh });
  await ligand.set('orange');
  // what the page did is not the reader's to undo
  plugin.models.history.clear();
  await commands.run('camera.frame', { target: 'ligand', durationMs: 0 });
  return { plugin, level, failed: density.ok ? undefined : density.message, dispose: () => plugin.dispose() };
}
