/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The the views design's "A custom panel in 50 lines": a host's panel against the public surface only (models as
// `ReadonlyState`, one `Target` shape, typed results), with one default part mounted alone. Imports are the package's; `../api/index.js` holds only what it lacks (the viewer, `loci`, stock formats).

import { createStructPlugin, type Target } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { type Ref } from '@molstar/struct-plugin/models/scene-types';
import { domCanvasHost, domPorts, mountThemePicker } from '../api/index.js';

declare const canvasEl: HTMLElement;
declare const list: HTMLElement;
declare const ligands: HTMLElement;
declare const summary: HTMLElement;
declare const pickerEl: HTMLElement;
declare function showError(message: string): void;

export async function exampleCustomPanel() {
  const plugin = await createStructPlugin(DefaultStructPluginSpec(), domPorts());
  await plugin.attachCanvas(domCanvasHost(canvasEl)); // before the first load (the plugin-context design)
  const r = await plugin.api.data.loadEntry({ source: 'pdb', ids: ['1cbs'] });
  if (!r.ok) return showError(r.message); // typed: r.value.structures on success

  // One way to read state: a model is a ReadonlyState; `subscribe` calls back now and on change.
  const structure = r.value?.structures[0];
  if (!structure) return;
  plugin.models.scene.facts(structure).subscribe((facts) => {
    // chains, ligands, entities (the scene-model design); 'pending' while computed
    if (facts === 'pending') return;
    list.replaceChildren(...facts.chains.map((c) => row(c.label, structure, { address: c.id })));
    ligands.replaceChildren(
      ...facts.ligands.map((l) => row(l.label, structure, { query: `resn ${l.name}`, language: 'pymol' })),
    );
  });

  // One target shape everywhere: commands, events and models take the same `Target`.
  function row(label: string, structure: Ref, select: Target['select']) {
    const el = document.createElement('button');
    el.textContent = label;
    const target: Target = { structures: [structure], select };
    el.onclick = () => plugin.commands.run('selection.set', { target });
    el.onmouseenter = () => plugin.commands.run('hover.set', { target });
    el.onmouseleave = () => plugin.commands.run('hover.clear');
    return el;
  }
  plugin.models.selection.summary.subscribe((s) => {
    summary.textContent = s.label;
  });
  plugin.on('click', (e) => e.target && plugin.commands.run('focus.set', { target: e.target }), { surface: 'canvas' });

  // One default part, alone.
  mountThemePicker(plugin, pickerEl, { target: { select: { selection: true } } });
}
