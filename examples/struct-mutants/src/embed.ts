/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { StructureElement, StructureProperties } from '@molstar/model/model/structure';
import { MinimalStructPluginSpec, type StructPlugin } from '@molstar/struct-plugin';
import { Focus, Hover, QueryLanguages, Selection } from '@molstar/struct-plugin/default';
import { createStructCanvas } from '@molstar/struct-viewer/canvas';
import { createStructUi } from '@molstar/struct-viewer/ui';

/** A residue picked, in every chain it was picked in. */
export interface Picked {
  readonly name: string;
  readonly number: number;
  readonly chains: readonly string[];
}

/** The structure, and what the viewer has for picking around it: a field over it, a bar under it, the panel beside it. */
export async function embed(file: string, picked: (residues: readonly Picked[]) => void) {
  const { plugin, loaded } = await createStructCanvas('picture', {
    // the canvas alone draws; what picks is named
    spec: { features: [...MinimalStructPluginSpec().features!, Selection, Focus, Hover, QueryLanguages] },
    loads: [{ kind: 'url', url: file }],
    background: 'var(--paper)',
  });
  const ui = createStructUi(plugin);
  ui.mount('core.selection.mode', 'mode');
  ui.mount('core.selection.field', 'field');
  ui.mount('core.frame.selection-bar', 'bar');
  ui.mount('core.tab.selection', 'selection');

  // the page's own table follows what is selected, however it was
  plugin.models.selection.summary.subscribe(() => picked(residuesOf(plugin)));

  const { commands } = plugin;
  await loaded;
  await commands.run('selection.set-mode', { mode: 'select' });
  // the copy of p53 that reads the groove, and the DNA
  await commands.run('camera.frame', { target: 'B, E, F' });
  return {
    plugin,
    select: (target: string) => commands.run('selection.set', { target }),
    async drop({ number, chains }: Picked) {
      for (const chain of chains) await commands.run('selection.remove', { target: `${chain}:${number}` });
    },
    // the plugin's end takes the canvas and all four with it
    dispose: () => plugin.dispose(),
  };
}

const { chain, residue, atom } = StructureProperties;

/** The residues of what is selected, by number: Mol*'s own reading of a structure. */
function residuesOf({ models: { selection } }: StructPlugin): Picked[] {
  const all = new Map<number, { name: string; number: number; chains: Set<string> }>();
  for (const structure of selection.summary.value.structures)
    StructureElement.Loci.forEachLocation(selection.lociOf(structure)!, (at) => {
      const number = residue.auth_seq_id(at);
      const r = all.get(number) ?? { name: atom.auth_comp_id(at), number, chains: new Set() };
      r.chains.add(chain.auth_asym_id(at));
      all.set(number, r);
    });
  return [...all.values()].map((r) => ({ ...r, chains: [...r.chains] })).sort((a, b) => a.number - b.number);
}
