/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { CommandLanguage } from '@molstar/command-language-extension/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { createStructCanvas } from '@molstar/struct-viewer/canvas';
import { Words } from './words.js';

/** A canvas in the element with the id `target`, whose plugin reads the page's own words. */
export async function embed(target: string, file: string) {
  // the command language is only for commands: selections need no extension
  const spec = { ...DefaultStructPluginSpec(), extensions: [CommandLanguage] };
  const canvas = await createStructCanvas(target, { spec, loads: [{ kind: 'url', url: file }] });
  const { plugin } = canvas;
  await plugin.targets.addWords('notebook', Words);

  return {
    ...canvas,
    /** Colors what a reader's text selects; says how much it was, or why the text does not read. */
    async color(selection: string, color: string) {
      const r = await plugin.commands.run('representation.color', { target: selection, color });
      return r.ok ? `${plugin.targets.resolve(selection).count.residues} residues` : r.message;
    },
    /** Runs PyMOL's commands, the page's own among them. */
    command: (source: string) => plugin.commands.run('script.run', { dialect: 'pymol', source }),
  };
}
