/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The the themes design's code mocks: color by a theme, the palette, a color and a transparency over targets (layers),
// painted previews headless. Imports are the package's; `../api/index.js` holds only what it lacks (the viewer, `loci`, stock formats).

import { type StructPlugin } from '@molstar/struct-plugin';

export async function exampleThemes(plugin: StructPlugin) {
  // Color by a theme: offered only where it applies; one undo step.
  await plugin.commands.run('representation.color-by', { target: 'polymer', theme: 'chain-id' });

  // The palette: committed, every categorical theme re-colored at once.
  await plugin.commands.run('representation.set-palette', { palette: 'colorblind' });

  // A color over a target, without a component: compiled into a color layer; again on the same target replaces it.
  await plugin.commands.run('representation.color', { target: 'ligand', color: '#ff8800' });
  await plugin.commands.run('representation.add-layer', { target: 'not ligand', kind: 'transparency', value: 0.5 });

  // Painted previews, headless (a host's own picker).
  const strip = await plugin.models.themes.preview('structure-1', { kind: 'color', name: 'sequence-id' }); // colors
  return strip;
}
