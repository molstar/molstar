/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { createStructCanvas } from '@molstar/struct-viewer/canvas';
import { createStructUi } from '@molstar/struct-viewer/ui';

/** The structure in the page's figure, and the viewer's Export panel in the page's sidebar: no viewer around them. */
export async function embed(file: string, caption: () => string) {
  const { plugin, loaded } = await createStructCanvas('figure', {
    loads: [{ kind: 'url', url: file }],
    background: 'var(--paper)',
  });
  const ui = createStructUi(plugin, {
    // what the journal asks for: 180 mm at 300 dpi, 2,126 px wide
    export: {
      image: { size: { width: 180, height: 120, unit: 'mm', dpi: 300 }, autoCrop: false, name: 'figure-2' },
    },
    // a figure is a picture: the panel's other sections are left out
    overrides: {
      'core.export-section.session': null,
      'core.export-section.geometry': null,
      'core.export-section.models': null,
    },
    // and one of the page's own is added, before them
    add: [
      {
        place: 'export-section',
        id: 'figures.caption',
        label: 'Caption',
        order: -1,
        open: true,
        view: {
          mount(element, { viewer }) {
            const copy = document.createElement('button');
            copy.className = 'copy';
            copy.textContent = 'Copy the caption';
            copy.onclick = async () => {
              await navigator.clipboard.writeText(caption());
              viewer.status.post('Copied the caption');
            };
            element.append(copy);
            return () => copy.remove();
          },
        },
      },
    ],
  });
  const panel = ui.mount('core.tab.export', 'export');
  // the figure is of the protein and what it carries
  void loaded.then(() => plugin.commands.run('representation.hide', { target: 'water' }));
  // the plugin's end takes the canvas and the panel with it
  return { plugin, ui, panel, dispose: () => plugin.dispose() };
}
