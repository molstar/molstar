/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { createStructViewerHost } from '@molstar/struct-viewer/host';

/** The viewer with three of its pieces the page's own: a menu's row, the inspector's controls, the empty canvas's mark. */
export async function embed(target: string, file: string, notes: HTMLInputElement) {
  return createStructViewerHost(target, {
    viewerSpec: {
      overrides: {
        // "Copy address" of an atom's menu: another label, another press
        'core.atom.copy': {
          label: 'Add to my notes',
          icon: 'pencil',
          run: ({ plugin, target }) => {
            notes.value += `${plugin.targets.nameOf(target!)} `;
          },
        },
        // what the inspector of a representation holds: one slider, for the whole form
        'core.inspector.form': {
          kinds: ['representation'],
          view: {
            mount(element, { model }) {
              const slider = Object.assign(document.createElement('input'), { type: 'range', max: '100' });
              slider.onchange = () => void model.edit('type.params.alpha', slider.valueAsNumber / 100);
              const values = model.values.subscribe((v) => {
                const type = v?.type as { params: { alpha: number } } | undefined;
                slider.valueAsNumber = (type?.params.alpha ?? 1) * 100;
              });
              const label = document.createElement('label');
              label.append('Opacity ', slider);
              element.append(label);
              return () => values.unsubscribe();
            },
          },
        },
        // the mark of the empty canvas: a button that opens the page's own file
        'core.frame.empty-mark': {
          view: {
            mount(element, { viewer }) {
              const open = Object.assign(document.createElement('button'), { textContent: 'Open the club’s crystal' });
              open.onclick = () => void viewer.load({ kind: 'url', url: file });
              element.append(open);
              return () => open.remove();
            },
          },
        },
        // left out: the structure cannot be removed, and the page opens the file
        'core.node.remove': null,
        'core.tab.home': null,
      },
    },
  });
}
