/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { createStructViewerHost } from '@molstar/struct-viewer/host';

/** The viewer without the tabs this page has no use for, open on one of its own: a note for each residue clicked. */
export function embed(target: string, file: string) {
  const kept = new Map<string, string>();
  return createStructViewerHost(target, {
    options: { view: 'club.tab.notes', panelWidth: 300 },
    viewerSpec: {
      overrides: {
        'core.tab.home': null,
        'core.scene-toolbar.state-tree': null,
        'core.tab.snapshots': null,
        'core.scene-toolbar.animation': null,
      },
      add: [
        {
          place: 'rail-tab',
          id: 'club.tab.notes',
          label: 'Notes',
          icon: 'pencil',
          before: 'core.tab.scene',
          view: {
            mount(element, { plugin }) {
              const about = document.createElement('p');
              const note = Object.assign(document.createElement('textarea'), { placeholder: 'What did you see?' });
              element.append(about, note);
              // a click puts a residue in focus: the tab is about that one until the next
              const focus = plugin.models.focus.current.subscribe((f) => {
                about.textContent = f?.label ?? 'Click a residue to write about it.';
                note.hidden = !f;
                note.value = (f && kept.get(f.label)) ?? '';
                note.oninput = () => f && kept.set(f.label, note.value);
              });
              return () => focus.unsubscribe();
            },
          },
        },
      ],
    },
    loads: [{ kind: 'url', url: file }],
  });
}
