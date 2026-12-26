/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { createStructViewerHost } from '@molstar/struct-viewer/host';

/**
 * The viewer in the page's colors: its own in look.css, here what is behind the structure in the light and the dark.
 * Beside it the page's words on what is clicked, not the viewer's Home: the page chose the structure.
 */
export const embed = (target: string, file: string, theme: 'light' | 'dark') =>
  createStructViewerHost(target, {
    options: { theme, background: { light: '#fbf7ef', dark: '#16202b' }, view: 'club.tab.reading' },
    viewerSpec: {
      overrides: { 'core.tab.home': null },
      add: [
        {
          place: 'rail-tab',
          id: 'club.tab.reading',
          label: 'Reading',
          icon: 'book-open',
          before: 'core.tab.scene',
          view: {
            mount(element, { plugin }) {
              const text = document.createElement('p');
              element.append(text);
              const focus = plugin.models.focus.current.subscribe((f) => {
                text.textContent = f
                  ? `You are looking at ${f.label}. What is around it?`
                  : 'This protein carries retinoic acid through the cell. Click the ligand in its pocket.';
              });
              return () => focus.unsubscribe();
            },
          },
        },
      ],
    },
    loads: [{ kind: 'url', url: file }],
  });
