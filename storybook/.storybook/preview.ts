/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Preview } from '@storybook/web-components-vite';
// The decorators of the registered packages' preview modules (packages.ts).
import packageDecorators from 'virtual:story-package-previews';
import { ThemedDocsContainer } from './docs-container.js';

const preview: Preview = {
  parameters: {
    layout: 'fullscreen',
    docs: { container: ThemedDocsContainer },
    options: {
      // One group per registered package group (packages.ts).
      storySort: {
        order: [
          // the Mol* introduction opens the Storybook
          'Introduction',
          // which guide is for what, the viewer as it ships, the guides to making an app (the simplest first) and to
          // publishing it, then the pages that `molstar-app new` writes
          'Build with Mol*',
          [
            'Introduction',
            'The standard viewer',
            'Making an app',
            [
              'An app of your own around a molecule',
              'From the viewer to an app',
              'A lesson about vitamin A, one request at a time',
              'A presentation with live molecules',
              'Your own data beside a structure',
              'Comparing six antibody formats',
            ],
            'Publishing',
            ['Send it, or put it on the web', 'A page that opens fast'],
            'Templates',
            ['Places in a protein', 'A story in steps'],
          ],
          // Struct*: the viewer's docs pages first (in reading order), then the design pages and the stories
          'Struct*',
          [
            'Viewer',
            [
              'Docs',
              ['Introduction', 'Principles', 'Features', 'Concepts', 'Extending', 'Embedding', 'Size', 'Performance'],
              'Design',
            ],
            // the ways to embed, the smallest first
            'Embedding',
            [
              'Canvas alone',
              'The viewer in a page',
              'Fewer tabs',
              'Only what you use',
              'Your own panel',
              'Your own look',
            ],
          ],
          // Seq*: the docs pages first (in reading order), then the design pages
          'Seq*',
          [
            'Docs',
            [
              'Introduction',
              'Concepts',
              'The language',
              'Data',
              'Interaction',
              'Extending',
              'Embedding',
              'Performance and limits',
            ],
            'Design',
          ],
          'Graphics',
          [
            'Overview',
            'Geometries',
            'Transparency',
            'Light and effects',
            'Clipping',
            'Marking and picking',
            'Gaussian splats',
          ],
          'UI',
          [
            'Introduction',
            'Foundations',
            ['Color', 'Type', 'Spacing', 'Icons', 'Shape', 'Alignment', 'Motion'],
            'Components',
            'Views',
            ['Settings', 'Help', 'History', 'Log'],
            'Shell',
            'Stage',
            ['Stage', 'Split', 'Status', 'Toolbar', 'Hover label'],
          ],
        ],
      },
    },
  },
  initialGlobals: {
    theme: 'light',
  },
  globalTypes: {
    theme: {
      description: "UI theme (the packages' preview decorators set it on the document root, `data-msui-theme`)",
      toolbar: {
        title: 'Theme',
        icon: 'paintbrush',
        items: [
          { value: 'light', title: 'Light' },
          { value: 'dark', title: 'Dark' },
          { value: 'blue', title: 'Blue' },
          { value: 'contrast', title: 'High contrast' },
          { value: 'auto', title: 'Auto (system)' },
        ],
        dynamicTitle: true,
      },
    },
  },
  // the registered packages' own (each sets the toolbar's theme for its stories)
  decorators: [...packageDecorators],
};

export default preview;
