/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { story } from '../../../_stories/support.js';
import { state } from '../../../state.js';
import { Markdown } from '../markdown.js';

const meta: Meta = { title: 'Components/Markdown' };
export default meta;

// The text at the inset from the surface's edge (styles §5).
const panel = (width: number) =>
  `display: grid; gap: var(--msui-space-3); width: ${width}px; padding: var(--msui-inset); border-radius: var(--msui-radius-lg); background: var(--msui-surface); color: var(--msui-text);`;
const readout = 'color: var(--msui-text-muted);';

const source = `## Contact site

This snapshot shows the **tag** pocket of *S-101*, colored by \`kind-symbol\`.

- Select the layer
- Focus it with [the camera](#focus-layer)
- Compare with [the apo state](#snapshot-2)

1. Load the sample
2. Apply the style

| Bead | Grains |
|:--|--:|
| **TAG** | 43 |
| Item 442 | 6 |

\`\`\`
select resn TAG
\`\`\`

---

See the [Archive entry](https://www.archive.org/sample/S-101) for details.`;

/** A help text with a heading, a list, code and links: `#` links go to `onLink`, web links open in a new tab. */
export const HelpText: StoryObj = {
  render: () =>
    story(() => {
      const link = state('none');
      return (
        <div style={panel(300)}>
          <Markdown source={source} onLink={(href) => link.set(href)} />
          <span style={readout}>link: {link.asReadonly}</span>
        </div>
      );
    }),
};

/** A page's text (`size="lg"`, 16/24, headings 20/28): a story told beside its picture; a caption over two lines. */
export const Page: StoryObj = {
  render: () =>
    story(() => (
      <div style={panel(520)}>
        <Markdown
          source={`### The pocket closes\n\nThe loop folds over the **tag** once it is bound, see [the next step](#next).\n\n*Drawn from sample S-101.  \nColored by kind.*\n\n${source}`}
          size="lg"
        />
      </div>
    )),
};

/** Reading text (`size="md"`, 14/20): a help page or a long description. */
export const Reading: StoryObj = {
  render: () =>
    story(() => (
      <div style={panel(420)}>
        <Markdown source={source} size="md" />
      </div>
    )),
};
