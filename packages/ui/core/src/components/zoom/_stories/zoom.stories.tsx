/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { Note, page, story, ThemePair } from '../../../_stories/support.js';
import { GraphBench } from './graph-bench.js';

/**
 * A zoomable drawing (zoom §1): an SVG drawing whose view the part owns. Drag the ground to pan; the wheel or a pinch
 * zooms about the pointer; Fit (its control, `0`, a double-click on the ground) frames the content.
 */
const meta: Meta = { title: 'Components/Zoom' };
export default meta;

/**
 * A fake graph of 200 nodes: a click on a node selects it; the dark node keeps its own drag (`data-msui-grab`), its
 * edges following; labels at a fixed size, shown once the nodes are far enough apart.
 */
export const Graph: StoryObj = {
  render: () =>
    story(() => (
      <div style={page}>
        <Note>
          Drag to pan, wheel or pinch to zoom, double-click to fit. Focus the drawing: + and − zoom, 0 fits. Click a
          node to select it; drag the dark node.
        </Note>
        <ThemePair children={() => <GraphBench />} />
      </div>
    )),
};
