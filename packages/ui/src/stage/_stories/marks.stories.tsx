/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, State } from '@molstar/core/reactive';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { StandInBackground, story } from '../../_stories/support.js';
import { onCleanup } from '../../dom/index.js';
import { Stage } from '../stage.js';
import { StageModel } from '../stage-model.js';
import { StageToolbar } from '../toolbar.js';
import { DemoCanvas, demoGroups, Pill, StageBox } from './demo.js';

const meta: Meta = { title: 'Stage/Marks' };
export default meta;

/**
 * What an act draws on the picture (a crop frame with a handle, a scale bar, labels at points): the stage's marks
 * layer (stage §2, A marks layer), over the canvas and under every chrome slot.
 */
function MarksDemo() {
  const stage = new StageModel({ background: StandInBackground, empty: false });
  onCleanup(() => stage.dispose());
  const pressed = new State(0);
  const handle = 'fill: var(--msui-accent); stroke: var(--msui-surface); stroke-width: 2; cursor: nwse-resize;';
  return (
    <StageBox>
      <Stage
        model={stage}
        canvas={<DemoCanvas stage={stage} />}
        canvasLabel="Stand-in view"
        insets={{ top: 24, left: 24 }}
        toolbar={<Pill>The line paints over the marks</Pill>}
        status={<Pill>{derive(pressed, (n) => `Handle pressed ${n} times`)}</Pill>}
        corner={<StageToolbar groups={demoGroups()} stage={stage} />}
        marks={
          <svg width="100%" height="100%" aria-hidden="true">
            <rect
              x="12%"
              y="8%"
              width="70%"
              height="80%"
              fill="none"
              stroke="var(--msui-accent)"
              stroke-width="2"
              stroke-dasharray="6 4"
            />
            <circle
              data-msui-hit=""
              cx="82%"
              cy="88%"
              r="7"
              style={handle}
              onPointerDown={() => pressed.set(pressed.value + 1)}
            />
            <line x1="16" y1="94%" x2="116" y2="94%" stroke="var(--msui-text)" stroke-width="3" />
            <text x="16" y="91%" fill="var(--msui-text)" font-size="11">
              10 Å
            </text>
            <text x="46%" y="40%" fill="var(--msui-text)" font-size="12">
              ● A 42
            </text>
          </svg>
        }
      />
    </StageBox>
  );
}

/**
 * The marks layer.
 *
 * Try: drag on the scene inside and outside the dashed frame; press the round handle at the frame's bottom right; press
 * the scene with the keyboard focus elsewhere, then press an arrow key.
 *
 * What should happen: the dashed frame, the scale bar and the label lie over the scene and under the line, the status
 * and the corner's toolbar (which paint over them); they keep to the stage's insets (24 px at the top and the left).
 * The scene takes every press through the marks, except on the handle (`data-msui-hit`), which takes its own. A press
 * on the scene puts the focus on it (its ring from the keyboard only), so its keys run at once.
 */
export const Marks: StoryObj = {
  render: () => story(() => <MarksDemo />),
};
