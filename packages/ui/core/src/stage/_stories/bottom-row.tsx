/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { State } from '@molstar/core/reactive';
import { stageCanvas } from '../stage-canvas.js';
import { installTooltips } from '../../components/tooltip/tooltip.js';
import { onCleanup } from '../../dom/index.js';
import { StatusLine } from '../../status/status-line.js';
import { StatusModel } from '../../status/status-model.js';
import { Stage } from '../stage.js';
import { StageModel } from '../stage-model.js';
import { StageToolbar } from '../toolbar.js';
import { DemoChips } from './chips.js';
import { DemoCanvas, demoGroups } from './demo.js';

// The bottom row beside a docked column (stage §2): a message with an action, two chips and the corner's toolbar, for
// its story and its browser case.

/** The docked column's width, px. */
export const DockedWidth = 300;

const Messages = {
  short: 'Saved the copy',
  long: 'The archive has no entry under this name, nor under any of the older names it was once given there',
};

export function BottomRowDemo(props: { width: number; message: keyof typeof Messages; reserve?: number }) {
  const stage = new StageModel({ empty: false, background: 'var(--msui-surface-sunken)' });
  const status = new StatusModel();
  onCleanup(() => (stage.dispose(), status.retire()));
  status.post(Messages[props.message], 'error', { actions: [{ label: 'Retry', run: () => {} }] });
  const chips = new State<readonly string[]>(['Two strands of the first sheet', 'Focused on the third loop']);
  return (
    <div
      data-bottom-row=""
      style={`position: relative; display: flex; width: ${props.width}px; height: 160px; overflow: hidden;`}
      ref={(el: HTMLElement) => onCleanup(installTooltips(el))}
    >
      <Stage
        model={stage}
        canvas={<DemoCanvas stage={stage} />}
        insets={{ left: DockedWidth }}
        reserve={props.reserve}
        status={<StatusLine status={status} returnFocus={stageCanvas} onOpenLog={() => {}} />}
        chips={<DemoChips chips={chips.asReadonly} clear={() => {}} />}
        corner={<StageToolbar groups={demoGroups()} stage={stage} />}
      />
      <div
        class="msui-surface"
        data-docked=""
        style={`position: absolute; inset: 0 auto 0 0; width: ${DockedWidth}px; display: grid; place-items: center;`}
      >
        A docked column
      </div>
    </div>
  );
}
