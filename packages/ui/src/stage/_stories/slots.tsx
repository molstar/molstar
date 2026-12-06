/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, State } from '@molstar/core/reactive';
import { Button } from '../../components/button/button.js';
import { installTooltips } from '../../components/tooltip/tooltip.js';
import { type Child, effect, onCleanup } from '../../dom/index.js';
import { Stage } from '../stage.js';
import { StageModel } from '../stage-model.js';
import { DemoCanvas } from './demo.js';

// The slots (stage §2) at any width: each one line that yields by cutting (clipped, an ellipsis, whole on hover), the
// first item of a line first; the corner, the chip and the hover label never yield; the top-right column scrolls.

/** Each slot's text: longer than a narrow stage gives it. */
export const SlotText = {
  toolbar: 'Line: the tools, their options and the view, one line over the content',
  lead: 'Playing the recorded walkthrough, step four of eleven, at half speed',
  status: 'Saved a copy of the document to the shared folder, with its notes and attachments',
  rowA: 'Selected: three shapes, two groups and a long caption of a heading',
  rowB: 'Recording the session to a file',
  corner: 'Zoom 100 %',
} as const;

const pill =
  'display: block; height: 24px; line-height: 24px; padding: 0 10px; border-radius: 12px; background: var(--msui-surface-raised); box-shadow: inset 0 0 0 1px var(--msui-line), var(--msui-shadow-float); color: var(--msui-text);';

/** A slot's text as a pill: cut by its line, whole on hover. */
export function SlotPill(props: { id: keyof typeof SlotText | string; text?: string }) {
  return (
    <span data-slot={props.id} style={pill}>
      {props.text ?? SlotText[props.id as keyof typeof SlotText]}
    </span>
  );
}

/** The slots' story: a stage of `width` px (a slider), every slot filled; `rows` the bottom row's two slots. */
export function SlotsDemo(props: { width?: number; topRight?: Child; corner?: Child; height?: number }) {
  const width = new State(props.width ?? 720);
  const rows = new State(true);
  const stage = new StageModel({ empty: false, background: 'var(--msui-surface-sunken)' });
  onCleanup(() => stage.dispose());
  const show = (r: boolean) => {
    stage.showInRow('rowA', r);
    stage.showInRow('rowB', r);
  };
  effect(rows, show);
  return (
    <div style="display: grid; gap: var(--msui-space-2); padding: var(--msui-space-3);">
      <div style="display: flex; flex-wrap: wrap; align-items: center; gap: var(--msui-space-3);">
        <label style="display: inline-flex; align-items: center; gap: var(--msui-space-2);">
          Width
          <input
            type="range"
            min="320"
            max="960"
            step="10"
            value={String(width.value)}
            aria-label="Stage width"
            onInput={(e) => width.set(Number((e.currentTarget as HTMLInputElement).value))}
          />
        </label>
        <Button size="sm" pressed={rows} onClick={() => rows.set(!rows.value)}>
          Row slots
        </Button>
        <span data-readout="width">{derive(width, (w) => `stage ${w} px`)}</span>
      </div>
      <div
        data-slots-stage=""
        style={{
          position: 'relative',
          display: 'flex',
          width: derive(width, (w) => `${w}px`),
          height: `${props.height ?? 360}px`,
          borderRadius: 'var(--msui-radius-md)',
          overflow: 'hidden',
          boxShadow: 'inset 0 0 0 1px var(--msui-line)',
        }}
        ref={(el: HTMLElement) => onCleanup(installTooltips(el))}
      >
        <Stage
          model={stage}
          canvas={<DemoCanvas stage={stage} />}
          toolbar={<SlotPill id="toolbar" />}
          lead={<SlotPill id="lead" />}
          status={<SlotPill id="status" />}
          row={{ rowA: () => <SlotPill id="rowA" />, rowB: () => <SlotPill id="rowB" /> }}
          corner={props.corner ?? <SlotPill id="corner" />}
          topRight={props.topRight}
        />
      </div>
    </div>
  );
}
