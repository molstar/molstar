/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { State } from '@molstar/core/reactive';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { StandInBackground, story } from '../../../_stories/support.js';
import { onCleanup } from '../../../dom/index.js';
import { HoverLabel, relayHover } from '../hover-label.js';
import { standInLines, StagePlaceholder } from '../../../stage/_stories/placeholders.js';
import { Stage } from '../../../stage/stage.js';
import type { HoverLine } from '../hover-label-model.js';
import { StageModel } from '../../../stage/stage-model.js';
import { DemoCanvas, StageBox } from '../../../stage/_stories/demo.js';

const meta: Meta = { title: 'Stage/Hover label' };
export default meta;

/** A label's lines: the bead's, and on every fifth bead a long one (it is cut at its cap and fades). */
function lines(i: number): readonly HoverLine[] {
  if (i % 5) return standInLines(i);
  return [
    ...standInLines(i),
    { item: true, runs: [{ text: '• Tag ' }, { text: 'T12', code: true }, { text: ' placed at 2.8 mm' }] },
    {
      runs: [
        { text: 'x', bold: true },
        { text: '6', sub: true },
        { text: ' y' },
        { text: '12', sub: true },
        { text: ' z' },
        { text: '6', sub: true },
      ],
    },
    {
      runs: [
        { text: 'See the entry', link: true },
        { text: ' (a link is shown, not followed)', small: true },
      ],
    },
  ];
}

function Over(props: { placement: 'corner' | 'cursor' }) {
  const hover = new State<readonly HoverLine[]>([]);
  let area!: HTMLElement;
  return (
    <StageBox>
      <div style="position: absolute; inset: 0; background: #f4f5f7" ref={(el: HTMLElement) => (area = el)}>
        <StagePlaceholder onHover={(i) => hover.set(i === undefined ? [] : lines(i))} />
        <HoverLabel model={{ lines: hover }} area={() => area} placement={props.placement} />
      </div>
    </StageBox>
  );
}

/** In the corner (the default): it stays put; hover the beads. */
export const Corner: StoryObj = { render: () => story(() => <Over placement="corner" />) };

/** Beside the pointer: placed once a frame, flipped near the edges; hidden while a button is held. */
export const Cursor: StoryObj = { render: () => story(() => <Over placement="cursor" />) };

/** A strip of cells outside the stage, its hovered cell's lines fed to the stage's model. */
function RelayDemo() {
  const stage = new StageModel({ empty: false, hoverPlacement: 'corner', background: StandInBackground });
  onCleanup(() => stage.dispose());
  const cells = Array.from({ length: 24 }, (_, i) => i);
  const strip = (
    <div
      data-relay-strip=""
      style="display: flex; gap: 2px; padding: var(--msui-space-2); border-radius: var(--msui-radius-md); background: var(--msui-surface); box-shadow: var(--msui-edge);"
      onPointerLeave={() => stage.setHover([])}
    >
      {cells.map((i) => (
        <span
          style="flex: 1; height: 24px; border-radius: 3px; background: var(--msui-surface-sunken);"
          onPointerEnter={() =>
            stage.setHover([`Cell ${i + 1}`, `Column ${(i % 6) + 1} of row ${Math.floor(i / 6) + 1}`])
          }
        />
      ))}
    </div>
  ) as HTMLElement;
  const box = (<div style="position: relative; display: flex; height: 320px;" />) as HTMLElement;
  const stageView = (<Stage model={stage} canvas={<DemoCanvas stage={stage} />} />) as HTMLElement;
  box.append(stageView);
  relayHover(strip, stageView);
  return (
    <div style="display: grid; gap: var(--msui-space-2); padding: var(--msui-space-4); max-width: 960px;">
      {strip}
      {box}
    </div>
  );
}

/**
 * Relay (`relayHover`): a strip outside the stage drives the stage's hover label, as a hover source inside it would.
 *
 * Try: move the pointer along the strip above the stage, then off it.
 *
 * What should happen: the stage's label (its bottom right corner) shows the hovered cell ("Cell 7", "Column 1 of row 2")
 * and follows the pointer cell to cell; off the strip it fades out.
 */
export const Relay: StoryObj = { render: () => story(() => <RelayDemo />) };
