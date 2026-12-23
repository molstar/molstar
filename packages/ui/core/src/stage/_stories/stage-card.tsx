/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, State } from '@molstar/core/reactive';
import { stageCanvas } from '../stage-canvas.js';
import { escapeLadder } from '../../commands/escape.js';
import { Button } from '../../components/button/button.js';
import { Icon } from '../../components/icon/icon.js';
import { reorderRows } from '../../components/reorder/drag-to-reorder.js';
import type { ToolbarItem } from '../../components/toolbar/toolbar.js';
import { installTooltips } from '../../components/tooltip/tooltip.js';
import { effect, For, on, onCleanup, Show } from '../../dom/index.js';
import { StatusLine } from '../../status/status-line.js';
import { StatusModel } from '../../status/status-model.js';
import { Stage } from '../stage.js';
import { StageBlock, StageBlockWords } from '../../components/stage-block/stage-block.js';
import { FloatingCard } from '../../components/card/floating-card.js';
import { staysWhileIdle } from '../stage-idle.js';
import { StageModel } from '../stage-model.js';
import { StageToolbar } from '../toolbar.js';
import { ToolbarLine } from '../toolbar-line.js';
import { DemoCanvas, demoGroups } from './demo.js';

// A captioned walk over a stage (stage §2, The card): the card under the line and a deck, for its story and its browser
// case.

const Steps = [
  ['The whole sheet', 'Fourteen shapes on one page, colored by the layer they were drawn on.'],
  ['The two groups', 'The discs were drawn first; the boxes are laid over them, so their edges show.'],
  ['What overlaps', 'Three boxes share a corner here. Their order is the order of the list, the last one on top.'],
] as const;

export interface StageCardDemoProps {
  width?: number;
  height?: number;
  deck?: boolean;
  long?: boolean;
  /** Playing at first; how long nothing happens before the chrome is idle (ms). */
  playing?: boolean;
  idleMs?: number;
}

export function StageCardDemo(props: StageCardDemoProps) {
  const height = props.height ?? 400;
  const width = new State(props.width ?? 960);
  const stage = new StageModel({
    empty: false,
    background: 'var(--msui-surface-sunken)',
    ...(props.idleMs ? { idleMs: props.idleMs } : {}),
  });
  onCleanup(() => stage.dispose());
  effect(width, (w) => stage.setSize(w, height));
  const status = new StatusModel();
  const at = new State(0);
  const card = new State(true);
  const deck = new State(props.deck ?? false);
  const long = new State(props.long ?? false);
  const playing = new State(props.playing ?? false);
  const stays = new State(true);
  // playing, the chrome may go idle, and the steps turn
  effect(playing, (p) => stage.setMayIdle(p));
  let turn: ReturnType<typeof setInterval> | undefined;
  effect(playing, (p) => {
    if (turn !== undefined) clearInterval(turn);
    turn = p ? setInterval(() => go(1), 4000) : undefined;
  });
  onCleanup(() => turn !== undefined && clearInterval(turn));
  const order = new State<readonly string[]>(['First', 'Second', 'Third']);
  const go = (by: number) => at.set((at.value + by + Steps.length) % Steps.length);
  const play: ToolbarItem = {
    id: 'play',
    icon: derive(playing, (p) => (p ? 'pause' : 'play')),
    label: derive(playing, (p) => (p ? 'Pause' : 'Play')),
    run: () => playing.set(!playing.value),
  };
  const toggle = (on: State<boolean>, label: string) => (
    <Button size="sm" pressed={on} onClick={() => on.set(!on.value)}>
      {label}
    </Button>
  );
  return (
    <div style="display: grid; gap: var(--msui-space-2); padding: var(--msui-space-3);">
      <div style="display: flex; flex-wrap: wrap; align-items: center; gap: var(--msui-space-3);">
        <label style="display: inline-flex; align-items: center; gap: var(--msui-space-2);">
          Width
          <input
            type="range"
            min="360"
            max="1240"
            step="10"
            value={String(width.value)}
            aria-label="Stage width"
            onInput={(e) => width.set(Number((e.currentTarget as HTMLInputElement).value))}
          />
        </label>
        {toggle(card, 'Card')}
        {toggle(deck, 'Deck')}
        {toggle(long, 'Long text')}
        {toggle(playing, 'Play')}
        {toggle(stays, 'Keep the caption')}
        <span data-readout="">{derive(stage.idle, (i) => (i ? 'idle' : 'in use'))}</span>
      </div>
      <div
        data-line-stage=""
        style={{
          position: 'relative',
          display: 'flex',
          width: derive(width, (w) => `${w}px`),
          height: `${height}px`,
          borderRadius: 'var(--msui-radius-md)',
          overflow: 'hidden',
          boxShadow: 'inset 0 0 0 1px var(--msui-line)',
        }}
        ref={(el: HTMLElement) => {
          onCleanup(installTooltips(el));
          // the app's ladder: Escape closes the card (one in a reorder in it is the drag's)
          const ladder = escapeLadder(
            el,
            [{ id: 'card', unfocused: true, active: () => card.value, run: () => card.set(false) }],
            {
              listen: on,
              unfocused: true,
            },
          );
          onCleanup(() => ladder.dispose());
        }}
      >
        <Stage
          model={stage}
          canvas={<DemoCanvas stage={stage} />}
          canvasLabel="Drawing"
          canvasRole="canvas"
          toolbar={
            <ToolbarLine
              stage={stage}
              tools={[
                { id: 'select', icon: 'mouse-pointer-2', label: 'Select' },
                { id: 'draw', icon: 'pencil', label: 'Draw' },
              ]}
              tool={new State<string | undefined>('select')}
              view={[play, { id: 'grid', icon: 'layout-grid', label: 'Grid' }]}
              width={width}
            />
          }
          lead={
            <>
              <Show when={deck}>
                {() => (
                  <StageBlock aria-label="Playback">
                    <Button
                      variant="ghost"
                      icon={derive(playing, (p) => <Icon name={p ? 'pause' : 'play'} />)}
                      title={derive(playing, (p) => (p ? 'Pause' : 'Play'))}
                      onClick={() => playing.set(!playing.value)}
                    />
                    <StageBlockWords>{derive(at, (i) => `Step ${i + 1} of ${Steps.length}`)}</StageBlockWords>
                  </StageBlock>
                )}
              </Show>
              <Show when={card}>
                {() => (
                  <FloatingCard
                    startsFolded={stage.compact}
                    title={derive(at, (i) => Steps[i][0])}
                    onClose={() => card.set(false)}
                    refocus={stageCanvas}
                    ref={(el) => staysWhileIdle(el, stays)}
                    footer={
                      <>
                        <Button variant="ghost" icon="chevron-left" title="Back" onClick={() => go(-1)} />
                        <Button variant="ghost" icon="chevron-right" title="Next" onClick={() => go(1)} />
                        <span style="color: var(--msui-text-muted);">
                          {derive(at, (i) => `${i + 1} / ${Steps.length}`)}
                        </span>
                      </>
                    }
                  >
                    {derive([at, long], (i, l) =>
                      l ? Array.from({ length: 12 }, () => Steps[i][1]).join(' ') : Steps[i][1],
                    )}
                    <div
                      data-card-order=""
                      style="display: flex; gap: 8px; margin-top: 8px;"
                      ref={(el: HTMLElement) =>
                        reorderRows(
                          el,
                          '[data-id]',
                          (id, to) => {
                            const rest = order.value.filter((x) => x !== id);
                            rest.splice(to, 0, id);
                            order.set(rest);
                          },
                          { axis: 'x' },
                        )
                      }
                    >
                      <For each={order} by={(o) => o}>
                        {(o) => (
                          <button
                            type="button"
                            data-id={o}
                            style="padding: 2px 8px; border-radius: var(--msui-radius-md); background: var(--msui-control-active); cursor: grab;"
                          >
                            {o}
                          </button>
                        )}
                      </For>
                    </div>
                  </FloatingCard>
                )}
              </Show>
            </>
          }
          status={<StatusLine status={status} returnFocus={stageCanvas} />}
          corner={<StageToolbar groups={demoGroups()} stage={stage} />}
        />
      </div>
    </div>
  );
}
