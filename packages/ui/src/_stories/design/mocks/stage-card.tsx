/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, State } from '@molstar/core/reactive';
import { Button } from '../../../components/button/button.js';
import { Icon } from '../../../components/icon/icon.js';
import type { ToolbarItem } from '../../../components/toolbar/toolbar.js';
import { type Child, effect, on, onCleanup, Show } from '../../../dom/index.js';
import { DemoCanvas, demoGroups } from '../../../stage/_stories/demo.js';
import { Stage } from '../../../stage/stage.js';
import { StageModel } from '../../../stage/stage-model.js';
import { StageToolbar } from '../../../stage/toolbar.js';
import { ToolbarLine } from '../../../stage/toolbar-line.js';
import { Block, Frame, Raised, Toggle } from './stage-support.js';

// The top-left card and the idle chrome, mocked: the card is the lead slot's last item; `idle` is one state every slot
// of the chrome reads, told by the stage's pointer moves and keys.

const Steps = [
  ['The whole sheet', 'Fourteen shapes on one page, coloured by the layer they were drawn on.'],
  ['The two groups', 'The discs were drawn first; the boxes are laid over them, so their edges show.'],
  ['What overlaps', 'Three boxes share a corner here. Their order is the order of the list, the last one on top.'],
] as const;

const IdleMs = 3000;

export function CardMock() {
  const width = new State(960);
  const stage = new StageModel({ empty: false, background: 'var(--msui-surface-sunken)' });
  onCleanup(() => stage.dispose());
  const at = new State(0);
  const card = new State(true);
  const folded = new State(false);
  const deck = new State(false);
  const long = new State(false);
  const playing = new State(false);
  const keep = new State(true);
  const idle = new State(false);
  const go = (by: number) => at.set((at.value + by + Steps.length) % Steps.length);

  // idle: only while playing; any move over the stage or any key ends it
  let timer = 0;
  const touch = () => {
    idle.set(false);
    clearTimeout(timer);
    if (playing.value) timer = window.setTimeout(() => idle.set(true), IdleMs);
  };
  effect(playing, touch);
  let turn = 0;
  effect(playing, (p) => {
    clearInterval(turn);
    if (p) turn = window.setInterval(() => go(1), 4000);
  });
  onCleanup(() => {
    clearTimeout(timer);
    clearInterval(turn);
  });

  const fades = (children: Child, gone = idle.asReadonly, style = '') => (
    <div
      data-idle={derive(gone, (i) => (i ? '' : undefined))}
      style={derive(
        gone,
        (i) =>
          `transition: opacity 200ms; min-width: 0; ${style} ${i ? 'opacity: 0; visibility: hidden; transition: opacity 200ms, visibility 0s 200ms;' : ''}`,
      )}
    >
      {children}
    </div>
  );

  const play: ToolbarItem = {
    id: 'play',
    icon: 'play',
    title: 'Play',
    face: derive(playing, (p) =>
      p ? { icon: 'pause' as const, title: 'Pause' } : { icon: 'play' as const, title: 'Play' },
    ),
    run: () => playing.set(!playing.value),
  };
  const theDeck = (
    <Block label="Playback">
      <Button
        variant="ghost"
        icon={derive(playing, (p) => <Icon name={p ? 'pause' : 'play'} />)}
        title={derive(playing, (p) => (p ? 'Pause' : 'Play'))}
        onClick={() => playing.set(!playing.value)}
      />
      <span style="padding-right: var(--msui-space-1);">{derive(at, (i) => `Step ${i + 1} of ${Steps.length}`)}</span>
    </Block>
  );
  const theCard = (
    <section
      aria-label="Caption"
      data-card=""
      style={`${Raised} display: grid; width: min(320px, 40cqw); min-width: 220px; max-height: 240px; grid-template-rows: auto minmax(0, 1fr) auto; overflow: hidden; pointer-events: auto;`}
    >
      <header style="display: flex; align-items: center; gap: 4px; padding: 4px 4px 4px 12px;">
        <strong style="flex: 1; min-width: 0; overflow: hidden; text-overflow: ellipsis; white-space: nowrap; font-weight: var(--msui-weight-strong);">
          {derive(at, (i) => Steps[i][0])}
        </strong>
        <Button
          variant="ghost"
          icon={derive(folded, (f) => <Icon name={f ? 'chevron-right' : 'chevron-down'} />)}
          title={derive(folded, (f) => (f ? 'Unfold' : 'Fold'))}
          onClick={() => folded.set(!folded.value)}
        />
        <Button variant="ghost" icon="x" title="Close" onClick={() => card.set(false)} />
      </header>
      <div
        tabIndex={0}
        style={derive(
          folded,
          (f) =>
            `overflow: auto; white-space: normal; padding: 0 12px 8px; color: var(--msui-text-muted); ${f ? 'display: none;' : ''}`,
        )}
      >
        {derive([at, long], (i, l) => (l ? Array.from({ length: 9 }, () => Steps[i][1]).join(' ') : Steps[i][1]))}
      </div>
      <footer
        style={derive(folded, (f) => `align-items: center; gap: 4px; padding: 4px; display: ${f ? 'none' : 'flex'};`)}
      >
        <Button variant="ghost" icon="chevron-left" title="Back" onClick={() => go(-1)} />
        <Button variant="ghost" icon="chevron-right" title="Next" onClick={() => go(1)} />
        <span style="color: var(--msui-text-muted);">{derive(at, (i) => `${i + 1} / ${Steps.length}`)}</span>
      </footer>
    </section>
  );

  return (
    <Frame
      width={width}
      height={460}
      stage={stage}
      controls={
        <>
          <Toggle on={playing}>Play</Toggle>
          <Toggle on={keep}>Keep the caption</Toggle>
          <Toggle on={card}>Card</Toggle>
          <Toggle on={deck}>Deck</Toggle>
          <Toggle on={long}>Long text</Toggle>
          <span style="color: var(--msui-text-muted);">{derive(idle, (i) => (i ? 'idle' : 'in use'))}</span>
        </>
      }
    >
      <div
        style="position: relative; display: flex; flex: 1; min-width: 0; container-type: inline-size;"
        ref={(el: HTMLElement) => {
          on(el, 'pointermove', touch);
          on(el, 'pointerdown', touch);
          on(el, 'focusin', touch);
          on(el.ownerDocument, 'keydown', touch);
        }}
      >
        <Stage
          model={stage}
          canvas={<DemoCanvas stage={stage} />}
          toolbar={fades(
            <ToolbarLine
              stage={stage}
              tools={[
                { id: 'select', icon: 'mouse-pointer-2', title: 'Select' },
                { id: 'draw', icon: 'pencil', title: 'Draw' },
              ]}
              tool={new State('select')}
              view={[play, { id: 'grid', icon: 'layout-grid', title: 'Grid' }]}
              width={width}
            />,
            undefined,
            'width: 100%;',
          )}
          lead={
            <>
              <Show when={deck}>{() => fades(theDeck)}</Show>
              <Show when={card}>
                {() =>
                  fades(
                    theCard,
                    derive([idle, keep], (i, k) => i && !k),
                  )
                }
              </Show>
            </>
          }
          corner={<StageToolbar groups={demoGroups()} stage={stage} />}
          toolbarShown={derive(idle, (i) => !i)}
        />
      </div>
    </Frame>
  );
}
