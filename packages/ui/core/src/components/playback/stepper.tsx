/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The stepper (playback §3): a stepped model's row, and the bar it shares with a step's card.

import { derive, KeyedSelector, type ReadonlyState } from '@molstar/core/reactive';
import { type Child, For, Show } from '../../dom/index.js';
import { held, state } from '../../state.js';
import { Button } from '../button/button.js';
import { Icon, type IconName } from '../icon/icon.js';
import { captionName } from '../toolbar/caption-name.js';
import { classes } from './_generated/playback.module.css.js';
import { type PlaybackLabels } from './labels.js';
import { StepList } from './step-list.js';
import { type StepperModel } from './stepper-model.js';
import { Lead } from './playback-deck.js';
import { PlayButton, labelsOf } from './playback-parts.js';
import { CutText } from '../cut-text/cut-text.js';

/** Up to this many steps, the position is dots; past it, "i / N" opening the list of their titles. */
export const MaxDots = 7;

/**
 * A stepped model's row (from two steps on): where it is (a dot a step, up to `MaxDots`; past it "i / N", which opens
 * a filterable list of the titles), previous, play, next, then `actions` (a mute).
 */
export function StepperRow(props: {
  model: StepperModel;
  /** What the steps are ("Scenes"): the row's name (default `labels.steps`). */
  label?: string | ReadonlyState<string>;
  icon?: IconName;
  /** At the row's end, after next. */
  actions?: () => Child;
  labels?: Partial<PlaybackLabels>;
}) {
  return (
    <Show when={derive(props.model.count, (c) => c > 1)}>
      {() => (
        <div class={classes.rowWrap} data-row="">
          <StepperBar {...props} lead />
        </div>
      )}
    </Show>
  );
}

/** The stepper's bar: a lead icon or the title, the position, the buttons; the list under it when open. */
export function StepperBar(props: {
  model: StepperModel;
  label?: string | ReadonlyState<string>;
  icon?: IconName;
  actions?: () => Child;
  labels?: Partial<PlaybackLabels>;
  /** The current title at its start (a card), else a lead icon (a row). */
  title?: boolean;
  /** The description's heading repeats the title: the title's place stays, empty. */
  repeated?: ReadonlyState<boolean>;
  lead?: boolean;
}) {
  const { model } = props;
  const labels = labelsOf(props.labels);
  const label = held(props.label, labels.steps);
  const listOpen = state(false);
  let position: HTMLElement | undefined;
  const close = () => {
    listOpen.set(false);
    position?.focus();
  };
  const several = derive(model.count, (c) => c > 1);
  const shown = derive([model.index, model.count], (i, c) => `${i < 0 ? '–' : i + 1} / ${c}`);
  // the position's name: the words it shows, then the step (styles §10, a name holds the visible words)
  const named = derive([label, model.title, shown], (l, t, p) => captionName(labels.stepPosition(l, t), p).name);
  return (
    <>
      <div class={classes.bar} role="group" aria-label={label}>
        {props.lead ? <Lead icon={props.icon ?? 'list'} /> : null}
        {props.title ? (
          <CutText
            text={props.repeated ? derive([model.title, props.repeated], (t, r) => (r ? '' : (t ?? ''))) : model.title}
            class={classes.title}
          />
        ) : null}
        <Show when={several}>
          {() => (
            <>
              <Show
                when={derive(model.count, (c) => c > MaxDots)}
                fallback={() => <Dots model={model} label={label} />}
              >
                {() => (
                  <button
                    type="button"
                    class={classes.position}
                    aria-expanded={listOpen}
                    aria-label={named}
                    data-tip={derive([label, model.title], (l, t) => t ?? labels.noStep(l))}
                    ref={(el: HTMLElement) => {
                      position = el;
                    }}
                    onClick={() => listOpen.set(!listOpen.value)}
                  >
                    {shown}
                  </button>
                )}
              </Show>
              <Button
                variant="ghost"
                size="sm"
                icon={<Icon name="chevron-left" />}
                title={labels.previous}
                onClick={() => model.previous()}
              />
              <PlayButton playing={model.playing} labels={labels} onClick={() => model.togglePlay()} />
              <Button
                variant="ghost"
                size="sm"
                icon={<Icon name="chevron-right" />}
                title={labels.next}
                onClick={() => model.next()}
              />
              {props.actions?.()}
            </>
          )}
        </Show>
      </div>
      <Show when={listOpen}>{() => <StepList model={model} label={label} labels={labels} onClose={close} />}</Show>
    </>
  );
}

/** One dot a step, the current one filled (`aria-current`); each goes to its step, its title its name. */
function Dots(props: { model: StepperModel; label: ReadonlyState<string> }) {
  const { model } = props;
  const current = new KeyedSelector(model.index);
  const dots = derive(model.titles, (titles) => titles.map((title, index) => ({ title, index })));
  return (
    <span class={classes.dots} role="group" aria-label={props.label}>
      <For each={dots} by={(d) => d.index}>
        {(d) => (
          <button
            type="button"
            class={classes.dot}
            data-tip={d.title}
            aria-label={d.title}
            aria-current={derive(current.key(d.index), (c) => (c ? 'step' : undefined))}
            onClick={() => model.goTo(d.index)}
          />
        )}
      </For>
    </span>
  );
}
