/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A step's card (playback §4), a file of its own: the one playback view that reads markdown.

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import { type Child, Show } from '../../dom/index.js';
import { held } from '../../state.js';
import { Markdown } from '../markdown/markdown.js';
import { ScrollArea } from '../scroll-area/scroll-area.js';
import { classes } from './_generated/playback.module.css.js';
import { type PlaybackLabels } from './labels.js';
import { headingRepeatsTitle, type StepperModel } from './stepper-model.js';
import { None, labelsOf } from './playback-parts.js';
import { StepperBar } from './stepper.js';
import { CutText } from '../cut-text/cut-text.js';

/**
 * A step's card (playback §4): its title, where it is and the controls (from two steps on), then its description. Its
 * slots: `step`, a row of the host's own in place of the controls under the title (a playback bar); `footer`, a row
 * under the description (an audio bar). `title: false` leaves the title to the card's frame (a shell card's header).
 */
export function StepCard(props: {
  model: StepperModel;
  /** What the steps are ("Tour"): the card's name (default `labels.steps`). */
  label?: string | ReadonlyState<string>;
  labels?: Partial<PlaybackLabels>;
  /** In a surface already (a card's): no surface of its own. */
  bare?: boolean;
  class?: string;
  /** The title in the card (default); off: the frame around it says it. */
  title?: boolean;
  /** The host's step row in place of the card's controls (a playback bar), under the title. */
  step?: () => Child;
  /** The host's row under the description (an audio bar). */
  footer?: () => Child;
  /** The description's images at most this high (px), a click to see one whole (`Markdown`'s `maxImageHeight`). */
  maxImageHeight?: number;
  /**
   * The description's text size (styles §2): `sm`, the UI's 12/16 (default, a card beside the work), or `md`, reading
   * text at 14/20 (a card read for itself: a tour, a story); its headings a step up (`Markdown`'s `size`).
   */
  textSize?: 'sm' | 'md';
}) {
  const { model } = props;
  const label = held(props.label, labelsOf(props.labels).steps);
  const description = model.description ?? None;
  // A first heading that repeats the title: the title goes, the heading stays (the description's words).
  const repeated = derive([description, model.title], headingRepeatsTitle);
  const titled = props.title !== false;
  return (
    <Show when={derive(model.count, (c) => c > 0)}>
      {() => (
        <section
          class={[props.bare ? classes.bare : classes.card, props.class ?? ''].join(' ').trim()}
          aria-label={label}
        >
          {props.step ? (
            <>
              {titled ? (
                <div class={classes.bar}>
                  <CutText
                    text={derive([model.title, repeated], (t, r) => (r ? '' : (t ?? '')))}
                    class={classes.title}
                  />
                </div>
              ) : null}
              <div class={classes.stepRow} data-step-row="">
                {props.step()}
              </div>
            </>
          ) : (
            <StepperBar model={model} label={label} labels={props.labels} title={titled} repeated={repeated} />
          )}
          <Show when={description}>
            {(source) => (
              <ScrollArea class={classes.description} contentClass={classes.descriptionContent}>
                <Show
                  when={model.plainText ?? false}
                  fallback={() => (
                    <Markdown
                      source={source}
                      onLink={(href) => model.openLink?.(href)}
                      host={model.markdown}
                      size={props.textSize ?? 'sm'}
                      {...(props.maxImageHeight ? { maxImageHeight: props.maxImageHeight } : {})}
                    />
                  )}
                >
                  {() => (
                    <p class={classes.plain} data-size={props.textSize ?? 'sm'}>
                      {source}
                    </p>
                  )}
                </Show>
              </ScrollArea>
            )}
          </Show>
          {props.footer ? (
            <div class={classes.stepFooter} data-step-footer="">
              {props.footer()}
            </div>
          ) : null}
        </section>
      )}
    </Show>
  );
}
