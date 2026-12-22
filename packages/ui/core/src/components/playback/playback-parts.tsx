/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What the playback views are made of (playback §3): the deck that holds the rows, the buttons and the lead they share.

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { type Child, Show } from '../../dom/index.js';
import { Button } from '../button/button.js';
import { Icon, type IconName } from '../icon/icon.js';
import { classes } from './_generated/playback.module.css.js';
import { DefaultPlaybackLabels, type PlaybackLabels } from './labels.js';

/** No value (a model's missing optional state): shared with the timeline row. */
export const None: ReadonlyState<undefined> = new State(undefined);

/** The labels given over the defaults. */
export const labelsOf = (labels: Partial<PlaybackLabels> | undefined): PlaybackLabels =>
  labels ? { ...DefaultPlaybackLabels, ...labels } : DefaultPlaybackLabels;

/**
 * The playback controls in one surface, a row each (`StepperRow`, `TimelineRow`, rows of the app's own with
 * `data-row`), a hairline between them; named `labels.deck`. With no row to show, it is not there.
 */
export function PlaybackDeck(props: { children?: Child; labels?: Partial<PlaybackLabels>; class?: string }) {
  return (
    <section
      class={props.class ? `${classes.deck} ${props.class}` : classes.deck}
      aria-label={labelsOf(props.labels).deck}
    >
      {props.children}
    </section>
  );
}

/** A mute button: the speaker, struck through while muted (pressed). */
export function MuteButton(props: {
  muted: ReadonlyState<boolean>;
  onClick(): void;
  labels?: Partial<PlaybackLabels>;
}) {
  return (
    <Button
      variant="ghost"
      size="sm"
      icon={
        <Show when={props.muted} fallback={() => <Icon name="volume-2" />}>
          {() => <Icon name="volume-x" />}
        </Show>
      }
      title={labelsOf(props.labels).mute}
      pressed={props.muted}
      onClick={() => props.onClick()}
    />
  );
}

/** Play and pause in one button: its name says what a press does. */
export function PlayButton(props: { playing: ReadonlyState<boolean>; labels: PlaybackLabels; onClick(): void }) {
  const { labels } = props;
  return (
    <Button
      variant="ghost"
      size="sm"
      icon={
        <Show when={props.playing} fallback={() => <Icon name="play" />}>
          {() => <Icon name="pause" />}
        </Show>
      }
      title={derive(props.playing, (p) => (p ? labels.pause : labels.play))}
      data-play=""
      onClick={() => props.onClick()}
    />
  );
}

/** A row's leading icon, in a button's slot. */
export function Lead(props: { icon: IconName }) {
  return (
    <span class={classes.lead} aria-hidden="true">
      <Icon name={props.icon} />
    </span>
  );
}
