/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What the playback views share (playback §3): the buttons and the labels, with no sheet of their own.

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { Show } from '../../dom/index.js';
import { Button } from '../button/button.js';
import { Icon } from '../icon/icon.js';
import { DefaultPlaybackLabels, type PlaybackLabels } from './labels.js';

/** No value (a model's missing optional state): shared with the timeline row. */
export const None: ReadonlyState<undefined> = new State(undefined);

/** The labels given over the defaults. */
export const labelsOf = (labels: Partial<PlaybackLabels> | undefined): PlaybackLabels =>
  labels ? { ...DefaultPlaybackLabels, ...labels } : DefaultPlaybackLabels;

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
