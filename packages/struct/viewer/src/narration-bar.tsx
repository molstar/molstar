/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The narration in a page's own story (viewer › Hosts › A story in a page): `@molstar/ui`'s `PlaybackBar` over
// `plugin.models.audio`, a sound its one clip; every press a command.

import { derive, State } from '@molstar/core/reactive';
import { Button } from '@molstar/ui/components/button/button';
import { Icon } from '@molstar/ui/components/icon/icon';
import type { ClipModel, PlaybackSequenceModel } from '@molstar/ui/components/playback/bar-model';
import { formatElapsed } from '@molstar/ui/components/playback/labels';
import { PlaybackBar } from '@molstar/ui/components/playback/playback-bar';
import type { StructPlugin } from '@molstar/struct-plugin';
import type {} from '@molstar/struct-plugin/default';
import { asPerson } from './views/run-options.js';

const nothing = () => {};
const NoSteps: PlaybackSequenceModel = {
  count: new State(0),
  index: new State(-1),
  playing: new State(false),
  previous: nothing,
  next: nothing,
  goTo: nothing,
  togglePlay: nothing,
};
const Labels = {
  animation: 'Narration',
  playAnimation: 'Play the narration',
  pauseAnimation: 'Pause the narration',
  replay: 'Play the narration again',
  // (until its length is known; why it is not played is said beside it)
  noAnimation: 'There is nothing to play yet',
};

/** The narration while a step or a link has one open: play or pause, where it is, close. The plugin has `Audio`. */
export function NarrationBar(props: {
  plugin: StructPlugin;
  variant?: 'floating' | 'inline';
  /** The buttons' size: `sm` (default), a row's; `lg`, a finger's. */
  size?: 'sm' | 'lg';
}) {
  const { audio } = props.plugin.models;
  const run = (id: string, args?: object) => void asPerson(props.plugin)(id, args);
  const isFailed = derive(audio.state, (s) => s === 'failed');
  const clip: ClipModel = {
    // one that failed has nothing to play
    duration: derive([audio.duration, isFailed], (d, f) => (f ? 0 : d)),
    time: audio.time,
    playing: derive(audio.state, (s) => s === 'playing' || s === 'loading'),
    loop: new State(false),
    reserve: derive(audio.src, (src) => src !== undefined),
    seek: (time) => run('audio.seek', { time }),
    play: () => run('audio.toggle'),
    pause: () => run('audio.pause'),
  };
  return (
    <PlaybackBar
      sequence={NoSteps}
      clip={clip}
      label="Narration"
      labels={Labels}
      format={(at) => formatElapsed(at)}
      variant={props.variant ?? 'inline'}
      size={props.size}
      actions={() => (
        <>
          <span role="status">
            {derive(audio.state, (s) => (s === 'failed' ? 'Could not play' : s === 'loading' ? 'Loading…' : ''))}
          </span>
          <Button
            variant="ghost"
            icon={<Icon name="x" />}
            title="Close the narration"
            onClick={() => run('audio.close')}
          />
        </>
      )}
    />
  );
}
