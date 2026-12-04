/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The story's audio bar on the real plugin: the Story card's footer (never inside the text), over `plugin.models.audio`
// (`src`, `state`, `time`, `duration`); play/pause (`audio.toggle`; cancel, `audio.stop`, while it loads or starts),
// the time, stop (`audio.stop`). Shown while a description's link has opened audio; the narration keeps playing across
// steps unless the host switches on `audio.behavior.stop-on-step`. Apart from the playback bar in the stage's bottom
// row.

import { derive } from '@molstar/core/reactive';
import { Button } from '@molstar/ui/components/button/button';
import { Icon } from '@molstar/ui/components/icon/icon';
import { formatElapsed } from '@molstar/ui/components/playback/labels';
import { Show } from '@molstar/ui/dom';
import type { RealPlugin } from './real-plugin.js';

const footer =
  'display: flex; align-items: center; gap: var(--msui-space-2); padding: var(--msui-space-2) var(--msui-space-3); border-top: 1px solid var(--msui-line); font-size: var(--msui-text-xs); color: var(--msui-text-muted);';

/** What the bar says past the time: loading, failed. */
const stateText = { idle: '', loading: 'Loading…', playing: '', paused: '', failed: 'Could not play' } as const;

export function StoryAudioBar(props: { real: RealPlugin }) {
  const { plugin, surface } = props.real;
  const audio = plugin.models.audio;
  const run = (id: 'audio.toggle' | 'audio.stop') => () => void surface.commands.run(id, {});
  const playing = derive(audio.state, (s) => s === 'playing');
  // while it loads or starts, the control cancels (a second press never says "Not playing")
  const loading = derive(audio.state, (s) => s === 'loading');
  // a data URI's text is its bytes: named by its kind
  const name = derive(audio.src, (src) => (src?.startsWith('data:') ? 'Inline audio' : (src?.split('/').pop() ?? '')));
  return (
    <Show when={derive(audio.src, (src) => src !== undefined)}>
      {() => (
        <div data-real="audio" role="group" aria-label="Narration" style={footer}>
          <Button
            variant="ghost"
            size="sm"
            data-real="audio-toggle"
            icon={
              <Show
                when={loading}
                fallback={() => (
                  <Show when={playing} fallback={() => <Icon name="play" />}>
                    {() => <Icon name="pause" />}
                  </Show>
                )}
              >
                {() => <Icon name="x" />}
              </Show>
            }
            title={derive([playing, loading], (p, l) =>
              l ? 'Cancel the narration' : p ? 'Pause the narration' : 'Play the narration',
            )}
            onClick={() => run(loading.value ? 'audio.stop' : 'audio.toggle')()}
          />
          <span data-real="audio-time" style="font-variant-numeric: tabular-nums;">
            {derive([audio.time, audio.duration], (t, d) => `${formatElapsed(t)} / ${formatElapsed(d)}`)}
          </span>
          <span
            data-real="audio-name"
            style="flex: 1; min-width: 0; overflow: hidden; text-overflow: ellipsis; white-space: nowrap;"
          >
            {derive([name, audio.state], (n, s) => (stateText[s] ? `${n}: ${stateText[s]}` : n))}
          </span>
          <Button
            variant="ghost"
            size="sm"
            data-real="audio-stop"
            icon={<Icon name="square" />}
            title="Stop the narration"
            disabled={derive(audio.state, (s) => s === 'idle' || s === 'failed')}
            onClick={run('audio.stop')}
          />
        </div>
      )}
    </Show>
  );
}
