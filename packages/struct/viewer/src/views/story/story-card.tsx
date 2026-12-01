/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Story panel (viewer › Story): docked as every side panel (viewer › Layout), its header the current step's title (the
// part's `heading`), the step row (the playback bar, `inline`, where `viewerSpec.playback.place` puts it), the
// description in `@molstar/ui`'s Markdown with the viewer's host (command links as `link`, `#key` steps, blocked and
// inert links muted with their reasons, inline swatches, images bounded), the audio bar in its footer. A chunk of its
// own (`story-card-view.ts`). A step without a description says so, with a way to Snapshots. Hiding it closes the
// narration.

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import { Button } from '@molstar/ui/components/button/button';
import { Icon } from '@molstar/ui/components/icon/icon';
import { formatElapsed } from '@molstar/ui/components/playback/labels';
import { StepCard } from '@molstar/ui/components/playback/playback';
import type { StepperModel } from '@molstar/ui/components/playback/stepper-model';
import { domView, onCleanup, Show } from '@molstar/ui/dom';
import { ViewEmpty, ViewRow } from '@molstar/ui/shell/view-frame';
import type { StructPlugin } from '@molstar/struct-plugin';
import type {} from '@molstar/struct-plugin/default';
import { createMarkdownHost, DefaultMaxImageHeight } from '../../markdown.js';
import { playbackPlace, StoryPlaybackBar } from '../../playback.js';
import type { StructViewContext } from '../../spec.js';

type Run = (id: string, args?: object) => void;

/** The card's stepper over `plugin.models.snapshots`: every move a command, the description with the viewer's host. */
export function storyStepper(plugin: StructPlugin, run: Run): StepperModel {
  const snaps = plugin.models.snapshots;
  const index = derive([snaps.steps, snaps.current], (steps, key) => steps.findIndex((s) => s.key === key));
  const step = derive([snaps.steps, index], (steps, i) => steps[i]);
  return {
    count: derive(snaps.steps, (s) => s.length),
    index,
    titles: derive(snaps.steps, (s) => s.map((x) => x.title || x.key)),
    title: derive(step, (s) => (s ? s.title || s.key : undefined)),
    description: derive(step, (s) => s?.description || undefined),
    markdown: createMarkdownHost(plugin),
    playing: snaps.playing,
    previous: () => run('snapshot.previous'),
    next: () => run('snapshot.next'),
    goTo: (i) => {
      const key = snaps.steps.value[i]?.key;
      if (key) run('snapshot.apply', { key });
    },
    togglePlay: () => run(snaps.playing.value ? 'snapshot.stop' : 'snapshot.play'),
  };
}

/** The narration's bar in the card's footer (plugin › Models › Audio): play or pause, the time, the source, stop, close. */
function AudioBar(props: { plugin: StructPlugin; run: Run }) {
  const audio = props.plugin.models.audio;
  const playing = derive(audio.state, (s) => s === 'playing');
  const loading = derive(audio.state, (s) => s === 'loading');
  // a data URI's text is its bytes: named by its kind
  const name = derive(audio.src, (src) => (src?.startsWith('data:') ? 'Narration' : (src?.split('/').pop() ?? '')));
  return (
    <Show when={derive(audio.src, (src) => src !== undefined)}>
      {() => (
        <div class="msui-list" role="group" aria-label="Narration" data-story-audio="">
          <ViewRow
            icon={derive(audio.state, (s) => (s === 'failed' ? 'circle-alert' : 'volume-2')) as never}
            label={name}
            description={derive([audio.state, audio.time, audio.duration], (s, t, d) =>
              s === 'failed'
                ? 'Could not play'
                : s === 'loading'
                  ? 'Loading…'
                  : `${formatElapsed(t)} / ${formatElapsed(d)}`,
            )}
            trailing={
              <>
                <Button
                  variant="ghost"
                  size="xs"
                  rowState
                  icon={
                    <Show when={derive([playing, loading], (p, l) => p || l)} fallback={() => <Icon name="play" />}>
                      {() => <Icon name="pause" />}
                    </Show>
                  }
                  title={derive([playing, loading], (p, l) =>
                    l ? 'Cancel the narration' : p ? 'Pause the narration' : 'Play the narration',
                  )}
                  disabled={derive(audio.state, (s) => s === 'failed')}
                  onClick={() => props.run(loading.value ? 'audio.stop' : 'audio.toggle')}
                />
                <Button
                  variant="ghost"
                  size="xs"
                  rowState
                  icon={<Icon name="square" />}
                  title="Stop the narration"
                  disabled={derive(audio.state, (s) => s === 'idle' || s === 'failed')}
                  onClick={() => props.run('audio.stop')}
                />
                <Button
                  variant="ghost"
                  size="xs"
                  rowState
                  icon={<Icon name="x" />}
                  title="Close the player"
                  onClick={() => props.run('audio.close')}
                />
              </>
            }
          />
        </div>
      )}
    </Show>
  );
}

interface PersonRun {
  run(id: string, args: object, options: { origin: 'person' }): Promise<unknown>;
}

/** The Story card's body (a `card` part's view, `fill`). */
export const StoryCard = domView<StructViewContext>(({ ctx }) => {
  const { plugin, viewer } = ctx;
  const run: Run = (id, args = {}) =>
    void (plugin.commands as unknown as PersonRun).run(id, args, { origin: 'person' });
  const model = storyStepper(plugin, run);
  const options = viewer.spec.playback;
  // the step row is the playback bar while the card holds it (`auto`, `card`); `stage` and `off`: none here
  const inCard = playbackPlace(options?.place, true) === 'card';
  const hasAudio = 'audio' in plugin.models;
  // closing the card closes the narration (viewer › Story)
  onCleanup(() => {
    if (hasAudio && plugin.models.audio.src.value !== undefined) run('audio.close');
  });
  const empty: ReadonlyState<boolean> = derive(model.count, (n) => n === 0);
  return (
    <div style="display: flex; flex-direction: column; height: 100%; min-height: 0;" data-story-card="">
      <Show
        when={derive(empty, (e) => !e)}
        fallback={() => (
          <ViewEmpty
            action={
              <Button variant="ghost" size="sm" onClick={() => run('view.open', { view: 'core.tab.snapshots' })}>
                Snapshots
              </Button>
            }
          >
            There is no story. Add snapshots to tell one.
          </ViewEmpty>
        )}
      >
        {() => (
          <>
            <StepCard
              model={model}
              label="Story"
              bare
              title={false}
              maxImageHeight={viewer.spec.markdown?.maxImageHeight ?? DefaultMaxImageHeight}
              step={() =>
                inCard ? <StoryPlaybackBar plugin={plugin} {...(options ? { options } : {})} variant="inline" /> : null
              }
              {...(hasAudio ? { footer: () => <AudioBar plugin={plugin} run={run} /> } : {})}
            />
            {/* a step with no description says so: the story's words are its descriptions (viewer › Story) */}
            <Show when={derive([model.count, model.description!], (n, d) => n > 0 && !d)}>
              {() => (
                <ViewEmpty
                  action={
                    <Button variant="ghost" size="sm" onClick={() => run('view.open', { view: 'core.tab.snapshots' })}>
                      Snapshots
                    </Button>
                  }
                >
                  This snapshot has no description. Write one in Snapshots.
                </ViewEmpty>
              )}
            </Show>
          </>
        )}
      </Show>
    </div>
  );
});
