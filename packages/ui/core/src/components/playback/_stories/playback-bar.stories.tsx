/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, State } from '@molstar/core/reactive';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { stageCanvas } from '../../../stage/stage-canvas.js';
import { Heading, Note, StandInBackground, story } from '../../../_stories/support.js';
import { type Child, onCleanup } from '../../../dom/index.js';
import { DemoCanvas, demoGroups, StageBox } from '../../../stage/_stories/demo.js';
import { Stage } from '../../../stage/stage.js';
import { StageModel } from '../../../stage/stage-model.js';
import { StageToolbar } from '../../../stage/toolbar.js';
import { StatusLine } from '../../../status/status-line.js';
import { StatusModel } from '../../../status/status-model.js';
import { installTooltips } from '../../tooltip/tooltip.js';
import { ReferenceStory, type StoryOptions, type StoryStep } from '../bar-model.js';
import { PlaybackBar, type PlaybackBarLayout } from '../playback-bar.js';
import { Stepper } from '../stepper-model.js';

// The playback bar over the reference story (playback §4): folded (the steps and the animation's control) and unfolded,
// its layouts (full, compact), its states, frames, a card's step row, and in the stage's top-left corner, desktop and
// phone. The models tick while playing, and stop when the story goes.

const meta: Meta = { title: 'Components/Playback bar' };
export default meta;

/** A story like MultiViewSpec's: a step without an animation, one that plays once, one that loops. */
const Steps: readonly StoryStep[] = [
  { title: 'Overview' },
  { title: 'The pocket opens', clip: 2.5 },
  { title: 'The cluster docks', clip: 1.5, autoplay: false },
  { title: 'Rock and roll', clip: 3, loop: true },
  { title: 'Summary' },
];

function owned(options: Omit<StoryOptions, 'steps'> & { steps?: readonly StoryStep[] }): ReferenceStory {
  const s = new ReferenceStory({ steps: Steps, intervalMs: 3500, ...options });
  onCleanup(() => s.dispose());
  return s;
}

/** A stage-like backdrop for the floating bar, tooltips on. */
function Backdrop(props: { children: Child }) {
  return (
    <div
      ref={(el: HTMLElement) => onCleanup(installTooltips(el))}
      style="display: grid; gap: var(--msui-space-4); align-content: start; justify-items: start; padding: var(--msui-space-6); min-height: 100vh; background: var(--msui-surface-sunken);"
    >
      {props.children}
    </div>
  );
}

function bar(s: ReferenceStory, layout: PlaybackBarLayout = 'full') {
  return <PlaybackBar sequence={s.sequence} clip={s.clip} layout={layout} label="Story" />;
}

/** Folded (the default): the step controls and the animation's control; a press unfolds the scrubber. */
export const Folded: StoryObj = {
  render: () =>
    story(() => {
      const expanded = new State(false);
      return (
        <Backdrop>
          <Note>
            The steps and, on a step with an animation, its control (the film): a press shows the scrubber, the time and
            the animation's button (▶ in a circle beside the story's own; the turned arrow at its end); pressed again it
            folds. While the animation plays folded, a hairline under the film is its progress. Step 1 and 5 have none:
            nothing of it shows, and the step buttons stay put (the bar grows to the right). The two bars under the
            heading share one state, as a viewer keeps it.
          </Note>
          {(() => {
            const s = owned({ index: 1 });
            return <PlaybackBar sequence={s.sequence} clip={s.clip} foldable label="Story" />;
          })()}
          <Heading>Unfolded (the same state, kept by the host)</Heading>
          {(() => {
            const s = owned({ index: 3 });
            return <PlaybackBar sequence={s.sequence} clip={s.clip} foldable expanded={expanded} label="Story" />;
          })()}
          {(() => {
            const s = owned({ index: 2 });
            return <PlaybackBar sequence={s.sequence} clip={s.clip} foldable expanded={expanded} label="Story" />;
          })()}
          <Heading>One step with an animation: nothing to fold beside, the part shows</Heading>
          {(() => {
            const s = owned({ steps: [{ title: 'Opening', clip: 4, autoplay: false }] });
            return <PlaybackBar sequence={s.sequence} clip={s.clip} foldable label="Story" />;
          })()}
        </Backdrop>
      );
    }),
};

/** A step with no animation: the steps only (nothing of the animation's), or, kept (`keepClip`), the part disabled. */
export const NoAnimation: StoryObj = {
  render: () =>
    story(() => {
      const s = owned({ index: 0 });
      const kept = owned({ index: 0, keepClip: true });
      return (
        <Backdrop>
          <Note>Step 1 of a story whose other steps have animations. Next shows step 2's control.</Note>
          <PlaybackBar sequence={s.sequence} clip={s.clip} foldable label="Story" />
          <Heading>Kept: the part disabled with why (a host's option)</Heading>
          <PlaybackBar sequence={kept.sequence} clip={kept.clip} label="Story" />
        </Backdrop>
      );
    }),
};

/** In a card's step row (`variant="inline"`): no surface of its own, the row's width. */
export const InCard: StoryObj = {
  render: () =>
    story(() => {
      const s = owned({ index: 1 });
      return (
        <Backdrop>
          <div style="width: 340px; display: grid; gap: var(--msui-space-2); padding: var(--msui-space-3); background: var(--msui-surface); border: 1px solid var(--msui-line); border-radius: var(--msui-radius-lg);">
            <strong>The pocket opens</strong>
            <PlaybackBar sequence={s.sequence} clip={s.clip} foldable variant="inline" label="Story" />
            <span style="color: var(--msui-text-muted);">The step's description follows the bar.</span>
          </div>
        </Backdrop>
      );
    }),
};

/** `wrap={false}`: Previous is off at the first step and Next at the last, with why; the steps of a text, not a loop. */
export const Ends: StoryObj = {
  render: () =>
    story(() => (
      <Backdrop>
        {[0, 2, 4].map((index) => (
          <PlaybackBar sequence={owned({ index }).sequence} wrap={false} label="Story" />
        ))}
      </Backdrop>
    )),
};

/** `size="lg"`: a finger's buttons, on a phone's width with the scrubber open (the time gives its room), and wider. */
export const Finger: StoryObj = {
  render: () =>
    story(() => (
      <Backdrop>
        {[374, 560].map((width) => {
          const s = owned({ index: 1 });
          return (
            <div style={`width: ${width}px; background: var(--msui-surface); border-radius: var(--msui-radius-lg);`}>
              <PlaybackBar sequence={s.sequence} clip={s.clip} size="lg" variant="inline" label="Story" />
            </div>
          );
        })}
      </Backdrop>
    )),
};

/** Full: previous, play, next and where it is; then the step's animation: loop, scrubber, time, play / replay. */
export const Full: StoryObj = {
  render: () =>
    story(() => (
      <Backdrop>
        <Note>
          Unfolded, every part. Steps 1 and 5 have no animation: nothing of it shows. Steps 2 and 4 play on show (4
          loops); step 3 waits for its play.
        </Note>
        {bar(owned({}))}
        <Heading>One step with an animation: only its part</Heading>
        {bar(owned({ steps: [{ title: 'Opening', clip: 4, autoplay: false }] }))}
        <Heading>No animation anywhere: the steps only</Heading>
        {bar(owned({ steps: [{ title: 'A' }, { title: 'B' }, { title: 'C' }] }))}
      </Backdrop>
    )),
};

/** Compact: no time and no loop mark (the scrubber says them, its tooltip the step's title): for a phone or a small stage. */
export const Compact: StoryObj = {
  render: () =>
    story(() => (
      <Backdrop>
        {bar(owned({ index: 1 }), 'compact')}
        <Heading>At 280 px: the position goes too</Heading>
        <div style="width: 280px">{bar(owned({ index: 3 }), 'compact')}</div>
      </Backdrop>
    )),
};

/** Every state, side by side: idle, playing, at the end (Replay), looping, no animation, the loop as a toggle. */
export const States: StoryObj = {
  render: () =>
    story(() => {
      const idle = owned({ index: 2 });
      const playing = owned({ index: 1 });
      const ended = owned({ index: 2 });
      ended.clip.seek(1.5);
      const looping = owned({ index: 3 });
      const none = owned({ index: 0 });
      const toggle = owned({ index: 2, loopToggle: true });
      return (
        <Backdrop>
          <Heading>Idle: Play from here</Heading>
          {bar(idle)}
          <Heading>Playing: Pause, the stop in view</Heading>
          {bar(playing)}
          <Heading>At the end: Replay</Heading>
          {bar(ended)}
          <Heading>Looping: the mark (the story's loop, read only)</Heading>
          {bar(looping)}
          <Heading>No animation in this step: the steps only</Heading>
          {bar(none)}
          <Heading>The loop as a toggle (a model that offers one)</Heading>
          <PlaybackBar sequence={toggle.sequence} clip={toggle.clip} label="Story" />
        </Backdrop>
      );
    }),
};

/** Frames (a trajectory, a particle list's): the scrubber goes over the frames, a pixel a fraction for long ones. */
export const Frames: StoryObj = {
  render: () =>
    story(() => {
      const models = new Stepper({
        steps: Array.from({ length: 10 }, (_, i) => ({ title: `Model ${i + 1}` })),
        intervalMs: 300,
      });
      const long = new Stepper({
        steps: Array.from({ length: 100_000 }, (_, i) => ({ title: `Frame ${i + 1}` })),
        intervalMs: 50,
      });
      onCleanup(() => {
        models.dispose();
        long.dispose();
      });
      const labels = { frame: 'Model', countedValue: (f: string, n: string) => `model ${f} of ${n}` };
      return (
        <Backdrop>
          <PlaybackBar sequence={models} frames label="Trajectory" labels={labels} />
          <Heading>A hundred thousand frames</Heading>
          <PlaybackBar sequence={long} frames label="Frames" />
        </Backdrop>
      );
    }),
};

function StageWithBar(props: { width?: string; height?: string }) {
  const stage = new StageModel({ empty: false, background: StandInBackground });
  onCleanup(() => stage.dispose());
  const status = new StatusModel();
  onCleanup(() => status.retire());
  status.post('Loaded the story · 5 steps', 'success');
  const s = owned({ index: 1 });
  const layout = derive(stage.compact, (c): PlaybackBarLayout => (c ? 'compact' : 'full'));
  return (
    <StageBox width={props.width} height={props.height}>
      <Stage
        model={stage}
        canvasLabel="Stand-in view"
        canvas={<DemoCanvas stage={stage} />}
        status={<StatusLine status={status} returnFocus={stageCanvas} />}
        lead={<PlaybackBar sequence={s.sequence} clip={s.clip} layout={layout} foldable label="Story" />}
        corner={<StageToolbar groups={demoGroups()} stage={stage} />}
      />
    </StageBox>
  );
}

/** In the stage's top-left corner (`lead`), folded: clear of the status, the toolbar and the hover label. */
export const InStage: StoryObj = {
  parameters: { layout: 'fullscreen' },
  render: () => story(() => <StageWithBar />),
};

/** A phone (390 × 700): the same corner; unfolded, the compact layout, never wider than the stage. */
export const InStagePhone: StoryObj = {
  parameters: { layout: 'fullscreen' },
  render: () => story(() => <StageWithBar width="390px" height="700px" />),
};
