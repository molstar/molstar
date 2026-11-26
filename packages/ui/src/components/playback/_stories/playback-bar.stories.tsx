/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive } from '@molstar/core/reactive';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { Heading, Note, story } from '../../../_stories/support.js';
import { type Child, onCleanup } from '../../../dom/index.js';
import { DemoCanvas, demoGroups, StageBox } from '../../../stage/_stories/demo.js';
import { Stage } from '../../../stage/stage.js';
import { StageModel } from '../../../stage/stage-model.js';
import { StageToolbar } from '../../../stage/toolbar.js';
import { StatusLine } from '../../../status/status-line.js';
import { StatusModel } from '../../../status/status-model.js';
import { installTooltips } from '../../tooltip/tooltip.js';
import { ReferenceStory, type StoryOptions, type StoryStep } from '../bar-model.js';
import { PlaybackBar, type PlaybackBarLayout } from '../playback.js';
import { Stepper } from '../stepper-model.js';

// The playback bar over the reference story (playback §4): its layouts (full, compact), its states, frames, and in the
// stage's bottom row beside the toolbar, desktop and phone. The models tick while playing, and stop when the story goes.

const meta: Meta = { title: 'Components/Playback bar' };
export default meta;

/** A story like MolViewSpec's: a step without an animation, one that plays once, one that loops. */
const Steps: readonly StoryStep[] = [
  { title: 'Overview' },
  { title: 'The pocket opens', clip: 2.5 },
  { title: 'The ligand docks', clip: 1.5, autoplay: false },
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

/** Full: previous, play, next and where it is; then the step's animation: loop, scrubber, time, play / replay. */
export const Full: StoryObj = {
  render: () =>
    story(() => (
      <Backdrop>
        <Note>
          Step 1 has no animation: the animation part stays, disabled with why, so the step buttons never move. Steps 2
          and 4 play on show (4 loops); step 3 waits for its play.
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
          <Heading>No animation in this step</Heading>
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
      const labels = { frame: 'Model', countedValue: (f: number, n: number) => `model ${f} of ${n}` };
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
  const stage = new StageModel({ empty: false });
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
        canvas={<DemoCanvas stage={stage} />}
        status={<StatusLine status={status} />}
        chips={<PlaybackBar sequence={s.sequence} clip={s.clip} layout={layout} label="Story" />}
        corner={<StageToolbar groups={demoGroups()} stage={stage} />}
      />
    </StageBox>
  );
}

/** In the stage's bottom row: between the status and the toolbar, a pill as the toolbar is; compact on a small stage. */
export const InStage: StoryObj = {
  parameters: { layout: 'fullscreen' },
  render: () => story(() => <StageWithBar />),
};

/** A phone (390 × 700): the compact bar on the row with the folded toolbar, the status above. */
export const InStagePhone: StoryObj = {
  parameters: { layout: 'fullscreen' },
  render: () => story(() => <StageWithBar width="390px" height="700px" />),
};
