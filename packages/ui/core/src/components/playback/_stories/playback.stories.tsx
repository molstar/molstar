/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, State } from '@molstar/core/reactive';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { Heading, Note, story } from '../../../_stories/support.js';
import { type Child, onCleanup } from '../../../dom/index.js';
import { Button } from '../../button/button.js';
import { Segmented } from '../../segmented/segmented.js';
import { installTooltips } from '../../tooltip/tooltip.js';
import type { PlaybackLabels } from '../labels.js';
import { PlaybackDeck } from '../playback-deck.js';
import { MuteButton } from '../playback-parts.js';
import { StepCard as StepCardView } from '../step-card.js';
import { StepperRow } from '../stepper.js';
import { TimelineRow } from '../timeline-row.js';
import { type Step, Stepper as StepperRef } from '../stepper-model.js';
import {
  DefaultSpeeds,
  Durationless as DurationlessRef,
  formatPosition,
  type PositionFormat,
  type TimelineLane,
  Timeline as TimelineRef,
} from '../timeline-model.js';

// The playback controls over the reference models (playback §3): stepped, timed (by time, by count) and durationless,
// a step's card, a deck of all three, several clocks in one grid with their marks and lanes. The models tick while playing, and stop when the story goes.

const meta: Meta = { title: 'Components/Playback' };
export default meta;

const Tour: readonly Step[] = [
  {
    title: 'Overview',
    description:
      '# Overview\n\nThe whole scene, colored by strand. Use **next** to step through, or [jump to the site](#3).',
  },
  {
    title: 'The deep pocket',
    description: 'A deep cleft between the two domains, lined with *graded* beads.',
  },
  { title: 'The cluster', description: '## The cluster\n\nHeld by three ties and a clasp.' },
  { title: 'Conservation', description: 'Beads colored from variable (light) to conserved (dark).' },
  { title: 'Summary', description: 'Back to the whole scene.' },
];

const many: readonly Step[] = Array.from({ length: 32 }, (_, i) => ({
  title: `Scene ${i + 1}: ${['Overview', 'Pocket', 'Cluster', 'Interface', 'Surface', 'Cavity'][i % 6]}`,
}));

/** A stage-like backdrop for the floating controls, tooltips on. */
function Backdrop(props: { children: Child; width?: number }) {
  return (
    <div
      ref={(el: HTMLElement) => onCleanup(installTooltips(el))}
      style="display: grid; gap: var(--msui-space-4); align-content: start; padding: var(--msui-space-6); min-height: 100vh; background: var(--msui-surface-sunken);"
    >
      <div style={`display: grid; gap: var(--msui-space-4); width: ${props.width ?? 360}px;`}>{props.children}</div>
    </div>
  );
}

/** A model the story owns: stopped when the story goes. */
function owned<T extends { dispose(): void }>(model: T): T {
  onCleanup(() => model.dispose());
  return model;
}

/** An app's words for what one frame is (a sample's models). */
const ModelLabels: Partial<PlaybackLabels> = {
  frames: 'Models',
  frame: 'Model',
  previousFrame: 'Previous model',
  nextFrame: 'Next model',
  countedValue: (frame, count) => `model ${frame} of ${count}`,
};

/** Stepped: dots up to seven; past that "i / N" opens a filterable list. A mute at the end. */
export const Stepper: StoryObj = {
  render: () =>
    story(() => {
      const muted = new State(false);
      return (
        <Backdrop>
          <Heading>Five steps</Heading>
          <PlaybackDeck>
            <StepperRow
              model={owned(new StepperRef({ steps: Tour, intervalMs: 2000 }))}
              actions={() => <MuteButton muted={muted} onClick={() => muted.set(!muted.value)} />}
            />
          </PlaybackDeck>
          <Heading>Thirty-two scenes</Heading>
          <PlaybackDeck>
            <StepperRow model={owned(new StepperRef({ steps: many, index: 11 }))} label="Scenes" />
          </PlaybackDeck>
        </Backdrop>
      );
    }),
};

/** Timed (a length in seconds: the scrubber is a time) and counted (frames: the scrubber is an index). */
export const Timeline: StoryObj = {
  render: () =>
    story(() => (
      <Backdrop>
        <Heading>Timed</Heading>
        <PlaybackDeck>
          <TimelineRow model={owned(new TimelineRef({ duration: 2.4 }))} label="Transition" />
        </PlaybackDeck>
        <Heading>By count, with a speed</Heading>
        <PlaybackDeck>
          <TimelineRow
            model={owned(new TimelineRef({ count: 50, speeds: DefaultSpeeds }))}
            label="1ABC"
            labels={ModelLabels}
          />
        </PlaybackDeck>
        <Heading>No clock yet: one line in the row's place</Heading>
        <PlaybackDeck>
          <TimelineRow model={undefined} label="Simulation" icon="orbit" />
        </PlaybackDeck>
      </Backdrop>
    )),
};

/**
 * Durationless: no length, so no scrubber; play, what it ran (time, steps), one step while paused, restart, a speed.
 * Running, paused, steps only, a spin with only play and its time.
 */
export const Durationless: StoryObj = {
  render: () =>
    story(() => {
      const running = owned(new DurationlessRef({ speeds: DefaultSpeeds }));
      running.play();
      const paused = owned(new DurationlessRef({ speeds: DefaultSpeeds }));
      for (let i = 0; i < 340; i++) paused.stepOnce?.();
      const steps = owned(new DurationlessRef({ elapsed: false, restart: false }));
      const spin = owned(new DurationlessRef({ steps: false, stepOnce: false, restart: false }));
      spin.play();
      return (
        <Backdrop>
          <Heading>Running</Heading>
          <PlaybackDeck>
            <TimelineRow model={running} label="Simulation" icon="orbit" />
          </PlaybackDeck>
          <Heading>Paused at a step</Heading>
          <PlaybackDeck>
            <TimelineRow model={paused} label="Simulation" icon="orbit" />
          </PlaybackDeck>
          <Heading>Steps only</Heading>
          <PlaybackDeck>
            <TimelineRow model={steps} label="Stream" icon="refresh-cw" />
          </PlaybackDeck>
          <Heading>A spin: play and its time</Heading>
          <PlaybackDeck>
            <TimelineRow model={spin} label="Spin" icon="rotate-3d" />
          </PlaybackDeck>
        </Backdrop>
      );
    }),
};

/** A step's card: its title, its position, its description (markdown; a heading that repeats the title is dropped). */
export const StepCard: StoryObj = {
  render: () =>
    story(() => (
      <Backdrop>
        <StepCardView model={owned(new StepperRef({ steps: Tour }))} label="Tour" />
        <Note>One step: the title and the description, nothing to step through.</Note>
        <StepCardView model={owned(new StepperRef({ steps: Tour.slice(0, 1) }))} label="Tour" />
      </Backdrop>
    )),
};

/** A step's card read for itself (`textSize: 'md'`): its description at reading size, 14/20, its headings a step up. */
export const StepCardReading: StoryObj = {
  render: () =>
    story(() => (
      <Backdrop>
        <StepCardView model={owned(new StepperRef({ steps: Tour }))} label="Tour" textSize="md" />
      </Backdrop>
    )),
};

/** The deck with all three kinds, a row each. */
export const Deck: StoryObj = {
  render: () =>
    story(() => (
      <Backdrop width={400}>
        <PlaybackDeck>
          <StepperRow model={owned(new StepperRef({ steps: Tour }))} />
          <TimelineRow model={owned(new TimelineRef({ duration: 1.6 }))} label="Transition" />
          <TimelineRow model={owned(new TimelineRef({ count: 20 }))} label="1ABC" labels={ModelLabels} />
          <TimelineRow model={owned(new DurationlessRef({ steps: false, speeds: DefaultSpeeds }))} label="Spin" />
        </PlaybackDeck>
      </Backdrop>
    )),
};

/** Lanes in two groups (the second folded at first: one lane of its lanes' marks and their count), and a lane alone. */
const ClockLanes: readonly TimelineLane[] = [
  {
    label: 'Events',
    lanes: [
      {
        label: 'Contacts',
        spans: [
          { from: 0.4, to: 1.6, label: 'First contact' },
          { from: 2.6, to: 3.2, label: 'Second' },
        ],
      },
      { label: 'Exchanges', instants: [1.1, 1.9, 2.2, 3.5].map((at) => ({ at, label: 'Exchange' })) },
    ],
  },
  {
    label: 'Phases',
    folded: true,
    lanes: [
      { label: 'Warm-up', spans: [{ from: 0, to: 0.8, label: 'Warm-up' }] },
      { label: 'Run', spans: [{ from: 0.8, to: 3.6, label: 'Run' }] },
      { label: 'Cool-down', spans: [{ from: 3.6, to: 4, label: 'Cool-down' }] },
    ],
  },
  { label: 'Notes', instants: [{ at: 3, label: 'A note' }] },
];

/** The readout's two clocks: the time in seconds, or the frame it is at (25 a second). */
const AsFrames: PositionFormat = (p, unit) => (unit === 'seconds' ? `frame ${Math.round(p * 25)}` : String(p));

/** The host's grid for rows on its columns: a names column, one track, the readout and the controls. */
const ClockGrid =
  'display: grid; grid-template-columns: [names-start] 112px [names-end track-start] minmax(0, 1fr) [track-end readout-start] auto [readout-end controls-start] auto [controls-end]; border-radius: var(--msui-radius-lg); background: var(--msui-surface-raised); box-shadow: inset 0 0 0 1px var(--msui-line), var(--msui-shadow-float);';

/**
 * Several clocks in one grid (`columns: 'host'`): three rows with their marks (a press seeks there; one Tab stop after
 * the scrubber, the arrows between them), the first with lanes in two groups (Phases folded: its lanes' marks in one
 * lane, their count at its end) on the same track's edges and one playhead across them; the readout switched between
 * two clocks (`format` a state). Below, one row on its own columns with its lanes, measured from its scrubber.
 */
export const Clocks: StoryObj = {
  render: () =>
    story(() => {
      const readout = new State<'seconds' | 'frames'>('seconds');
      const format = derive(readout, (r) => (r === 'frames' ? AsFrames : formatPosition));
      const simulation = owned(new TimelineRef({ duration: 4, speeds: DefaultSpeeds }));
      const recording = owned(new TimelineRef({ count: 48 }));
      const narration = owned(new TimelineRef({ duration: 12 }));
      return (
        <Backdrop width={560}>
          <Segmented
            label="Readout"
            value={readout}
            options={[
              { value: 'seconds', label: 'Seconds' },
              { value: 'frames', label: 'Frames' },
            ]}
          />
          <Heading>Three clocks on one grid</Heading>
          <section aria-label="Clocks" style={ClockGrid}>
            <TimelineRow
              model={simulation}
              label="Simulation"
              icon="orbit"
              columns="host"
              format={format}
              marks={[
                { at: 0.4, label: 'Bound' },
                { at: 2, label: 'Opened', glyph: 'dot' },
                { at: 3.6, label: 'Released', glyph: 'diamond' },
              ]}
              lanes={ClockLanes}
            />
            <TimelineRow
              model={recording}
              label="Recording"
              columns="host"
              marks={[
                { at: 12, label: 'Cut' },
                { at: 30, label: 'Cut' },
              ]}
            />
            <TimelineRow
              model={narration}
              label="Narration"
              icon="clock"
              columns="host"
              format={format}
              marks={[
                { at: 3, label: 'Chapter 2' },
                { at: 8, label: 'Chapter 3' },
              ]}
            />
          </section>
          <Heading>One row with wide actions, its controls from their start</Heading>
          <section aria-label="Run" style={ClockGrid}>
            <TimelineRow
              model={owned(new DurationlessRef())}
              label="Run"
              columns="host"
              // after play, the host's actions take their width once (`controls: 'start'`, playback §3)
              controls="start"
              actions={() => (
                <>
                  <Button size="sm">Export</Button>
                  <Button size="sm">Clear marks</Button>
                </>
              )}
            />
          </section>
          <Heading>One row on its own columns, its lanes under it</Heading>
          <PlaybackDeck>
            <TimelineRow
              model={owned(new TimelineRef({ duration: 4 }))}
              label="Simulation"
              format={format}
              marks={[{ at: 2, label: 'Opened' }]}
              lanes={ClockLanes}
            />
          </PlaybackDeck>
        </Backdrop>
      );
    }),
};
