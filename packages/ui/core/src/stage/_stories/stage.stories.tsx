/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, State } from '@molstar/core/reactive';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { stageCanvas } from '../stage-canvas.js';
import { StandInBackground, story } from '../../_stories/support.js';
import { Button } from '../../components/button/button.js';
import { PlaybackDeck } from '../../components/playback/playback-deck.js';
import { StepperRow } from '../../components/playback/stepper.js';
import { TimelineRow } from '../../components/playback/timeline-row.js';
import { Stepper } from '../../components/playback/stepper-model.js';
import { Durationless, Timeline } from '../../components/playback/timeline-model.js';
import { onCleanup } from '../../dom/index.js';
import { ScaleBar } from '../../components/scale-bar/scale-bar.js';
import { StatusLine } from '../../status/status-line.js';
import { StatusModel } from '../../status/status-model.js';
import { Stage } from '../stage.js';
import { StageModel, type StageModelOptions } from '../stage-model.js';
import { StageToolbar } from '../toolbar.js';
import { BottomRowDemo } from './bottom-row.js';
import { DemoChips } from './chips.js';
import { EmptyMark } from './empty-mark.js';
import { LassoDemo } from './lasso.js';
import { PaintDemo } from './paint.js';
import { StageCardDemo } from './stage-card.js';
import { DemoBand, DemoCanvas, demoGroups, Pill, StageBox } from './demo.js';

const meta: Meta = { title: 'Stage/Stage' };
export default meta;

/** A model for the story's lifetime. */
function model(options: StageModelOptions): StageModel {
  const stage = new StageModel({ background: StandInBackground, ...options });
  onCleanup(() => stage.dispose());
  return stage;
}

/** Loaded: the canvas stand-in, the toolbar in the corner; hover a bead: its label shows in the corner above it. */
export const Loaded: StoryObj = {
  render: () =>
    story(() => {
      const stage = model({ empty: false });
      const status = new StatusModel();
      onCleanup(() => status.retire());
      status.post('S-102 loaded', 'success');
      return (
        <StageBox>
          <Stage
            model={stage}
            canvasLabel="Stand-in view"
            canvas={<DemoCanvas stage={stage} />}
            status={<StatusLine status={status} returnFocus={stageCanvas} />}
            corner={<StageToolbar groups={demoGroups()} stage={stage} />}
          />
        </StageBox>
      );
    }),
};

/** Empty: after 700 ms, the glass wordmark (press it); the canvas is quiet. Load fills it, Clear empties it again. */
export const Empty: StoryObj = {
  render: () =>
    story(() => {
      const stage = model({});
      return (
        <StageBox>
          <Stage
            model={stage}
            emptyMark={EmptyMark}
            canvas={<DemoCanvas stage={stage} />}
            lead={
              <div style="display: flex; gap: var(--msui-space-2)">
                <Button size="sm" onClick={() => stage.setEmpty(false)}>
                  Load
                </Button>
                <Button size="sm" onClick={() => stage.setEmpty(true)}>
                  Clear
                </Button>
              </div>
            }
            status={<Pill>{derive(stage.mark, (m) => `mark: ${m}`)}</Pill>}
            corner={<StageToolbar groups={demoGroups()} stage={stage} />}
          />
        </StageBox>
      );
    }),
};

/** The hover label beside the pointer: one read and one write a frame, flipped near the edges. */
export const HoverAtCursor: StoryObj = {
  render: () =>
    story(() => {
      const stage = model({ empty: false, hoverPlacement: 'cursor' });
      return (
        <StageBox>
          <Stage
            model={stage}
            canvas={<DemoCanvas stage={stage} />}
            corner={<StageToolbar groups={demoGroups()} stage={stage} />}
          />
        </StageBox>
      );
    }),
};

/**
 * A band on top (a sequence's shape): the canvas's color behind it, fading out below it (the faded part lets the
 * pointer through to the canvas); the chrome starts under it (`topInset`, shown top left). Hover a bead.
 */
export const BandOnTop: StoryObj = {
  render: () =>
    story(() => {
      const stage = model({ empty: false });
      return (
        <StageBox>
          <Stage
            model={stage}
            canvas={<DemoCanvas stage={stage} />}
            top={<DemoBand stage={stage} />}
            lead={
              <div style="display: flex; gap: var(--msui-space-2); align-items: center">
                <Pill>{derive(stage.topInset, (px) => `topInset: ${px}px`)}</Pill>
                <Button size="sm" onClick={() => stage.showBand(!stage.band.value)}>
                  Toggle the band
                </Button>
              </div>
            }
            corner={<StageToolbar groups={demoGroups()} stage={stage} />}
          />
        </StageBox>
      );
    }),
};

/** Busy: work under way on an empty stage holds the mark back; it comes 700 ms after the work ends. */
export const Busy: StoryObj = {
  render: () =>
    story(() => {
      const stage = model({});
      stage.setBusy(true);
      return (
        <StageBox>
          <Stage
            model={stage}
            emptyMark={EmptyMark}
            canvas={<DemoCanvas stage={stage} />}
            lead={
              <Button size="sm" onClick={() => stage.setBusy(!stage.busy.value)}>
                {derive(stage.busy, (b) => (b ? 'End the work' : 'Start work'))}
              </Button>
            }
            status={<Pill>{derive(stage.busy, (b) => (b ? 'Loading…' : 'Idle'))}</Pill>}
          />
        </StageBox>
      );
    }),
};

const Backgrounds: readonly (readonly [string, string])[] = [
  ['White', '#ffffff'],
  ['Light grey', '#e4e7eb'],
  ['Mid grey', '#767676'],
  ['Teal', '#2f6f8f'],
  ['Night', '#0f1115'],
];

/** The ink: pick a background; the chrome over it (toolbar, label, band) takes the theme that reads on it. */
export const Ink: StoryObj = {
  render: () =>
    story(() => {
      const stage = model({ empty: false, background: '#0f1115' });
      return (
        <StageBox>
          <Stage
            model={stage}
            canvas={<DemoCanvas stage={stage} />}
            top={<DemoBand stage={stage} rows={1} />}
            lead={
              <div style="display: flex; flex-wrap: wrap; gap: var(--msui-space-1)">
                {Backgrounds.map(([label, color]) => (
                  <Button
                    size="sm"
                    pressed={derive(stage.background, (b) => b === color)}
                    onClick={() => stage.setBackground(color)}
                  >
                    {label}
                  </Button>
                ))}
              </div>
            }
            status={<Pill>{derive(stage.ink, (i) => `${i.color}: ${i.theme} chrome`)}</Pill>}
            corner={<StageToolbar groups={demoGroups()} stage={stage} />}
          />
        </StageBox>
      );
    }),
};

/** Compact (narrow): the toolbar folds into one button, the status takes a row of its own above. */
export const Compact: StoryObj = {
  render: () =>
    story(() => {
      const stage = model({ empty: false });
      return (
        <StageBox width="360px" height="560px">
          <Stage
            model={stage}
            canvas={<DemoCanvas stage={stage} />}
            status={<Pill>S-102 loaded, 1 strand</Pill>}
            chips={<Pill>Bead 42</Pill>}
            corner={<StageToolbar groups={demoGroups()} stage={stage} />}
          />
        </StageBox>
      );
    }),
};

/** The status and chips: a message that fades, an error that stays, a task with progress and Cancel, a selection chip. */
export const StatusAndChips: StoryObj = {
  render: () =>
    story(() => {
      const stage = model({ empty: false });
      const status = new StatusModel();
      onCleanup(() => status.retire());
      let progress = 0;
      const timer = setInterval(() => {
        progress = (progress + 0.05) % 1.05;
        status.putTask({ id: 'load', label: 'Loading S-102', progress, abort: () => status.removeTask('load') });
      }, 300);
      onCleanup(() => clearInterval(timer));
      const chips = new State<readonly string[]>(['12 beads']);
      const select = () => chips.set(['12 beads']);
      return (
        <StageBox>
          <Stage
            model={stage}
            canvasLabel="Stand-in view"
            canvas={<DemoCanvas stage={stage} />}
            lead={
              <div style="display: flex; flex-wrap: wrap; gap: var(--msui-space-1)">
                <Button size="sm" onClick={() => status.post('Saved the session', 'success')}>
                  Message
                </Button>
                <Button
                  size="sm"
                  onClick={() => status.post('Could not read s-107.dat', 'error', { detail: 'line 12' })}
                >
                  Error
                </Button>
                <Button size="sm" onClick={select}>
                  Select
                </Button>
              </div>
            }
            status={<StatusLine status={status} returnFocus={stageCanvas} />}
            chips={<DemoChips chips={chips.asReadonly} clear={() => chips.set([])} />}
            corner={<StageToolbar groups={demoGroups()} stage={stage} />}
          />
        </StageBox>
      );
    }),
};

/**
 * The bottom row beside a docked column (stage §2, who yields), at 560, 800, 1000 and 1440: the chips are cut first, to
 * their first characters and no more, then the status (hover it: whole), never the corner's toolbar; short of room for
 * that, the status has a row of its own, then whole chips go (560). With room for all the chips are in the middle. The
 * last two keep 160 px of the middle clear (`reserve`).
 */
export const BottomRow: StoryObj = {
  render: () =>
    story(() => (
      <div style="display: grid; gap: var(--msui-space-3); padding: var(--msui-space-3);">
        <BottomRowDemo width={560} message="short" />
        <BottomRowDemo width={800} message="long" />
        <BottomRowDemo width={800} message="short" />
        <BottomRowDemo width={1000} message="long" />
        <BottomRowDemo width={1440} message="long" />
        <BottomRowDemo width={1440} message="short" />
        <BottomRowDemo width={800} message="long" reserve={160} />
        <BottomRowDemo width={1440} message="long" reserve={160} />
      </div>
    )),
};

/**
 * A scale in the bottom row's middle (stage §2, `reserve`; scale-bar §2), on a light and a dark canvas and a narrow
 * one: a message, a bar in the corner and a zoom (the slider) come and go, the scale's box stays at the middle, or as
 * near it as the corner leaves, and its color is the canvas's ink.
 */
export const Scale: StoryObj = {
  render: () =>
    story(() => (
      <div style="display: grid; justify-items: start; gap: var(--msui-space-3); padding: var(--msui-space-3);">
        {[
          { background: '#ffffff', width: '900px' },
          { background: '#101418', width: '900px' },
          { background: '#ffffff', width: '400px' },
        ].map(({ background, width }) => {
          const stage = new StageModel({ empty: false, background });
          const status = new StatusModel();
          onCleanup(() => (stage.dispose(), status.retire()));
          const perPixel = new State<number | undefined>(0.8);
          return (
            <StageBox width={width} height="240px">
              <Stage
                model={stage}
                canvasLabel="Stand-in view"
                canvas={<DemoCanvas stage={stage} />}
                reserve={120}
                lead={
                  <div style="display: flex; align-items: center; gap: var(--msui-space-1)">
                    <Button size="sm" onClick={() => status.post('Saved the session', 'success')}>
                      Message
                    </Button>
                    <Button size="sm" onClick={() => stage.showInRow('bar', !stage.row.value.length)}>
                      Bar
                    </Button>
                    <input
                      type="range"
                      aria-label="Zoom"
                      min="-2"
                      max="2"
                      step="0.01"
                      value="0"
                      onInput={(e: Event) => perPixel.set(10 ** Number((e.target as HTMLInputElement).value))}
                    />
                  </div>
                }
                status={<StatusLine status={status} returnFocus={stageCanvas} />}
                chips={
                  <div data-demo-scale="">
                    <ScaleBar perPixel={perPixel} format={(v) => `${v} m`} />
                  </div>
                }
                row={{ bar: () => <Pill>3 beads selected</Pill> }}
                corner={<StageToolbar groups={demoGroups()} stage={stage} />}
              />
            </StageBox>
          );
        })}
      </div>
    )),
};

/** Playback: a deck top-left, under a band (a tour's steps, a timed animation, a simulation without an end). */
export const Playback: StoryObj = {
  render: () =>
    story(() => {
      const stage = model({ empty: false });
      const steps = ['Overview', 'The pocket', 'The cluster', 'Summary'].map((title) => ({ title }));
      const stepper = new Stepper({ steps, intervalMs: 2000 });
      const timed = new Timeline({ duration: 4 });
      const free = new Durationless({});
      onCleanup(() => {
        stepper.dispose();
        timed.dispose();
        free.dispose();
      });
      return (
        <StageBox>
          <Stage
            model={stage}
            canvas={<DemoCanvas stage={stage} />}
            top={<DemoBand stage={stage} rows={1} />}
            lead={
              <PlaybackDeck>
                <StepperRow model={stepper} label="Tour" />
                <TimelineRow model={timed} />
                <TimelineRow model={free} />
              </PlaybackDeck>
            }
            corner={<StageToolbar groups={demoGroups()} stage={stage} />}
          />
        </StageBox>
      );
    }),
};

/**
 * A card at the top left, the last of the lead, and the chrome going idle while it plays.
 *
 * Try: step with the card's arrows; fold it and close it; turn the deck on; turn Long text on and scroll it; drag First
 * past Second in the card and press Escape in mid drag; narrow the stage to its least. Press Play and leave the pointer
 * still over the canvas for 3 s, then move it; again with Keep the caption off; while idle press Tab.
 *
 * What should happen: the card is under the line, and under the deck where there is one; every block is as high as the
 * line's; a long text scrolls in the room above the bottom row; Escape in mid drag leaves the card open, and closes it
 * after; under 480 px wide the card is its title alone until it is unfolded. Playing, the line, the deck, the bottom row
 * and the corner fade together after 3 s, the caption staying where it was (or fading with them); a move, a key or the
 * pointer resting on the chrome brings everything back, and Tab lands in the chrome.
 */
export const Card: StoryObj = { render: () => story(() => <StageCardDemo />) };

/**
 * A paint tool's stroke (stage §3.4, A move's samples): each move lands its samples, the browser's coalesced ones and
 * the slop's with the first. Draw fast circles, then pick Moves only: the same strokes from the moves' points alone are
 * cut into chords and start past the press. The count says how many samples the last stroke's moves carried.
 */
export const PaintStroke: StoryObj = { render: () => story(() => <PaintDemo />) };

/**
 * A tool an app writes in a few lines (stage §3.4; `_stories/lasso.tsx`): a lasso picks the shapes inside its loop, by
 * mouse, finger or pen (its line as wide as a pen presses).
 *
 * Try: draw a loop; press Escape in mid drag, then again; hold Space and drag; turn the wheel; pinch.
 *
 * What should happen: the loop is drawn over the canvas and under the chip, and the shapes inside are picked at the
 * release; Escape in mid drag leaves nothing and keeps the tool, the next ends it; with Space held the canvas pans.
 */
export const Lasso: StoryObj = { render: () => story(() => <LassoDemo />) };
