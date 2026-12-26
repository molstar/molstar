/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The playback views' text (playback §3): every word they show or say, English by default. DOM-free: what a row says is
// a pure function of the model and these (`timelineValueText`), so a headless host says the same. What one frame or
// step is called ("model", "scene") is the app's: it sets the words that name it.

/** The playback views' own text (`DefaultPlaybackLabels` English); parametrized ones are functions. */
export interface PlaybackLabels {
  /** The deck's name. */
  deck: string;
  /** A stepper's name when its row or card is given none (`label`). */
  steps: string;
  /** The position button's name when past `MaxDots`: the row's name and the current step's title (if any). */
  stepPosition: (name: string, title: string | undefined) => string;
  /** The position button's tooltip when no step is current. */
  noStep: (name: string) => string;
  /** The list's filter: its placeholder. */
  filter: string;
  /** The list's filter: its accessible name. */
  filterSteps: (name: string) => string;
  previous: string;
  next: string;
  /** Previous and Next with the title of the step they go to, where the bar has the titles. */
  previousStep: (title: string) => string;
  nextStep: (title: string) => string;
  /** Why Previous or Next is off at an end that does not go round. */
  atFirst: string;
  atLast: string;
  atFirstFrame: string;
  atLastFrame: string;
  play: string;
  pause: string;
  /** A timeline row's line when it has no clock (no model to play): what stands in place of its controls. */
  noClock: string;
  /** A timed row's name when given none. */
  timeline: string;
  /** A counted row's name when given none. */
  frames: string;
  /** A durationless row's name when given none. */
  durationless: string;
  /** A timed scrubber's name. */
  time: string;
  /** A counted scrubber's name. */
  frame: string;
  previousFrame: string;
  nextFrame: string;
  /** A row's position as shown, from the formatted position and length (`format`): "0.4 s / 2.0 s", "3 / 10". */
  position: (time: string, duration: string) => string;
  /** A timed scrubber's value as said, from the formatted time and duration: "1.2 s of 4.0 s". */
  timedValue: (time: string, duration: string) => string;
  /** A counted scrubber's value as said, from the formatted frame (1-based) and count (`format`): "frame 3 of 10". */
  countedValue: (frame: string, count: string) => string;
  /** How long a durationless model ran (seconds, whole): "12 s", "1:05". */
  elapsed: (seconds: number) => string;
  /** How far a durationless model ran: "step 340". */
  stepCount: (steps: number) => string;
  /** A durationless status's name, after its row. */
  status: (name: string) => string;
  /** A durationless status's value while running, from what it ran ("12 s, step 340", or empty). */
  running: (ran: string) => string;
  /** A durationless status's value while paused, from what it ran. */
  paused: (ran: string) => string;
  /** One step, while paused. */
  stepOnce: string;
  /** One step's tooltip while it is disabled (playing). */
  stepOncePlaying: string;
  restart: string;
  /** The speed choice's name. */
  speed: string;
  /** A timeline row's marks: their group's name. */
  marks: string;
  /** A mark's name, from its words and its formatted position: "Binding, 1.2 s"; a lane's instant's too. */
  mark: (label: string, at: string) => string;
  /** A timeline row's lanes: their group's name. */
  lanes: string;
  /** A lane's span as said and tipped, from its words and its formatted ends: "Bound, 0.5 s – 2.0 s". */
  laneSpan: (label: string, from: string, to: string) => string;
  /** A folded group's count as said: "3 lanes". */
  laneCount: (count: number) => string;
  /** A speed as a choice says it: "1×". */
  speedValue: (speed: number) => string;
  mute: string;
  /** The playback bar's name (playback §4). */
  bar: string;
  /** The bar's clip part: its name. */
  animation: string;
  /** The clip's button, by what a press does. */
  playAnimation: string;
  pauseAnimation: string;
  replay: string;
  /** The loop toggle's name; the loop mark's tooltip while it loops. */
  loop: string;
  looping: string;
  /** The clip's part, disabled: why. */
  noAnimation: string;
  /** The animation's control: its name (fixed; `aria-expanded` says its state), its tooltip by what a press does. */
  animationScrubber: string;
  showAnimation: string;
  hideAnimation: string;
  /** The bar's position as shown, 1-based ("3 / 8"; "–" for none). */
  barPosition: (index: number, count: number) => string;
  /** The position's button, where it opens the steps' list: its name, from where it is (`barPosition` or the title). */
  goToStep: (where: string) => string;
  /** The bar's position as said, with the step's title ("Step 3 of 8: Detail"). */
  barPositionSaid: (index: number, count: number, title: string | undefined) => string;
  /** A value said, or a tooltip, while it loops ("1.2 s of 4.0 s, looping"). */
  loopingValue: (said: string) => string;
}

/** Time run, whole: "12 s", "1:05", "1:02:05". */
export function formatElapsed(s: number): string {
  const t = Math.floor(Math.max(0, s) || 0);
  if (t < 60) return `${t} s`;
  const h = Math.floor(t / 3600);
  const m = Math.floor((t % 3600) / 60);
  const sec = String(t % 60).padStart(2, '0');
  return h ? `${h}:${String(m).padStart(2, '0')}:${sec}` : `${m}:${sec}`;
}

export const DefaultPlaybackLabels: PlaybackLabels = {
  deck: 'Playback',
  steps: 'Steps',
  stepPosition: (name, title) => (title ? `${name}: ${title}` : name),
  noStep: (name) => `No ${name.toLowerCase()}`,
  filter: 'Filter',
  filterSteps: (name) => `Filter ${name.toLowerCase()}`,
  previous: 'Previous',
  next: 'Next',
  previousStep: (title) => `Previous: ${title}`,
  nextStep: (title) => `Next: ${title}`,
  atFirst: 'This is the first step',
  atLast: 'This is the last step',
  atFirstFrame: 'This is the first frame',
  atLastFrame: 'This is the last frame',
  play: 'Play',
  pause: 'Pause',
  noClock: 'Nothing to play',
  timeline: 'Timeline',
  frames: 'Frames',
  durationless: 'Playback',
  time: 'Time',
  frame: 'Frame',
  previousFrame: 'Previous frame',
  nextFrame: 'Next frame',
  position: (time, duration) => `${time} / ${duration}`,
  timedValue: (time, duration) => `${time} of ${duration}`,
  countedValue: (frame, count) => `frame ${frame} of ${count}`,
  elapsed: formatElapsed,
  stepCount: (steps) => `step ${steps}`,
  status: (name) => `${name} status`,
  running: (ran) => (ran ? `running, ${ran}` : 'running'),
  paused: (ran) => (ran ? `paused at ${ran}` : 'paused'),
  stepOnce: 'One step',
  stepOncePlaying: 'One step (pause first)',
  restart: 'Restart',
  speed: 'Speed',
  marks: 'Marks',
  mark: (label, at) => `${label}, ${at}`,
  lanes: 'Lanes',
  laneSpan: (label, from, to) => `${label}, ${from} – ${to}`,
  laneCount: (count) => (count === 1 ? '1 lane' : `${count} lanes`),
  speedValue: (speed) => `${speed}×`,
  mute: 'Mute',
  bar: 'Playback',
  animation: 'Animation',
  playAnimation: 'Play the animation from here',
  pauseAnimation: 'Pause the animation',
  replay: 'Replay the animation',
  loop: 'Loop',
  looping: 'Loops',
  noAnimation: 'No animation in this step',
  animationScrubber: 'Animation scrubber',
  showAnimation: 'Show the animation’s scrubber',
  hideAnimation: 'Hide the animation’s scrubber',
  barPosition: (index, count) => `${index < 1 ? '–' : index} / ${count}`,
  goToStep: (where) => `${where}: go to a step`,
  barPositionSaid: (index, count, title) =>
    index < 1 ? `No step of ${count}` : `Step ${index} of ${count}${title ? `: ${title}` : ''}`,
  loopingValue: (said) => `${said}, looping`,
};
