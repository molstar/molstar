/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { State } from '@molstar/core/reactive';
import { afterEach, describe, expect, it } from 'vitest';
import { flush, flushFrame, render } from '../../../dom/index.js';
import { axeViolations } from '../../../testing/axe.js';
import { ReferenceStory } from '../bar-model.js';
import { PlaybackBar, type PlaybackBarLayout } from '../playback.js';
import { Stepper } from '../stepper-model.js';

// The playback bar over its models (playback §4): when it shows, its groups in order, what a press or a scrub does, the
// clip's button by state, the loop as a mark or a toggle, the layouts; axe over them.

let disposers: (() => void)[] = [];
let stories: ReferenceStory[] = [];
afterEach(() => {
  for (const d of disposers) d();
  for (const s of stories) s.dispose();
  disposers = [];
  stories = [];
  document.body.innerHTML = '';
});

function mount(content: () => Node) {
  const container = document.createElement('div');
  document.body.append(container);
  disposers.push(render(content, container));
  const button = (name: string) => container.querySelector<HTMLButtonElement>(`button[aria-label="${name}"]`);
  const bar = () => container.querySelector('section');
  const scrubber = () => container.querySelector<HTMLInputElement>('input[type=range]');
  return { container, button, bar, scrubber };
}

const story = (o: { loopToggle?: boolean } = {}) => {
  const s = new ReferenceStory({
    steps: [
      { title: 'Overview' },
      { title: 'Opening', clip: 2, autoplay: false },
      { title: 'Spin', clip: 4, loop: true, autoplay: false },
    ],
    ...o,
  });
  stories.push(s);
  return s;
};

const scrub = (input: HTMLInputElement, value: string) => {
  input.value = value;
  input.dispatchEvent(new Event('input', { bubbles: true }));
  flushFrame();
  flush();
};

describe('the playback bar', () => {
  it('is not there with one step and no clip; with a clip, only the clip part', () => {
    const one = mount(() => <PlaybackBar sequence={new Stepper({ steps: [{ title: 'Only' }] })} />);
    expect(one.bar()).toBeNull();
    const s = new ReferenceStory({ steps: [{ title: 'Only', clip: 1, autoplay: false }] });
    stories.push(s);
    const m = mount(() => <PlaybackBar sequence={s.sequence} clip={s.clip} />);
    expect(m.bar()?.getAttribute('aria-label')).toBe('Playback');
    expect(m.button('Previous')).toBeNull();
    expect(m.button('Play the animation')).not.toBeNull();
  });

  it('leads with the steps (previous, play, next, where it is), then the clip; presses reach the model', () => {
    const s = story();
    const m = mount(() => <PlaybackBar sequence={s.sequence} clip={s.clip} />);
    const groups = [...m.container.querySelectorAll('[role=group]')].map((g) => g.getAttribute('aria-label'));
    expect(groups).toEqual(['Steps', 'Animation']);
    expect(m.container.textContent).toContain('1 / 3');
    m.button('Next')!.click();
    flush();
    expect(s.sequence.index.value).toBe(1);
    expect(m.container.textContent).toContain('2 / 3');
    m.button('Previous')!.click();
    m.button('Previous')!.click();
    expect(s.sequence.index.value).toBe(2);
    m.button('Play')!.click();
    flush();
    expect(s.sequence.playing.value).toBe(true);
    expect(m.button('Pause')).not.toBeNull();
    m.button('Pause')!.click();
    expect(s.sequence.playing.value).toBe(false);
  });

  it('a step without a clip keeps the clip part, disabled with why, while another step has one', () => {
    const s = story();
    const m = mount(() => <PlaybackBar sequence={s.sequence} clip={s.clip} />);
    const group = m.container.querySelector('[aria-label=Animation]')!;
    expect(group.getAttribute('aria-disabled')).toBe('true');
    expect(group.getAttribute('data-tip')).toBe('No animation in this step');
    expect(m.scrubber()!.disabled).toBe(true);
    s.goTo(1);
    flush();
    expect(group.hasAttribute('aria-disabled')).toBe(false);
    expect(m.scrubber()!.disabled).toBe(false);
  });

  it('scrubs the clip once a frame, says the time; the button plays, pauses and replays', () => {
    const s = story();
    s.goTo(1);
    const m = mount(() => <PlaybackBar sequence={s.sequence} clip={s.clip} />);
    const input = m.scrubber()!;
    expect(input.getAttribute('aria-label')).toBe('Time');
    expect(input.max).toBe('2');
    scrub(input, '0.5');
    expect(s.clip.time.value).toBe(0.5);
    expect(input.getAttribute('aria-valuetext')).toBe('0.5 s of 2.0 s');
    expect(m.container.textContent).toContain('0.5 / 2.0 s');
    m.button('Play the animation')!.click();
    flush();
    expect(s.clip.playing.value).toBe(true);
    m.button('Pause the animation')!.click();
    flush();
    scrub(input, '2');
    expect(m.button('Replay the animation')).not.toBeNull();
    m.button('Replay the animation')!.click();
    expect(s.clip.time.value).toBe(0);
    expect(s.clip.playing.value).toBe(true);
  });

  it('the loop: a mark while it loops (the story read only), a toggle when the model offers one', () => {
    const s = story();
    const m = mount(() => <PlaybackBar sequence={s.sequence} clip={s.clip} />);
    expect(m.container.querySelector('[role=img][aria-label=Loops]')).toBeNull();
    s.goTo(2);
    flush();
    expect(m.container.querySelector('[role=img][aria-label=Loops]')).not.toBeNull();
    expect(m.button('Loop')).toBeNull();
    const t = story({ loopToggle: true });
    t.goTo(1);
    const n = mount(() => <PlaybackBar sequence={t.sequence} clip={t.clip} />);
    const loop = n.button('Loop')!;
    expect(loop.getAttribute('aria-pressed')).toBe('false');
    loop.click();
    flush();
    expect(t.clip.loop.value).toBe(true);
    expect(loop.getAttribute('aria-pressed')).toBe('true');
  });

  it('compact: no time and no loop mark (the scrubber says them); the layout follows a state', () => {
    const s = story();
    s.goTo(2);
    const layout = new State<PlaybackBarLayout>('compact');
    const m = mount(() => <PlaybackBar sequence={s.sequence} clip={s.clip} layout={layout} />);
    expect(m.bar()!.getAttribute('data-layout')).toBe('compact');
    expect(m.container.textContent).not.toContain('/ 4.0 s');
    expect(m.container.querySelector('[aria-label=Loops]')).toBeNull();
    layout.set('full');
    flush();
    expect(m.container.textContent).toContain('0.0 / 4.0 s');
  });

  it('frames: the scrubber goes over the frames, said as people count', () => {
    const frames = new Stepper({ steps: Array.from({ length: 10 }, (_, i) => ({ title: `Model ${i + 1}` })) });
    const m = mount(() => (
      <PlaybackBar sequence={frames} frames labels={{ frame: 'Model', countedValue: (f, n) => `model ${f} of ${n}` }} />
    ));
    const input = m.scrubber()!;
    expect(input.getAttribute('aria-label')).toBe('Model');
    expect(input.max).toBe('9');
    scrub(input, '6');
    expect(frames.index.value).toBe(6);
    expect(input.getAttribute('aria-valuetext')).toBe('model 7 of 10');
    m.button('Next frame')!.click();
    expect(frames.index.value).toBe(7);
  });

  it('frames: a drag stops what plays (the person took over)', () => {
    const frames = new Stepper({ steps: Array.from({ length: 10 }, (_, i) => ({ title: `Model ${i + 1}` })) });
    const m = mount(() => <PlaybackBar sequence={frames} frames />);
    frames.play();
    expect(frames.playing.value).toBe(true);
    scrub(m.scrubber()!, '4');
    expect(frames.index.value).toBe(4);
    expect(frames.playing.value).toBe(false);
    frames.dispose();
  });

  it('the scrubber tells the step (full), the time and the loop (compact); its value says it loops', () => {
    const s = story();
    s.goTo(2);
    const layout = new State<PlaybackBarLayout>('full');
    const m = mount(() => <PlaybackBar sequence={s.sequence} clip={s.clip} layout={layout} />);
    const input = m.scrubber()!;
    expect(input.getAttribute('data-tip')).toBe('Spin');
    expect(input.getAttribute('aria-valuetext')).toBe('0.0 s of 4.0 s, looping');
    layout.set('compact');
    flush();
    expect(input.getAttribute('data-tip')).toBe('0.0 / 4.0 s, looping');
  });

  it('the position is focusable (its tip the title) and a polite live region saying the step and its title', () => {
    const s = story();
    const m = mount(() => <PlaybackBar sequence={s.sequence} clip={s.clip} />);
    const position = m.container.querySelector<HTMLElement>('[role=status]')!;
    expect(position.tabIndex).toBe(0);
    expect(position.getAttribute('data-tip')).toBe('Overview');
    expect(position.textContent).toContain('Step 1 of 3: Overview');
    m.button('Next')!.click();
    flush();
    expect(position.textContent).toContain('Step 2 of 3: Opening');
  });

  it('is axe clean: full and compact, a clip, a disabled clip part, a loop toggle, frames', async () => {
    const a = story();
    const b = story({ loopToggle: true });
    b.goTo(2);
    const frames = new Stepper({ steps: Array.from({ length: 4 }, (_, i) => ({ title: `Model ${i + 1}` })) });
    const m = mount(() => (
      <div>
        <PlaybackBar sequence={a.sequence} clip={a.clip} />
        <PlaybackBar sequence={b.sequence} clip={b.clip} layout="compact" label="Story" />
        <PlaybackBar sequence={frames} frames label="Trajectory" />
      </div>
    ));
    expect(await axeViolations(m.container)).toBe('');
  });
});
