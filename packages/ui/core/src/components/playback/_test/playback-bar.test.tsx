/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import path from 'node:path';
import { State } from '@molstar/core/reactive';
import { afterEach, describe, expect, it } from 'vitest';
import { flush, flushFrame, render } from '../../../dom/index.js';
import { axeViolations } from '../../../testing/axe.js';
import { generatedCss } from '../../../testing/sheet.js';
import { Icon } from '../../icon/icon.js';
import { ReferenceStory } from '../bar-model.js';
import { PlaybackBar, type PlaybackBarLayout } from '../playback-bar.js';
import { pointer } from '../../../testing/gestures.js';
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

const story = (o: { loopToggle?: boolean; keepClip?: boolean } = {}) => {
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
    expect(m.button('Play the animation from here')).not.toBeNull();
  });

  it('leads with the steps (previous, play, next, where it is), then the clip; presses reach the model', () => {
    // the clip's part kept, so both groups show on the first step (it has none)
    const s = story({ keepClip: true });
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

  it('writes every time through the app’s `format`: the part, the tooltip, the said value', () => {
    const s = story();
    s.goTo(1);
    const format = (t: number) => `${(t * 100).toFixed(0)} ps`;
    const m = mount(() => <PlaybackBar sequence={s.sequence} clip={s.clip} format={format} />);
    expect(m.container.textContent).toContain('0 ps / 200 ps');
    expect(m.scrubber()!.getAttribute('aria-valuetext')).toBe('0 ps of 200 ps');
    const c = mount(() => <PlaybackBar sequence={s.sequence} clip={s.clip} format={format} layout="compact" />);
    expect(c.scrubber()!.getAttribute('data-tip')).toBe('0 ps / 200 ps');
  });

  it('a step without a clip shows nothing of one (the default); kept, the part is disabled with why', () => {
    const plain = story();
    const p = mount(() => <PlaybackBar sequence={plain.sequence} clip={plain.clip} foldable />);
    expect(p.container.querySelector('[aria-label=Animation]')).toBeNull();
    expect(p.scrubber()).toBeNull();
    plain.goTo(1);
    flush();
    expect(p.button('Animation scrubber')).not.toBeNull();
    const s = story({ keepClip: true });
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

  it('disabled with why: each control of the part gives the reason as its tip and description, in the disabled ink', () => {
    const s = story({ keepClip: true, loopToggle: true });
    const m = mount(() => <PlaybackBar sequence={s.sequence} clip={s.clip} />);
    const group = m.container.querySelector<HTMLElement>('[aria-label=Animation]')!;
    const reason = 'No animation in this step';
    const controls = [...group.querySelectorAll<HTMLElement>('button, input')];
    expect(controls.length).toBe(3);
    for (const c of controls) {
      // never its enabled tip ("Overview", the step's title; "Play the animation from here")
      expect(c.getAttribute('data-tip')).toBe(reason);
      expect(c.getAttribute('aria-description')).toBe(reason);
    }
    const buttons = controls.filter((c) => c instanceof HTMLButtonElement);
    // greyed but focusable (`aria-disabled`), a press does nothing
    for (const b of buttons) expect(b.getAttribute('aria-disabled')).toBe('true');
    buttons.at(-1)!.click();
    flush();
    expect(s.clip.playing.value).toBe(false);
    // the disabled ink: the bar's buttons' rule (nested, so read from the source: jsdom applies no nested rule)
    const css = generatedCss(path.resolve(import.meta.dirname, '../_generated/bar.module.css.ts'));
    const bar = css.slice(css.indexOf('.msui-playback-bar-playbackBar {'));
    const ink = bar.slice(bar.indexOf('&[aria-disabled="true"] {'));
    expect(ink.slice(0, ink.indexOf('}'))).toMatch(/color: var\(--msui-text-subtle\);\s*opacity: 0?\.4;/);
    expect(bar).toContain('&:hover:not(:disabled, [aria-disabled="true"])');
    // with an animation: the enabled tips back, no reason
    s.goTo(1);
    flush();
    const play = m.button('Play the animation from here')!;
    expect(play.getAttribute('data-tip')).toBe('Play the animation from here');
    expect(play.hasAttribute('aria-description')).toBe(false);
    expect(play.hasAttribute('aria-disabled')).toBe(false);
    expect(m.scrubber()!.getAttribute('data-tip')).toBe('Opening');
    expect(m.scrubber()!.hasAttribute('aria-description')).toBe(false);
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
    expect(m.container.textContent).toContain('0.5 s / 2.0 s');
    m.button('Play the animation from here')!.click();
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
    expect(m.container.textContent).toContain('0.0 s / 4.0 s');
  });

  it('frames: the scrubber goes over the frames, said as people count', () => {
    const frames = new Stepper({ steps: Array.from({ length: 10 }, (_, i) => ({ title: `Model ${i + 1}` })) });
    const m = mount(() => (
      <PlaybackBar
        sequence={frames}
        frames
        labels={{ frame: 'Model', countedValue: (f: string, n: string) => `model ${f} of ${n}` }}
      />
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

  it('frames: the position is said and shown through the app’s `format`', () => {
    const frames = new Stepper({ steps: Array.from({ length: 10 }, (_, i) => ({ title: `Model ${i + 1}` })) });
    const m = mount(() => (
      <PlaybackBar sequence={frames} frames format={(p, unit) => (unit === 'frames' ? `#${p}` : '')} />
    ));
    const input = m.scrubber()!;
    scrub(input, '2');
    expect(input.getAttribute('aria-valuetext')).toBe('frame #3 of #10');
    expect(input.getAttribute('data-tip')).toBe('frame #3 of #10');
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

  it('a scrub cancelled by Escape seeks back to where it was, and the rest of it seeks nothing', () => {
    const frames = new Stepper({ steps: Array.from({ length: 10 }, (_, i) => ({ title: `Model ${i + 1}` })) });
    frames.goTo(2);
    const m = mount(() => <PlaybackBar sequence={frames} frames />);
    const input = m.scrubber()!;
    input.dispatchEvent(pointer('pointerdown', { x: 0, y: 0 }));
    scrub(input, '6');
    expect(frames.index.value).toBe(6);
    input.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true, cancelable: true }));
    expect(frames.index.value).toBe(2);
    scrub(input, '8');
    input.dispatchEvent(pointer('pointerup', { x: 0, y: 0 }));
    flush();
    expect([frames.index.value, input.value]).toEqual([2, '2']);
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
    expect(input.getAttribute('data-tip')).toBe('0.0 s / 4.0 s, looping');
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

  it('with the titles, the position opens their list in a popover: filtered by title or a number, a pick goes there and closes it', async () => {
    const s = new ReferenceStory({ steps: Array.from({ length: 48 }, (_, i) => ({ title: `Step ${i + 1}` })) });
    stories.push(s);
    s.goTo(2);
    const titles = new State(Array.from({ length: 48 }, (_, i) => `Step ${i + 1}`));
    const m = mount(() => <PlaybackBar sequence={{ ...s.sequence, titles }} label="Story" />);
    const position = m.container.querySelector<HTMLButtonElement>('button[data-position-list]')!;
    expect(position.textContent).toBe('3 / 48');
    // its name holds the words it shows, then what a press does (styles §10, a name holds the visible words)
    expect(position.getAttribute('aria-label')).toBe('3 / 48, Step 3: go to a step');
    expect(await axeViolations(m.container)).toBe('');
    expect(position.getAttribute('aria-expanded')).toBe('false');
    position.click();
    flush();
    expect(position.getAttribute('aria-expanded')).toBe('true');
    const dialog = () => document.querySelector<HTMLElement>('[role=dialog]');
    const rows = () => [...dialog()!.querySelectorAll<HTMLButtonElement>('li button')];
    expect(rows()).toHaveLength(48);
    expect(rows()[2].getAttribute('aria-current')).toBe('step');
    const filter = dialog()!.querySelector<HTMLInputElement>('input')!;
    filter.value = '40';
    filter.dispatchEvent(new Event('input', { bubbles: true }));
    flush();
    expect(rows().map((r) => r.textContent)).toEqual(['40Step 40']);
    rows()[0].click();
    flush();
    expect(s.sequence.index.value).toBe(39);
    expect(dialog()).toBeNull();
    expect(position.textContent).toBe('40 / 48');
    expect(document.activeElement).toBe(position);
  });

  it('folds the clip behind the animation control: the steps and the control, unfolded by a press, told to the host', () => {
    const s = story();
    s.goTo(1);
    const told: boolean[] = [];
    const m = mount(() => <PlaybackBar sequence={s.sequence} clip={s.clip} foldable onExpand={(e) => told.push(e)} />);
    expect(m.bar()!.querySelector('[data-grow]')).toBeNull();
    expect(m.scrubber()).toBeNull();
    const control = m.button('Animation scrubber')!;
    expect(control.getAttribute('aria-expanded')).toBe('false');
    control.click();
    flush();
    expect(told).toEqual([true]);
    expect(control.getAttribute('aria-expanded')).toBe('true');
    expect(control.getAttribute('data-tip')).toBe('Hide the animation’s scrubber');
    expect(m.scrubber()).not.toBeNull();
    // the part opens as a disclosure does (sideways), named the same in both states
    expect(document.getElementById(control.getAttribute('aria-controls')!)?.getAttribute('data-reveal')).toBe('side');
    expect(control.getAttribute('aria-label')).toBe('Animation scrubber');
    expect(document.getElementById(control.getAttribute('aria-controls')!)?.contains(m.scrubber()!)).toBe(true);
    // folded while it plays: its progress under the control
    control.click();
    flush();
    s.playClip();
    flush();
    expect(m.container.querySelector('[data-playing]')).not.toBeNull();
  });

  it('two quick presses fold back, ahead of a host whose state follows later', () => {
    const s = story();
    s.goTo(1);
    const host = new State(false);
    const told: boolean[] = [];
    // a read-only source the host updates later (a command): the presses do not wait for it
    const m = mount(() => (
      <PlaybackBar
        sequence={s.sequence}
        clip={s.clip}
        foldable
        expanded={host.asReadonly}
        onExpand={(e) => told.push(e)}
      />
    ));
    const control = m.button('Animation scrubber')!;
    control.click();
    control.click();
    flush();
    expect(told).toEqual([true, false]);
    expect(control.getAttribute('aria-expanded')).toBe('false');
    host.set(true);
    flush();
    expect(control.getAttribute('aria-expanded')).toBe('true');
  });

  it("the fold follows the host's state; one step has nothing beside it: the part shows, no control", () => {
    const s = story();
    s.goTo(1);
    const expanded = new State(true);
    const m = mount(() => <PlaybackBar sequence={s.sequence} clip={s.clip} foldable expanded={expanded} />);
    expect(m.scrubber()).not.toBeNull();
    m.button('Animation scrubber')!.click();
    flush();
    expect(expanded.value).toBe(false);
    expect(m.scrubber()).toBeNull();
    const one = new ReferenceStory({ steps: [{ title: 'Only', clip: 1, autoplay: false }] });
    stories.push(one);
    const o = mount(() => <PlaybackBar sequence={one.sequence} clip={one.clip} foldable />);
    expect(o.button('Animation scrubber')).toBeNull();
    expect(o.scrubber()).not.toBeNull();
  });

  it("the animation's button: ▶ whenever a press starts it or goes on, the turned arrow only at its end", () => {
    const s = story();
    s.goTo(1);
    const m = mount(() => <PlaybackBar sequence={s.sequence} clip={s.clip} variant="inline" />);
    expect(m.bar()!.getAttribute('data-variant')).toBe('inline');
    const icon = (b: HTMLButtonElement) => b.querySelector('svg')?.outerHTML;
    const play = icon(m.button('Play')!);
    const button = m.button('Play the animation from here')!;
    // beside the story's ▶ its own is in a circle: two plays, one sign, told apart
    const circled = Icon({ name: 'circle-play' }).outerHTML;
    expect(icon(button)).toBe(circled);
    s.clip.seek(s.clip.duration.value);
    flush();
    expect(button.getAttribute('aria-label')).toBe('Replay the animation');
    const replay = icon(button);
    expect(replay).toBe(Icon({ name: 'rotate-ccw' }).outerHTML);
    s.clip.seek(0);
    flush();
    expect(icon(button)).toBe(circled);
    // alone in its bar (one step, a narration): the plain one
    const one = new ReferenceStory({ steps: [{ title: 'Only', clip: 1, autoplay: false }] });
    stories.push(one);
    const o = mount(() => <PlaybackBar sequence={one.sequence} clip={one.clip} />);
    expect(icon(o.button('Play the animation from here')!)).toBe(play);
  });

  it('goes round by default; `wrap={false}` ends it: Previous off at the first step, Next at the last, with why', () => {
    const s = story();
    const round = mount(() => <PlaybackBar sequence={s.sequence} label="Round" />);
    expect(round.button('Previous')!.hasAttribute('aria-disabled')).toBe(false);
    const m = mount(() => <PlaybackBar sequence={s.sequence} wrap={false} />);
    const previous = m.button('Previous')!;
    const next = m.button('Next')!;
    expect(previous.getAttribute('aria-disabled')).toBe('true');
    expect(previous.getAttribute('aria-description')).toBe('This is the first step');
    previous.click();
    expect(s.sequence.index.value).toBe(0);
    next.click();
    next.click();
    flush();
    expect(s.sequence.index.value).toBe(2);
    expect(previous.hasAttribute('aria-disabled')).toBe(false);
    expect(next.getAttribute('aria-description')).toBe('This is the last step');
    next.click();
    expect(s.sequence.index.value).toBe(2);
  });

  it('with the titles, Previous and Next say the step they go to; plain at an end they stop at', () => {
    const s = story();
    const titles = new State(['Whole', 'Detail', '']);
    const arrows = (m: { container: HTMLElement }) =>
      [...m.container.querySelectorAll<HTMLElement>('button[aria-label]')]
        .map((b) => b.getAttribute('aria-label')!)
        .filter((l) => /^(Previous|Next)/.test(l));
    const ends = mount(() => <PlaybackBar sequence={{ ...s.sequence, titles }} wrap={false} />);
    const round = mount(() => <PlaybackBar sequence={{ ...s.sequence, titles }} label="Round" />);
    expect(arrows(ends)).toEqual(['Previous', 'Next: Detail']);
    // (the last step has no title)
    expect(arrows(round)).toEqual(['Previous', 'Next: Detail']);
    s.goTo(2);
    flush();
    expect(arrows(ends)).toEqual(['Previous: Detail', 'Next']);
    expect(arrows(round)).toEqual(['Previous: Detail', 'Next: Whole']);
  });

  it('is axe clean: full and compact, a clip, a disabled clip part, a loop toggle, frames, folded and unfolded', async () => {
    const f = story();
    f.goTo(1);
    const a = story({ keepClip: true });
    const b = story({ loopToggle: true });
    b.goTo(2);
    const frames = new Stepper({ steps: Array.from({ length: 4 }, (_, i) => ({ title: `Model ${i + 1}` })) });
    const m = mount(() => (
      <div>
        <PlaybackBar sequence={a.sequence} clip={a.clip} />
        <PlaybackBar sequence={b.sequence} clip={b.clip} layout="compact" label="Story" />
        <PlaybackBar sequence={frames} frames label="Trajectory" />
        <PlaybackBar sequence={f.sequence} clip={f.clip} foldable label="Folded" />
        <PlaybackBar sequence={f.sequence} clip={f.clip} foldable expanded label="Unfolded" variant="inline" />
      </div>
    ));
    expect(await axeViolations(m.container)).toBe('');
  });
});
