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
import { PlaybackDeck } from '../playback-deck.js';
import { MuteButton } from '../playback-parts.js';
import { StepCard } from '../step-card.js';
import { StepperRow } from '../stepper.js';
import { TimelineRow } from '../timeline-row.js';
import { Stepper } from '../stepper-model.js';
import { Durationless, Timeline, type TimelineModel } from '../timeline-model.js';

// The playback rows over their models (playback §3): which rows show, what they say, what a press or a scrub does to the
// model; the deck and the card; axe over them.

const tick = () => new Promise((r) => setTimeout(r, 0));
const steps = (n: number) =>
  Array.from({ length: n }, (_, i) => ({ title: `Step ${i + 1}`, description: `# Step ${i + 1}\n\nText ${i + 1}` }));

let disposers: (() => void)[] = [];
afterEach(() => {
  for (const d of disposers) d();
  disposers = [];
  document.body.innerHTML = '';
});

function mount(content: () => Node) {
  const container = document.createElement('div');
  document.body.append(container);
  disposers.push(render(content, container));
  const rows = () => [...container.querySelectorAll('[data-row]')];
  const button = (name: string) =>
    container.querySelector<HTMLButtonElement>(`button[data-tip="${name}"], button[aria-label="${name}"]`);
  return { container, rows, button };
}

describe('the playback deck', () => {
  it('has a stepper row from two steps on, a timed row while it has a length, a durationless row always', () => {
    const stepper = new Stepper({ steps: steps(1) });
    const timed = new Timeline({ duration: 0 });
    const m = mount(() => (
      <PlaybackDeck>
        <StepperRow model={stepper} />
        <TimelineRow model={timed} />
      </PlaybackDeck>
    ));
    expect(m.rows()).toHaveLength(0);
    stepper.setSteps(steps(3));
    timed.setLength(2);
    flush();
    expect(m.rows()).toHaveLength(2);
    expect(m.container.querySelector('section')?.getAttribute('aria-label')).toBe('Playback');
    const d = mount(() => <TimelineRow model={new Durationless()} />);
    expect(d.rows()).toHaveLength(1);
  });
});

describe('the stepper row', () => {
  it('shows dots up to seven: each goes to its step, the current one marked', () => {
    const s = new Stepper({ steps: steps(3) });
    const m = mount(() => <StepperRow model={s} />);
    const dots = [...m.container.querySelectorAll<HTMLButtonElement>('[role=group] [role=group] button')];
    expect(dots.map((d) => d.getAttribute('aria-label'))).toEqual(['Step 1', 'Step 2', 'Step 3']);
    expect(dots[0].getAttribute('aria-current')).toBe('step');
    dots[2].click();
    expect(s.index.value).toBe(2);
    expect(dots[2].getAttribute('aria-current')).toBe('step');
    expect(dots[0].hasAttribute('aria-current')).toBe(false);
    m.button('Previous')!.click();
    expect(s.index.value).toBe(1);
    m.button('Next')!.click();
    m.button('Next')!.click();
    expect(s.index.value).toBe(0);
    m.button('Play')!.click();
    expect(s.playing.value).toBe(true);
    expect(m.button('Pause')).not.toBeNull();
    s.dispose();
  });

  it('past seven, "i / N" opens a filterable list; a pick goes there and closes it, Esc closes it', async () => {
    const s = new Stepper({ steps: steps(20) });
    const m = mount(() => <StepperRow model={s} />);
    const position = m.container.querySelector<HTMLButtonElement>('button[aria-expanded]')!;
    expect(position.textContent).toBe('1 / 20');
    // its name holds the words it shows, then the step (styles §10, a name holds the visible words)
    expect(position.getAttribute('aria-label')).toBe('1 / 20, Steps: Step 1');
    expect(await axeViolations(m.container)).toBe('');
    position.click();
    await tick();
    const filter = m.container.querySelector<HTMLInputElement>('input[aria-label="Filter steps"]')!;
    expect(document.activeElement).toBe(filter);
    filter.value = 'step 1';
    filter.dispatchEvent(new Event('input', { bubbles: true }));
    flush();
    const items = () => [...m.container.querySelectorAll<HTMLButtonElement>('ul button')];
    // Step 1 and Step 10…19.
    expect(items()).toHaveLength(11);
    items()[3].click();
    expect(s.index.value).toBe(11);
    expect(position.textContent).toBe('12 / 20');
    expect(position.getAttribute('aria-expanded')).toBe('false');
    expect(document.activeElement).toBe(position);
    position.click();
    await tick();
    const e = new KeyboardEvent('keydown', { key: 'Escape', bubbles: true, cancelable: true });
    m.container.querySelector('ul button')!.dispatchEvent(e);
    flush();
    expect(e.defaultPrevented).toBe(true);
    expect(m.container.querySelector('ul')).toBeNull();
  });

  it('the list: ↓ and ↑ in its filter go to the current step, one Tab stop there, the arrows from it', async () => {
    const s = new Stepper({ steps: steps(32) });
    s.goTo(19);
    const m = mount(() => <StepperRow model={s} />);
    m.container.querySelector<HTMLButtonElement>('button[aria-expanded]')!.click();
    await tick();
    flush();
    const filter = m.container.querySelector<HTMLInputElement>('input[aria-label="Filter steps"]')!;
    const items = () => [...m.container.querySelectorAll<HTMLButtonElement>('ul button')];
    const key = (k: string, init: KeyboardEventInit = {}) => {
      const e = new KeyboardEvent('keydown', { key: k, bubbles: true, cancelable: true, ...init });
      document.activeElement!.dispatchEvent(e);
      flush();
      return e;
    };
    expect(document.activeElement).toBe(filter);
    // Tab from the filter lands on the current step: the rows' one stop
    expect(items().filter((b) => b.tabIndex === 0)).toEqual([items()[19]]);
    expect(key('ArrowDown').defaultPrevented).toBe(true);
    expect(document.activeElement).toBe(items()[19]);
    key('ArrowDown');
    expect(document.activeElement).toBe(items()[20]);
    key('Home');
    expect(document.activeElement).toBe(items()[0]);
    // ↑ on the first row goes back to the filter; ↑ there goes to the current step too
    key('ArrowUp');
    expect(document.activeElement).toBe(filter);
    key('ArrowUp');
    expect(document.activeElement).toBe(items()[19]);
    // filtered, the current step hidden: ↓ goes to the first match, ↑ to the last
    filter.focus();
    filter.value = 'step 1';
    filter.dispatchEvent(new Event('input', { bubbles: true }));
    flush();
    key('ArrowDown');
    expect(document.activeElement?.textContent).toBe('1Step 1');
    filter.focus();
    key('ArrowUp');
    expect(document.activeElement?.textContent).toBe('19Step 19');
    // Shift+↓ is the field's own (its text selection)
    filter.focus();
    expect(key('ArrowDown', { shiftKey: true }).defaultPrevented).toBe(false);
    expect(document.activeElement).toBe(filter);
    // an IME's keys are the composition's
    expect(key('ArrowDown', { isComposing: true }).defaultPrevented).toBe(false);
    expect(key('Process').defaultPrevented).toBe(false);
    expect(document.activeElement).toBe(filter);
    s.dispose();
  });

  it('ends with its actions: a mute', () => {
    const muted = new State(false);
    const m = mount(() => (
      <StepperRow
        model={new Stepper({ steps: steps(2) })}
        actions={() => <MuteButton muted={muted} onClick={() => muted.set(!muted.value)} />}
      />
    ));
    const mute = m.button('Mute')!;
    mute.click();
    flush();
    expect(mute.getAttribute('aria-pressed')).toBe('true');
  });
});

describe('the step card', () => {
  it('drops its title when the first heading repeats it, and keeps the heading', () => {
    const s = new Stepper({ steps: steps(2) });
    const m = mount(() => <StepCard model={s} />);
    expect(m.container.querySelector('section')?.getAttribute('aria-label')).toBe('Steps');
    expect(m.container.querySelector('h1, h2, h3, h4, h5, h6, [role=heading]')?.textContent).toBe('Step 1');
    expect(m.container.textContent?.match(/Step 1/g)).toHaveLength(1);
    expect(m.container.textContent).toContain('Text 1');
    s.next();
    flush();
    expect(m.container.textContent).toContain('Text 2');
  });

  it('is not there without steps; a single step has no controls', () => {
    const s = new Stepper();
    const m = mount(() => <StepCard model={s} />);
    expect(m.container.querySelector('section')).toBeNull();
    s.setSteps(steps(1));
    flush();
    expect(m.container.querySelector('section')).not.toBeNull();
    expect(m.button('Next')).toBeNull();
  });
});

describe("the step card's text size", () => {
  it('the UI’s by default; `md` reads its description at 14/20, markdown or plain text', () => {
    const plain = (m: ReturnType<typeof mount>) => m.container.querySelector<HTMLElement>('p[data-size]');
    const md = (m: ReturnType<typeof mount>) => m.container.querySelector<HTMLElement>('[data-size]');
    const small = mount(() => <StepCard model={new Stepper({ steps: steps(2) })} />);
    expect(md(small)?.dataset.size).toBe('sm');
    const reading = mount(() => <StepCard model={new Stepper({ steps: steps(2) })} textSize="md" />);
    expect(md(reading)?.dataset.size).toBe('md');
    expect(md(reading)?.textContent).toContain('Text 1');
    const text = mount(() => <StepCard model={new Stepper({ steps: steps(2), plainText: true })} textSize="md" />);
    expect(plain(text)?.dataset.size).toBe('md');
    expect(plain(text)?.textContent).toContain('Text 1');
  });
});

describe("the step card's slots (playback §4)", () => {
  it('a step row in place of its controls, a footer under the description, the title left to the frame', () => {
    const s = new Stepper({ steps: steps(3) });
    const m = mount(() => (
      <StepCard
        model={s}
        title={false}
        step={() => <span data-mine="bar">bar</span>}
        footer={() => <span data-mine="audio">audio</span>}
      />
    ));
    const section = m.container.querySelector('section')!;
    expect(section.querySelector('[data-step-row] [data-mine="bar"]')).not.toBeNull();
    expect(section.querySelector('[data-step-footer] [data-mine="audio"]')).not.toBeNull();
    // the host's row replaces the card's controls
    expect(m.button('Next')).toBeNull();
    expect(section.lastElementChild?.hasAttribute('data-step-footer')).toBe(true);
    // no title of its own: the heading of the description is the only "Step 1"
    expect(m.container.textContent?.match(/Step 1/g)).toHaveLength(1);
  });

  it('with its title, the step row is under it; a heading that repeats it still drops it', () => {
    const s = new Stepper({ steps: [{ title: 'Cluster', description: 'About it.' }, ...steps(1)] });
    const m = mount(() => <StepCard model={s} step={() => <span data-mine="bar" />} />);
    const section = m.container.querySelector('section')!;
    expect(section.firstElementChild?.textContent).toBe('Cluster');
    expect(section.children[1].hasAttribute('data-step-row')).toBe(true);
    s.next();
    flush();
    expect(section.firstElementChild?.textContent).toBe('');
  });
});

describe('the timeline row', () => {
  it('timed: scrubs once a frame, says the time, plays', () => {
    const t = new Timeline({ duration: 4, fps: 10 });
    const m = mount(() => <TimelineRow model={t} />);
    const scrubber = m.container.querySelector<HTMLInputElement>('input[type=range]')!;
    expect(scrubber.getAttribute('aria-label')).toBe('Time');
    expect(scrubber.max).toBe('4');
    scrubber.value = '1.2';
    scrubber.dispatchEvent(new Event('input', { bubbles: true }));
    scrubber.value = '1.5';
    scrubber.dispatchEvent(new Event('input', { bubbles: true }));
    // Offered, not sought, until the frame.
    expect(t.time!.value).toBe(0);
    flushFrame();
    flush();
    expect(t.time!.value).toBe(1.5);
    expect(scrubber.getAttribute('aria-valuetext')).toBe('1.5 s of 4.0 s');
    expect(m.container.textContent).toContain('1.5 s / 4.0 s');
    // Back to a value it sought before, after the model moved: sought again.
    t.seek(3);
    scrubber.value = '1.5';
    scrubber.dispatchEvent(new Event('input', { bubbles: true }));
    flushFrame();
    expect(t.time!.value).toBe(1.5);
    m.button('Play')!.click();
    expect(t.playing.value).toBe(true);
    t.dispose();
  });

  it('counted: frames as people count, previous and next wrap when periodic', () => {
    const t = new Timeline({ count: 10 });
    const labels = {
      frame: 'Model',
      previousFrame: 'Previous model',
      nextFrame: 'Next model',
      countedValue: (i: string, n: string) => `model ${i} of ${n}`,
    };
    const m = mount(() => <TimelineRow model={t} labels={labels} />);
    const scrubber = m.container.querySelector<HTMLInputElement>('input[type=range]')!;
    expect(scrubber.getAttribute('aria-label')).toBe('Model');
    expect(scrubber.max).toBe('9');
    expect(scrubber.getAttribute('aria-valuetext')).toBe('model 1 of 10');
    m.button('Previous model')!.click();
    flush();
    expect(t.index!.value).toBe(9);
    expect(scrubber.getAttribute('aria-valuetext')).toBe('model 10 of 10');
    m.button('Next model')!.click();
    expect(t.index!.value).toBe(0);
  });

  it('durationless: no scrubber; play, the status said, a step while paused, restart, speed', () => {
    const d = new Durationless({ speeds: [1, 2] });
    const m = mount(() => <TimelineRow model={d} />);
    expect(m.container.querySelector('input[type=range]')).toBeNull();
    const status = m.container.querySelector('[role=progressbar]')!;
    expect(status.getAttribute('aria-valuetext')).toBe('paused at 0 s, step 0');
    m.button('One step')!.click();
    flush();
    expect(status.getAttribute('aria-valuetext')).toBe('paused at 0 s, step 1');
    m.button('Play')!.click();
    flush();
    expect(status.getAttribute('aria-valuetext')).toBe('running, 0 s, step 1');
    expect(m.container.querySelector<HTMLButtonElement>('button[data-tip="One step (pause first)"]')!.disabled).toBe(
      true,
    );
    m.button('Restart')!.click();
    flush();
    expect(status.textContent).toBe('0 s · step 0');
    expect(m.container.querySelector('[aria-label="Speed"]')).not.toBeNull();
    d.setSpeed(2);
    flush();
    expect(m.container.querySelector('[aria-label="Speed"]')?.textContent).toContain('2×');
    d.dispose();
  });

  it('shows only what the model has', () => {
    const playing = new State(true);
    const m: TimelineModel = { playing, togglePlay: () => playing.set(!playing.value) };
    const v = mount(() => <TimelineRow model={m} label="Spin" />);
    expect(v.container.querySelector('[role=group]')?.getAttribute('aria-label')).toBe('Spin');
    expect(v.container.querySelector('[role=progressbar]')?.getAttribute('aria-valuetext')).toBe('running');
    expect(v.button('Restart')).toBeNull();
    expect(v.container.querySelector('[aria-label="Speed"]')).toBeNull();
  });
  it('puts the host’s actions at the row’s end, after play and the speed, for every kind', () => {
    const counted = new Timeline({ count: 10 });
    const a = mount(() => <TimelineRow model={counted} actions={() => <button type="button" aria-label="Mode" />} />);
    const buttons = [...a.container.querySelectorAll('[role=group] > button, [role=group] > * button')];
    expect(buttons.at(-1)?.getAttribute('aria-label')).toBe('Mode');
    expect(buttons.findIndex((b) => b.getAttribute('aria-label') === 'Mode')).toBeGreaterThan(
      buttons.findIndex((b) => b.getAttribute('title') === 'Play'),
    );
    const d = mount(() => (
      <TimelineRow model={new Durationless()} actions={() => <button type="button" aria-label="Mode" />} />
    ));
    expect([...d.container.querySelectorAll('[role=group] button')].at(-1)?.getAttribute('aria-label')).toBe('Mode');
    counted.dispose();
  });
});

describe('the rows’ names and words', () => {
  it('names a row by its label, a state or a string, its status after it (never an object’s name)', () => {
    const name = new State('Spin');
    const v = mount(() => <TimelineRow model={new Durationless()} label={name} />);
    const status = v.container.querySelector('[role=progressbar]')!;
    expect(status.getAttribute('aria-label')).toBe('Spin status');
    name.set('Rock');
    flush();
    expect(status.getAttribute('aria-label')).toBe('Rock status');
    expect(v.container.querySelector('[role=group]')?.getAttribute('aria-label')).toBe('Rock');
    const s = mount(() => <StepperRow model={new Stepper({ steps: steps(3) })} label="Scenes" />);
    expect(s.container.querySelector('[role=group]')?.getAttribute('aria-label')).toBe('Scenes');
  });

  it('says every word through its labels, the screen reader’s value text too', () => {
    const labels = {
      deck: 'Wiedergabe',
      previous: 'Zurück',
      next: 'Weiter',
      play: 'Abspielen',
      pause: 'Anhalten',
      mute: 'Stumm',
      time: 'Zeit',
      timedValue: (t: string, d: string) => `${t} von ${d}`,
      durationless: 'Lauf',
      status: (n: string) => `${n}: Zustand`,
      paused: (ran: string) => `angehalten bei ${ran}`,
      stepCount: (n: number) => `Schritt ${n}`,
      stepOnce: 'Ein Schritt',
      restart: 'Neu',
      speed: 'Tempo',
    };
    const muted = new State(false);
    const m = mount(() => (
      <PlaybackDeck labels={labels}>
        <StepperRow
          model={new Stepper({ steps: steps(3) })}
          labels={labels}
          actions={() => <MuteButton muted={muted} onClick={() => {}} labels={labels} />}
        />
        <TimelineRow model={new Timeline({ duration: 4 })} labels={labels} />
        <TimelineRow model={new Durationless({ elapsed: false, speeds: [1, 2] })} labels={labels} />
      </PlaybackDeck>
    ));
    expect(m.container.querySelector('section')?.getAttribute('aria-label')).toBe('Wiedergabe');
    for (const name of ['Zurück', 'Weiter', 'Abspielen', 'Stumm', 'Ein Schritt', 'Neu'])
      expect(m.button(name), name).not.toBeNull();
    const scrubber = m.container.querySelector<HTMLInputElement>('input[type=range]')!;
    expect([scrubber.getAttribute('aria-label'), scrubber.getAttribute('aria-valuetext')]).toEqual([
      'Zeit',
      '0.0 s von 4.0 s',
    ]);
    const status = m.container.querySelector('[role=progressbar]')!;
    expect([status.getAttribute('aria-label'), status.getAttribute('aria-valuetext')]).toEqual([
      'Lauf: Zustand',
      'angehalten bei Schritt 0',
    ]);
    expect(m.container.querySelector('[aria-label="Tempo"]')).not.toBeNull();
  });
});

describe('playback is accessible (axe)', () => {
  it('a deck of every kind, a card, an open list', async () => {
    const many = new Stepper({ steps: steps(20) });
    const m = mount(() => (
      <div>
        <PlaybackDeck>
          <StepperRow model={new Stepper({ steps: steps(3) })} />
          <StepperRow model={many} label="Scenes" />
          <TimelineRow model={new Timeline({ duration: 3, speeds: [1, 2] })} />
          <TimelineRow model={new Timeline({ count: 12 })} />
          <TimelineRow model={new Durationless({ speeds: [1, 2] })} label="Simulation" />
        </PlaybackDeck>
        <StepCard model={new Stepper({ steps: steps(4) })} />
      </div>
    ));
    m.container.querySelector<HTMLButtonElement>('button[aria-expanded]')!.click();
    await tick();
    expect(await axeViolations(m.container)).toBe('');
  });
});
