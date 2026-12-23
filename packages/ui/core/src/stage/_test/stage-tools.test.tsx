/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { State } from '@molstar/core/reactive';
import { afterEach, beforeAll, beforeEach, describe, expect, it, vi } from 'vitest';
import { dismissable } from '../../components/popover/dismiss.js';
import { flush, render } from '../../dom/index.js';
import { stubPointerCapture } from '../../testing/gestures.js';
import { Stage } from '../stage.js';
import { StageModel } from '../stage-model.js';
import {
  type StageClaim,
  type StageMove,
  type StagePress,
  type StagePressTool,
  type StageToolsOptions,
  stageTools,
} from '../stage-tools.js';

// The tools' contract (stage §3.4): who has a press, and what each side hears of it. That a claimed press turns no
// camera, by mouse and touch, is `stage-tools.browser.ts`'s.

beforeAll(stubPointerCapture);
beforeEach(() => {
  vi.stubGlobal('matchMedia', () => ({ matches: false }));
  vi.useFakeTimers({ toFake: ['setTimeout', 'clearTimeout'] });
});
let disposers: (() => void)[] = [];
afterEach(() => {
  for (const d of disposers) d();
  disposers = [];
  vi.useRealTimers();
  document.body.innerHTML = '';
});

const Heard = ['pointerdown', 'pointermove', 'pointerup', 'mousedown', 'mouseup', 'touchstart', 'touchmove', 'click'];

/** A stage whose canvas says what it hears, and whose tool says what it is told. */
function mount(extra: Partial<StagePressTool<string>> = {}, options: Partial<StageToolsOptions<string>> = {}) {
  const heard: string[] = [];
  const told: string[] = [];
  const presses: StagePress<string>[] = [];
  const claim: StageClaim = {
    move: (p) => told.push(`move ${p.x},${p.y}${p.shift ? ' shift' : ''}`),
    up: (p, click) => told.push(`up ${p.x},${p.y}${click ? ' click' : ''}`),
    cancel: () => told.push('cancel'),
  };
  const draw: StagePressTool<string> = {
    id: 'draw',
    keyboard: 'The arrows draw',
    down(press, mode) {
      presses.push(press);
      told.push(`down ${press.x},${press.y}${mode ? ` ${mode}` : ''}`);
      return claim;
    },
    ...extra,
  };
  const tool = new State<StagePressTool<string> | undefined>(draw);
  const mode = new State<string | undefined>(undefined);
  const tools = stageTools<string>({ tool, mode, ...options });
  const model = new StageModel({ empty: false });
  const box = document.createElement('div');
  document.body.append(box);
  const end = render(
    () => <Stage model={model} canvas={<canvas tabIndex={-1} />} canvasLabel="Drawing" tools={tools} />,
    box,
  );
  disposers.push(end, () => model.dispose());
  flush();
  const canvas = box.querySelector('canvas')!;
  const canvasBox = canvas.parentElement!;
  for (const type of Heard) canvas.addEventListener(type, () => heard.push(type));
  const onWindow = (e: Event) => heard.push(`window ${e.type}`);
  for (const type of ['mousemove', 'mouseup']) window.addEventListener(type, onWindow);
  disposers.push(() => {
    for (const type of ['mousemove', 'mouseup']) window.removeEventListener(type, onWindow);
  });
  /** `samples`: the event's coalesced ones ([x, y, time, pressure]), as a browser gives them (jsdom has none); `time` its stamp. */
  const send = (
    type: string,
    x: number,
    y: number,
    init: PointerEventInit & { target?: Element; samples?: readonly number[][]; time?: number } = {},
  ) => {
    const e = new PointerEvent(type, {
      bubbles: true,
      cancelable: true,
      composed: true,
      clientX: x,
      clientY: y,
      button: 0,
      buttons: type === 'pointerup' ? 0 : 1,
      pointerId: 1,
      pointerType: 'mouse',
      isPrimary: true,
      ...init,
    });
    // the stub's event takes neither from its init
    for (const k of ['pointerType', 'isPrimary', 'pointerId'] as const)
      if (e[k] !== (init[k] ?? { pointerType: 'mouse', isPrimary: true, pointerId: 1 }[k]))
        Object.defineProperty(e, k, { value: init[k] ?? { pointerType: 'mouse', isPrimary: true, pointerId: 1 }[k] });
    if (init.pressure !== undefined && e.pressure !== init.pressure)
      Object.defineProperty(e, 'pressure', { value: init.pressure });
    if (init.time !== undefined) Object.defineProperty(e, 'timeStamp', { value: init.time });
    const samples = init.samples;
    if (samples)
      Object.defineProperty(e, 'getCoalescedEvents', {
        value: () =>
          samples.map(([clientX, clientY, timeStamp, pressure]) => ({ clientX, clientY, timeStamp, pressure })),
      });
    (init.target ?? canvas).dispatchEvent(e);
    return e;
  };
  const mouse = (type: string) =>
    canvas.dispatchEvent(new MouseEvent(type, { bubbles: true, cancelable: true, composed: true }));
  return { heard, told, presses, tool, mode, tools, canvas, canvasBox, send, mouse, end };
}

const key = (target: EventTarget, type: string, k: string, init: KeyboardEventInit = {}) => {
  const e = new KeyboardEvent(type, { key: k, bubbles: true, cancelable: true, composed: true, ...init });
  target.dispatchEvent(e);
  return e;
};

describe('a press on the canvas', () => {
  it('claimed, is the tool’s: move past the slop, up says whether it was a click; the canvas hears none of it', () => {
    const s = mount();
    s.mode.set('box');
    s.send('pointerdown', 10, 10);
    s.mouse('mousedown');
    expect(s.tools.claimed.value).toBe(true);
    s.send('pointermove', 12, 11);
    expect(s.told).toEqual(['down 10,10 box']);
    s.send('pointermove', 30, 10);
    s.mouse('mousemove');
    s.send('pointerup', 40, -5);
    s.mouse('mouseup');
    s.mouse('click');
    // not clamped to the stage
    expect(s.told.slice(1)).toEqual(['move 30,10', 'move 40,-5', 'up 40,-5']);
    expect([s.heard, s.tools.claimed.value]).toEqual([[], false]);
    vi.runAllTimers();
    s.told.length = 0;
    s.send('pointerdown', 10, 10);
    s.send('pointerup', 11, 10);
    expect(s.told).toEqual(['down 10,10 box', 'up 11,10 click']);
    // its release over, the canvas hears again
    vi.runAllTimers();
    s.mouse('mousemove');
    expect(s.heard).toEqual(['window mousemove']);
  });

  it('not claimed, or with another button, or with no tool, is the canvas’s', () => {
    const s = mount({ down: () => undefined });
    s.send('pointerdown', 10, 10);
    s.mouse('mousedown');
    s.send('pointerup', 10, 10);
    expect(s.heard).toEqual(['pointerdown', 'mousedown', 'pointerup']);
    const t = mount();
    t.send('pointerdown', 10, 10, { button: 2, buttons: 2 });
    t.send('pointerup', 10, 10, { button: 2 });
    t.tool.set(undefined);
    t.send('pointerdown', 10, 10);
    expect([t.told, t.heard]).toEqual([[], ['pointerdown', 'pointerup', 'pointerdown']]);
    const u = mount({ buttons: [0, 2] });
    u.send('pointerdown', 10, 10, { button: 2, buttons: 2 });
    expect(u.told).toEqual(['down 10,10']);
  });

  it('says what it hit once, now or later; its signal is aborted as it is cancelled, not as it ends', async () => {
    const hit = vi.fn(async () => 'a shape');
    const s = mount({}, { hit });
    s.send('pointerdown', 10, 12);
    const [press] = s.presses;
    expect(await press.hit()).toBe('a shape');
    void press.hit();
    expect(hit.mock.calls).toEqual([[{ x: 10, y: 12 }]]);
    s.send('pointerup', 10, 10);
    expect(press.signal.aborted).toBe(false);
    s.send('pointerdown', 10, 10);
    s.tools.cancel();
    expect([s.presses[1].signal.aborted, s.told.at(-1)]).toEqual([true, 'cancel']);
  });

  it('a modifier pressed or let go in mid drag repeats the last move with it', () => {
    const s = mount();
    s.send('pointerdown', 10, 10);
    key(document.body, 'keydown', 'Shift', { shiftKey: true });
    expect(s.told).toEqual(['down 10,10']);
    s.send('pointermove', 30, 10);
    key(document.body, 'keydown', 'Shift', { shiftKey: true });
    key(document.body, 'keydown', 'Shift', { shiftKey: true, repeat: true });
    key(document.body, 'keyup', 'Shift');
    expect(s.told.slice(1)).toEqual(['move 30,10', 'move 30,10 shift', 'move 30,10']);
  });
});

describe('a pen', () => {
  it('its pressure is told: at the press, with each sample, a harder press in place too; a release keeps the last', () => {
    const moves: StageMove[] = [];
    const presses: StagePress<string>[] = [];
    const down = (press: StagePress<string>) => {
      presses.push(press);
      return { move: (m: StageMove) => void moves.push(m) };
    };
    const s = mount({ down });
    const pen = { pointerType: 'pen' };
    s.send('pointerdown', 10, 10, { ...pen, pressure: 0.2, time: 100 });
    expect([presses[0].pressure, presses[0].time]).toEqual([0.2, 100]);
    s.send('pointermove', 30, 10, {
      ...pen,
      pressure: 0.6,
      samples: [
        [20, 10, 104, 0.4],
        [30, 10, 108, 0.6],
      ],
    }); // prettier-ignore
    s.send('pointermove', 30, 10, { ...pen, pressure: 0.9 });
    s.send('pointerup', 34, 10, { ...pen, pressure: 0 });
    expect(moves.map((m) => [m.pressure, m.samples.map((p) => p.pressure)])).toEqual([
      [0.6, [0.4, 0.6]],
      [0.9, [0.9]],
      [0.9, [0.9]],
    ]);
  });

  it('while a tool takes presses the page pans under neither a pen nor a finger (`touch-action`)', () => {
    const s = mount();
    expect(s.canvasBox.style.touchAction).toBe('none');
    s.tool.set(undefined);
    expect(s.canvasBox.style.touchAction).toBe('');
  });
});

describe('what a tool draws', () => {
  it('over the canvas and under the chrome, only while it is on; hidden from a reader, no pointer', () => {
    const at = new State(5);
    const s = mount({ draw: () => <circle r={at} /> });
    const drawing = () => document.querySelector('[data-msui-tool-drawing]');
    expect(drawing()?.namespaceURI).toBe('http://www.w3.org/2000/svg');
    expect([drawing()?.getAttribute('aria-hidden'), drawing()?.querySelector('circle')?.getAttribute('r')]).toEqual([
      'true',
      '5',
    ]);
    expect(drawing()?.nextElementSibling?.matches('[data-stage-chrome], :has([data-stage-chrome])')).toBe(true);
    s.tool.set(undefined);
    flush();
    expect(drawing()).toBeNull();
  });
});

describe('a move’s samples', () => {
  /** A tool that keeps what each move was told: its point, its time and its samples. */
  const sampled = () => {
    const moves: StageMove[] = [];
    const s = mount({ down: () => ({ move: (at) => moves.push(at) }) });
    const told = () => moves.map((m) => [m.x, m.y, m.time, m.samples.map((p) => [p.x, p.y, p.time])]);
    return { ...s, told };
  };

  it('are the frame’s coalesced ones, oldest first, the last the move’s own point', () => {
    const s = sampled();
    s.send('pointerdown', 10, 10, { time: 100 });
    s.send('pointermove', 40, 10, {
      time: 116,
      samples: [
        [20, 10, 104],
        [30, 10, 110],
        [40, 10, 116],
      ],
    });
    expect(s.told()).toEqual([
      [
        40,
        10,
        116,
        [
          [20, 10, 104],
          [30, 10, 110],
          [40, 10, 116],
        ],
      ],
    ]);
  });

  it('the slop’s come with the first move; a click gets none', () => {
    const s = sampled();
    s.send('pointerdown', 10, 10, { time: 100 });
    s.send('pointermove', 12, 10, { time: 108 });
    s.send('pointermove', 13, 11, { time: 116 });
    expect(s.told()).toEqual([]);
    s.send('pointermove', 30, 10, { time: 124 });
    expect(s.told()).toEqual([
      [
        30,
        10,
        124,
        [
          [12, 10, 108],
          [13, 11, 116],
          [30, 10, 124],
        ],
      ],
    ]);
  });

  it('without coalesced ones, the event itself; a position not moved from is no sample again', () => {
    const s = sampled();
    s.send('pointerdown', 10, 10, { time: 100 });
    s.send('pointermove', 30, 10, { time: 108, samples: [] });
    s.send('pointerup', 30, 10, { time: 112 });
    expect(s.told()).toEqual([
      [30, 10, 108, [[30, 10, 108]]],
      [30, 10, 112, []],
    ]);
  });

  it('a modifier’s repeat has none: the pointer did not move', () => {
    const s = sampled();
    s.send('pointerdown', 10, 10, { time: 100 });
    s.send('pointermove', 30, 10, { time: 108 });
    key(document.body, 'keydown', 'Shift', { shiftKey: true });
    const [, repeat] = s.told();
    expect([repeat[0], repeat[1], repeat[3]]).toEqual([30, 10, []]);
  });
});

describe('what cancels a claim', () => {
  it('Escape, and nothing else hears it; the rest of the press, and its click, are not the canvas’s either', () => {
    const s = mount();
    const closed = vi.fn();
    disposers.push(
      render(() => {
        dismissable({ layer: () => s.canvasBox, close: closed });
        return null;
      }, document.createElement('div')),
    );
    s.send('pointerdown', 10, 10);
    s.send('pointermove', 30, 10);
    expect(key(document.body, 'keydown', 'Escape').defaultPrevented).toBe(true);
    s.send('pointermove', 50, 10);
    s.mouse('mousemove');
    s.send('pointerup', 50, 10);
    s.mouse('mouseup');
    s.mouse('click');
    expect([s.told, s.heard]).toEqual([['down 10,10', 'move 30,10', 'cancel'], []]);
    // the dismissal's press outside aside: the Escape was the drag's
    expect(closed.mock.calls.filter(([why]) => why === 'escape')).toEqual([]);
    key(document.body, 'keydown', 'Escape');
    expect(closed.mock.calls.at(-1)).toEqual(['escape']);
  });

  it('another tool, another mode, the stage’s end', () => {
    for (const how of ['tool', 'mode', 'end'] as const) {
      const s = mount();
      s.send('pointerdown', 10, 10);
      if (how === 'tool') s.tool.set({ id: 'erase', keyboard: '' });
      else if (how === 'mode') s.mode.set('disc');
      else s.end();
      expect([how, s.told]).toEqual([how, ['down 10,10', 'cancel']]);
    }
    // a tool that picks another as it ends is not cancelled after it
    const s = mount();
    s.tool.set({
      id: 'one',
      keyboard: '',
      down: () => ({ up: () => s.tool.set(undefined), cancel: () => s.told.push('cancel') }),
    });
    s.send('pointerdown', 10, 10);
    s.send('pointerup', 10, 10);
    expect(s.told).toEqual([]);
  });

  it('a second finger, and the canvas has both; one that comes while the canvas has the first is the canvas’s', () => {
    const s = mount();
    const finger = { pointerType: 'touch' };
    s.send('pointerdown', 10, 10, finger);
    s.canvas.dispatchEvent(new Event('touchstart', { bubbles: true, cancelable: true }));
    expect(s.heard).toEqual([]);
    // a finger strays further than a mouse before it drags
    s.send('pointermove', 18, 10, finger);
    expect(s.told).toEqual(['down 10,10']);
    s.send('pointerdown', 90, 10, { ...finger, pointerId: 2, isPrimary: false });
    s.canvas.dispatchEvent(new Event('touchstart', { bubbles: true, cancelable: true }));
    s.canvas.dispatchEvent(new Event('touchmove', { bubbles: true, cancelable: true }));
    expect(s.told).toEqual(['down 10,10', 'cancel']);
    expect(s.heard).toEqual(['pointerdown', 'touchstart', 'touchmove']);
  });
});

describe('Space held over the canvas', () => {
  it('gives it the press, and runs nothing; a tap is told again at its release', () => {
    const s = mount();
    const pressed = vi.fn();
    const onKey = (e: KeyboardEvent) => e.key === ' ' && pressed(e.target);
    document.addEventListener('keydown', onKey);
    disposers.push(() => document.removeEventListener('keydown', onKey));
    s.canvasBox.focus();
    expect(key(s.canvasBox, 'keydown', ' ').defaultPrevented).toBe(true);
    key(s.canvasBox, 'keydown', ' ', { repeat: true });
    expect(s.tools.passing.value).toBe(true);
    s.send('pointerdown', 10, 10);
    s.send('pointerup', 10, 10);
    key(s.canvasBox, 'keyup', ' ');
    expect([s.told, s.heard, pressed.mock.calls.length]).toEqual([[], ['pointerdown', 'pointerup'], 0]);
    key(s.canvasBox, 'keydown', ' ');
    expect(pressed).not.toHaveBeenCalled();
    key(s.canvasBox, 'keyup', ' ');
    expect(pressed.mock.calls).toEqual([[s.canvasBox]]);
    expect(s.tools.passing.value).toBe(false);
    s.send('pointerdown', 10, 10);
    expect(s.told).toEqual(['down 10,10']);
  });

  it('never from a field or a control the keyboard focused, nor without the pointer or the focus on the canvas; a blur ends it', () => {
    const s = mount();
    const field = document.createElement('input');
    const button = document.createElement('button');
    document.body.append(field, button);
    const held = (target: EventTarget) => {
      const e = key(target, 'keydown', ' ');
      const on = s.tools.passing.value;
      key(target, 'keyup', ' ');
      return [on, e.defaultPrevented];
    };
    expect(held(document.body)).toEqual([false, false]);
    s.canvasBox.dispatchEvent(new PointerEvent('pointerenter'));
    expect(held(document.body)).toEqual([true, true]);
    // (jsdom shows no focus ring: focused as from the keyboard)
    button.matches = ((s: string) => s === ':focus-visible') as typeof button.matches;
    button.focus();
    expect([held(field), held(button)]).toEqual([
      [false, false],
      [false, false],
    ]);
    s.canvasBox.dispatchEvent(new PointerEvent('pointerleave'));
    expect(held(document.body)).toEqual([false, false]);
    const pressed = vi.fn();
    s.canvasBox.addEventListener('keydown', pressed);
    key(s.canvasBox, 'keydown', ' ');
    window.dispatchEvent(new Event('blur'));
    expect(s.tools.passing.value).toBe(false);
    key(s.canvasBox, 'keyup', ' ');
    expect(pressed).not.toHaveBeenCalled();
  });
});

describe('outside a drag', () => {
  it('a tool’s hover once a frame, ended as the pointer leaves and as a drag begins; its cursor and its keys told', async () => {
    const hovered: string[] = [];
    const cursor = new State<string | undefined>('crosshair');
    const s = mount({ cursor, hover: (p) => hovered.push(p ? `${p.x}` : 'none') });
    expect([s.canvasBox.style.cursor, s.canvasBox.getAttribute('aria-description')]).toEqual([
      'crosshair',
      'The arrows draw',
    ]);
    cursor.set('cell');
    expect(s.canvasBox.style.cursor).toBe('cell');
    s.send('pointermove', 5, 5, { buttons: 0 });
    s.send('pointermove', 7, 5, { buttons: 0 });
    await new Promise((r) => requestAnimationFrame(r));
    expect(hovered).toEqual(['7']);
    s.send('pointerdown', 7, 5);
    expect(hovered).toEqual(['7', 'none']);
    s.tool.set(undefined);
    flush();
    expect([s.canvasBox.style.cursor, s.canvasBox.hasAttribute('aria-description')]).toEqual(['', false]);
  });
});
