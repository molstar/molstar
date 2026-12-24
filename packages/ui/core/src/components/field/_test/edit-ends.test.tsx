/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Every way an edit can end (field §3, One end), each with a host that throws at each of its callbacks: nothing is held
// afterwards (the host's edit, Escape, listeners) and nothing is sent.

import { afterEach, beforeAll, beforeEach, describe, expect, it, vi } from 'vitest';
import { flush, flushFrame, getScope, render, type ViewScope } from '../../../dom/index.js';
import { state } from '../../../state.js';
import { countListeners, pointer, stubPointerCapture } from '../../../testing/gestures.js';
import { editDrag, type FieldEdit, fieldEdit, rangeEvents } from '../field-edit.js';

beforeAll(() => stubPointerCapture());
beforeEach(() => void vi.useFakeTimers({ toFake: ['setTimeout', 'clearTimeout'] }));
let dispose: (() => void) | undefined;
afterEach(() => {
  try {
    dispose?.();
  } catch {
    // (a host that throws)
  }
  dispose = undefined;
  vi.useRealTimers();
  document.body.innerHTML = '';
});

type Callback = 'begin' | 'set' | 'commit' | 'cancel' | 'begun' | 'snap';

class Host {
  readonly value = state(50);
  /** Its edits begun and not ended. */
  open = 0;
  log: string[] = [];
  throwsAt: Callback | undefined;
  hit(at: Callback) {
    if (this.throwsAt === at) throw new Error(at);
  }
  readonly gesture = {
    begin: () => {
      this.hit('begin');
      this.open++;
    },
    commit: () => {
      this.open--;
      this.log.push('commit');
      this.hit('commit');
    },
    cancel: () => {
      this.open--;
      this.log.push('cancel');
      this.hit('cancel');
    },
  };
  set = (v: number) => {
    this.log.push(`${v}`);
    this.hit('set');
    this.value.set(v);
  };
}

function mount() {
  const host = new Host();
  let scope!: ViewScope;
  let edit!: FieldEdit<number>;
  function Field() {
    scope = getScope()!;
    edit = fieldEdit<number>({ value: () => host.value.value, set: host.set, gesture: host.gesture });
    let input!: HTMLInputElement;
    return (
      <div>
        <input
          ref={(el: HTMLElement) => (input = el as HTMLInputElement)}
          type="range"
          min="0"
          max="100"
          value="50"
          {...rangeEvents(edit, () => Number(input.value))}
        />
        <p
          ref={(el: HTMLElement) =>
            editDrag<true>(
              el,
              edit,
              {
                start: () => true,
                begun: () => host.hit('begun'),
                move: (_, at) => {
                  host.hit('snap');
                  edit.change(at.x);
                },
              },
              { snap: true },
            )
          }
        />
      </div>
    );
  }
  const el = document.createElement('div');
  document.body.append(el);
  dispose = render(() => <Field />, el);
  flush();
  const input = el.querySelector('input')!;
  const area = el.querySelector('p')!;
  return { host, scope, input, area, edit };
}
type Mounted = ReturnType<typeof mount>;

const key = (el: EventTarget, type: string, k: string, init: KeyboardEventInit = {}) => {
  const e = new KeyboardEvent(type, { key: k, bubbles: true, cancelable: true, ...init });
  el.dispatchEvent(e);
  return e;
};
const slide = (m: Mounted, v: number) => {
  m.input.value = String(v);
  m.input.dispatchEvent(new Event('input', { bubbles: true }));
};
const at = (x: number) => ({ x, y: 0 });

interface Way {
  start(m: Mounted): void;
  /** A value offered, waiting for its frame. */
  offer(m: Mounted, v: number): void;
  ends: Record<string, ['commit' | 'cancel', (m: Mounted) => void]>;
}
const escaped = (el: (m: Mounted) => Element, up: (m: Mounted) => void) => (m: Mounted) => {
  key(el(m), 'keydown', 'Escape');
  // the press is still held: what it does is no edit
  Ways.current.offer(m, 77);
  flushFrame();
  up(m);
};
const gone = {
  pause: ['cancel', (m: Mounted) => m.scope.setActive(false)],
  removal: [
    'cancel',
    () => {
      const gone = dispose!;
      dispose = undefined;
      gone();
    },
  ],
} as Way['ends'];

const Ways: { current: Way; all: Record<string, Way> } = {
  current: undefined as never,
  all: {
    'a range pressed': {
      start: (m) => void m.input.dispatchEvent(pointer('pointerdown', at(0))),
      offer: slide,
      ends: {
        ...gone,
        release: ['commit', (m) => void m.input.dispatchEvent(pointer('pointerup', at(0)))],
        'release elsewhere (change)': ['commit', (m) => void m.input.dispatchEvent(new Event('change'))],
        'pointer cancelled': ['cancel', (m) => void m.input.dispatchEvent(pointer('pointercancel', at(0)))],
        'a move with no button': ['cancel', (m) => void m.input.dispatchEvent(pointer('pointermove', at(0), 0))],
        Escape: [
          'cancel',
          escaped(
            (m) => m.input,
            (m) => void m.input.dispatchEvent(pointer('pointerup', at(0))),
          ),
        ],
      },
    },
    'a key held': {
      start: (m) => void key(m.input, 'keydown', 'ArrowRight'),
      offer: slide,
      ends: {
        ...gone,
        release: ['commit', (m) => void key(m.input, 'keyup', 'ArrowRight')],
        blur: ['commit', (m) => void m.input.dispatchEvent(new FocusEvent('blur'))],
        'the window left': ['commit', () => void window.dispatchEvent(new FocusEvent('blur'))],
        'Cmd pressed (no keyup comes)': ['commit', (m) => void key(m.input, 'keydown', 'Meta', { metaKey: true })],
        Escape: [
          'cancel',
          escaped(
            (m) => m.input,
            (m) => void key(m.input, 'keyup', 'ArrowRight'),
          ),
        ],
        'Escape, then Cmd': [
          'cancel',
          escaped(
            (m) => m.input,
            (m) => void key(m.input, 'keydown', 'Meta'),
          ),
        ],
      },
    },
    'an element dragged': {
      start: (m) => void m.area.dispatchEvent(pointer('pointerdown', at(55))),
      offer: (m, v) => void m.area.dispatchEvent(pointer('pointermove', at(v))),
      ends: {
        ...gone,
        release: ['commit', (m) => void m.area.dispatchEvent(pointer('pointerup', at(62)))],
        'pointer cancelled': ['cancel', (m) => void m.area.dispatchEvent(pointer('pointercancel', at(0)))],
        'capture lost': ['cancel', (m) => void m.area.dispatchEvent(pointer('lostpointercapture', at(0)))],
        'a move with no button': ['cancel', (m) => void m.area.dispatchEvent(pointer('pointermove', at(0), 0))],
        Escape: [
          'cancel',
          escaped(
            (m) => m.area,
            (m) => void m.area.dispatchEvent(pointer('pointerup', at(0))),
          ),
        ],
      },
    },
  },
};

/** Runs `fn`; what it throws, itself or in a listener, returned. */
function errorsOf(fn: () => void): string[] {
  const errors: string[] = [];
  const onError = (e: ErrorEvent) => {
    e.preventDefault();
    errors.push(String(e.error?.message));
  };
  window.addEventListener('error', onError);
  try {
    fn();
    // (a scope's hook that throws is reported from a timer)
    vi.advanceTimersByTime(0);
  } catch (e) {
    errors.push((e as Error).message);
  }
  window.removeEventListener('error', onError);
  return errors;
}

/** Nothing held, nothing sent. */
function over(m: Mounted, listeners: () => number, before: number) {
  expect(m.edit.by).toBeUndefined();
  expect(m.host.open).toBe(0);
  expect(listeners()).toBeLessThanOrEqual(before);
  m.host.throwsAt = undefined;
  const log = m.host.log.length;
  expect(key(document.body, 'keydown', 'Escape').defaultPrevented).toBe(false);
  flushFrame();
  if (dispose) m.scope.setActive(true);
  flush();
  flushFrame();
  vi.advanceTimersByTime(3000);
  expect(m.host.log.slice(log)).toEqual([]);
}

describe.each(Object.entries(Ways.all))('%s', (_, way) => {
  const cases = Object.entries(way.ends).flatMap(([name, [how, end]]) =>
    [undefined, 'set', 'commit', 'cancel'].map(
      (throwsAt) => [name, throwsAt as Callback | undefined, how, end] as const,
    ),
  );
  it.each(cases)('%s, the host throwing at: %s', (_name, throwsAt, how, end) => {
    Ways.current = way;
    const m = mount();
    const listeners = countListeners();
    try {
      way.start(m);
      way.offer(m, 60);
      flushFrame();
      expect(m.host.value.value).toBe(60);
      way.offer(m, 61);
      m.host.log = [];
      m.host.throwsAt = throwsAt;
      errorsOf(() => end(m));
      // a cancel sends nothing that waited, a commit its last value first
      expect(m.host.log.at(-1)).toBe(how);
      expect(m.host.log.length).toBe(how === 'cancel' ? 1 : 2);
      over(m, () => listeners.count, 0);
    } finally {
      listeners.stop();
    }
  });

  it.each(['begin', ...(way === Ways.all['an element dragged'] ? ['begun', 'snap', 'set'] : [])] as Callback[])(
    'the host throwing at the press: %s',
    (throwsAt) => {
      const m = mount();
      const listeners = countListeners();
      try {
        m.host.throwsAt = throwsAt;
        expect(errorsOf(() => way.start(m))).toEqual([throwsAt]);
        over(m, () => listeners.count, 0);
        // and the next press is an edit
        way.start(m);
        expect([m.edit.by !== undefined, m.host.open]).toEqual([true, 1]);
      } finally {
        listeners.stop();
      }
    },
  );

  it('a second press, its release never seen: one edit open, the first over, what waited dropped', () => {
    const m = mount();
    way.start(m);
    way.offer(m, 60);
    const keyed = m.edit.by === 'key';
    m.host.log = [];
    m.input.dispatchEvent(pointer('pointerdown', at(0)));
    expect(m.host.log.filter((x) => x === 'commit' || x === 'cancel')).toEqual([keyed ? 'commit' : 'cancel']);
    expect(m.host.open).toBe(1);
    const log = m.host.log.length;
    flushFrame();
    expect(m.host.log.slice(log)).toEqual([]);
    m.input.dispatchEvent(pointer('pointerup', at(0)));
    expect(m.host.open).toBe(0);
  });
});

describe('a range’s keys', () => {
  it.each(['metaKey', 'ctrlKey', 'altKey'])('%s with an arrow begins no edit, Shift does', (mod) => {
    const m = mount();
    key(m.input, 'keydown', 'ArrowRight', { [mod]: true });
    expect(m.edit.by).toBeUndefined();
    key(m.input, 'keydown', 'ArrowRight', { shiftKey: true });
    expect(m.edit.by).toBe('key');
    // Shift alone, pressed or let go, ends nothing
    key(m.input, 'keydown', 'Shift');
    key(m.input, 'keyup', 'Shift');
    expect(m.edit.by).toBe('key');
    key(m.input, 'keyup', 'ArrowRight');
    expect(m.host.open).toBe(0);
  });
});
