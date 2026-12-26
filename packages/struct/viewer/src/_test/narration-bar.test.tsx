// @vitest-environment jsdom
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { State } from '@molstar/core/reactive';
import type { StructPlugin } from '@molstar/struct-plugin';
import { flush, render } from '@molstar/ui/dom';
import { afterEach, describe, expect, it, vi } from 'vitest';
import { NarrationBar } from '../story.js';

// The narration's bar of a page's own story (viewer › Hosts › A story in a page), over a stand-in of `models.audio`.

let end = () => {};
afterEach(() => end());

function shown() {
  const audio = {
    src: new State<string | undefined>(undefined),
    state: new State('idle'),
    time: new State(0),
    duration: new State(0),
  };
  const run = vi.fn(async (_id: string, _args?: object, _options?: object) => ({ ok: true }));
  const plugin = { models: { audio }, commands: { run } } as unknown as StructPlugin;
  const el = document.createElement('div');
  document.body.append(el);
  end = render(() => <NarrationBar plugin={plugin} />, el);
  const button = (name: string) => el.querySelector<HTMLElement>(`button[aria-label="${name}"]`)!;
  return { audio, run, el, button, ran: () => run.mock.calls.map(([id, args]) => [id, args]) };
}

describe('NarrationBar', () => {
  it('shows while a narration is open; every press a command', () => {
    const { audio, el, button, run, ran } = shown();
    expect(el.childElementCount).toBe(0);
    audio.src.set('a.mp3');
    audio.state.set('loading');
    flush();
    expect(el.querySelector('section')?.getAttribute('aria-label')).toBe('Narration');
    expect(el.querySelector('[role="status"]')?.textContent).toBe('Loading…');
    audio.duration.set(65);
    audio.state.set('playing');
    flush();
    expect(el.textContent).toContain('0 s / 1:05');
    button('Pause the narration').click();
    audio.state.set('paused');
    flush();
    button('Play the narration').click();
    const range = el.querySelector<HTMLInputElement>('input[type="range"]')!;
    range.value = '30';
    range.dispatchEvent(new Event('input', { bubbles: true }));
    range.dispatchEvent(new Event('change', { bubbles: true }));
    button('Close the narration').click();
    expect(ran().map(([id]) => id)).toEqual(expect.arrayContaining(['audio.pause', 'audio.toggle', 'audio.close']));
    expect(run.mock.calls[0][2]).toMatchObject({ origin: 'person' });
  });

  it('one that failed says so and has nothing to play', () => {
    const { audio, el, button } = shown();
    audio.src.set('a.mp3');
    audio.duration.set(9);
    audio.state.set('failed');
    flush();
    expect(el.querySelector('[role="status"]')?.textContent).toBe('Could not play');
    expect(button('Play the narration').getAttribute('aria-disabled')).toBe('true');
  });
});
