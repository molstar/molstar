/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A status message's actions yield before its words (status §2, One line): short of room, an action with an icon drops
// its words (icon only, its label still its name and its tip); with room again they come back.

import path from 'node:path';
import { State } from '@molstar/core/reactive';
import { afterEach, describe, expect, it } from 'vitest';
import { flush, render } from '../../dom/index.js';
import { applyGeneratedSheet } from '../../testing/sheet.js';
import { classes } from '../_generated/status-line.module.css.js';
import { StatusPill } from '../status-line.js';

afterEach(() => {
  document.body.innerHTML = '';
});

const turn = async () => {
  await Promise.resolve();
  await Promise.resolve();
  flush();
};

describe('a status message’s actions (status §2)', () => {
  it('drop their words first short of room, the message’s words whole; back with room', async () => {
    const text = new State('Added emd-1234');
    const host = document.createElement('div');
    document.body.append(host);
    render(
      () => (
        <StatusPill
          icon={null}
          text={text}
          actions={[
            { label: 'Show only', icon: 'eye', run: () => {} },
            { label: 'Replace instead', icon: 'eye-off', run: () => {} },
            { label: 'Undo', run: () => {} },
          ]}
          onDismiss={() => {}}
        />
      ),
      host,
    );
    flush();
    const pill = host.querySelector<HTMLElement>(`.${classes.pill}`)!;
    const words = pill.querySelector<HTMLElement>(`.${classes.text}`)!;
    // laid out by hand: 8 px a character; an action its words and 16, icon only 24; the ✕ 24
    let room = 260;
    const compact = () => pill.hasAttribute('data-compact');
    const actions = () => [...pill.querySelectorAll<HTMLElement>('button')].filter((b) => b.textContent);
    const actionsWidth = () =>
      actions().reduce(
        (w, b) => w + (compact() && b.hasAttribute('data-has-icon') ? 24 : 16 + 8 * b.textContent!.length),
        0,
      );
    const natural = () => 8 * text.value.length;
    const fixed = () => actionsWidth() + 24;
    Object.defineProperty(pill, 'scrollWidth', { configurable: true, get: () => fixed() + natural() });
    Object.defineProperty(pill, 'clientWidth', { configurable: true, get: () => Math.min(room, fixed() + natural()) });
    Object.defineProperty(words, 'scrollWidth', { configurable: true, get: natural });
    Object.defineProperty(words, 'clientWidth', {
      configurable: true,
      get: () => Math.min(natural(), Math.max(0, room - fixed())),
    });
    await turn();
    // with their words the actions leave the message 2 characters ("Ad…"): icon only, the words whole
    expect(compact()).toBe(true);
    expect(words.scrollWidth).toBeLessThanOrEqual(words.clientWidth);
    const named = (n: string) => pill.querySelector<HTMLElement>(`button[aria-label="${n}"]`)!;
    expect(named('Show only').getAttribute('data-tip')).toBe('Show only');
    expect(named('Replace instead').hasAttribute('data-has-icon')).toBe(true);
    // an action without an icon keeps its words
    const undo = actions().find((b) => b.textContent === 'Undo')!;
    expect(undo.hasAttribute('data-has-icon')).toBe(false);
    // room again: the words come back, their tip gone (their words say it)
    room = 600;
    text.set('Added emd-1235');
    flush();
    await turn();
    expect(compact()).toBe(false);
    expect(named('Show only').hasAttribute('data-tip')).toBe(false);
  });

  it('icon only by its own rule: an action with an icon hides its words, one without keeps them', () => {
    const remove = applyGeneratedSheet(path.resolve(import.meta.dirname, '../_generated/status-line.module.css.ts'));
    try {
      const host = document.createElement('div');
      document.body.append(host);
      render(
        () => (
          <StatusPill
            icon={null}
            text="Added"
            actions={[
              { label: 'Show only', icon: 'eye', run: () => {} },
              { label: 'Undo', run: () => {} },
            ]}
          />
        ),
        host,
      );
      flush();
      const pill = host.querySelector<HTMLElement>(`.${classes.pill}`)!;
      const label = (n: string) =>
        [...pill.querySelectorAll<HTMLElement>(`.${classes.actionLabel}`)].find((l) => l.textContent === n)!;
      expect(getComputedStyle(label('Show only')).display).not.toBe('none');
      pill.setAttribute('data-compact', '');
      expect(getComputedStyle(label('Show only')).display).toBe('none');
      expect(getComputedStyle(label('Undo')).display).not.toBe('none');
    } finally {
      remove();
    }
  });
});
