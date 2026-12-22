/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it } from 'vitest';
import type { CommandDefinition } from '../../types.js';
import { manager, mount } from './fixture.js';

// What a row says of a way in (commands §4.3).

afterEach(() => {
  document.body.innerHTML = '';
});

const camera: CommandDefinition<object> = {
  id: 'camera.set',
  title: 'Set the camera…',
  category: 'Camera',
  presets: () => [
    { id: 'side', title: 'Side view', alone: true, values: { from: 'side' } },
    { id: 'top', title: 'from the top', values: { from: 'top' } },
  ],
  run: () => ({}),
};

describe('a preset’s row', () => {
  const title = (t: ReturnType<typeof mount>, words: string) =>
    t
      .options()
      .find((r) => r.textContent!.includes(words))
      ?.querySelector('span:nth-child(2)')?.textContent;

  it('one that stands alone says its own title; another follows its command’s', () => {
    const t = mount({ manager: manager([camera]) });
    t.type('side view');
    expect(title(t, 'Side view')).toBe('Side view');
    t.type('from the top');
    expect(title(t, 'from the top')).toBe('Set the camera from the top');
    // still found by its command's words with its own
    t.type('camera side');
    expect(title(t, 'Side view')).toBe('Side view');
    t.dispose();
  });
});
