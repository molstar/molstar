/** @vitest-environment jsdom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it } from 'vitest';
import { flush } from '../../../dom/index.js';
import { axeViolations } from '../../../testing/axe.js';
import * as Stories from '../_stories/playback.stories.js';

// The stories are the contract (playback §3, timeline rows): several clocks with their marks and lanes, axe clean.

afterEach(() => {
  document.body.innerHTML = '';
});

describe('Clocks story', () => {
  it('three clocks on the host’s columns with their marks, lanes in two groups (one folded), the readout switched, axe clean', async () => {
    const el = (Stories.Clocks as { render: () => HTMLElement }).render();
    document.body.append(el);
    await Promise.resolve();
    flush();
    const grid = el.querySelector('section[aria-label=Clocks]')!;
    const rows = [...grid.querySelectorAll<HTMLElement>('[data-row]')];
    expect(rows.map((r) => r.getAttribute('aria-label'))).toEqual(['Simulation', 'Recording', 'Narration']);
    expect(rows.every((r) => r.dataset.columns === 'host')).toBe(true);
    expect(rows.map((r) => r.querySelectorAll('[aria-label=Marks] button').length)).toEqual([3, 2, 2]);
    const lanes = grid.querySelector('[role=list][aria-label=Lanes]')!;
    const heads = [...lanes.querySelectorAll('button[data-lane]')];
    expect(heads.map((h) => [h.textContent, h.getAttribute('aria-expanded')])).toEqual([
      ['Events', 'true'],
      ['Phases', 'false'],
    ]);
    expect(lanes.querySelector('[aria-label="3 lanes"]')?.textContent).toBe('3');
    // the readout switched: the rows given the state follow it
    expect(rows[0].textContent).toContain('0.0 s / 4.0 s');
    const frames = [...el.querySelectorAll<HTMLElement>('[role=radio], button')].find(
      (b) => b.textContent === 'Frames',
    )!;
    frames.click();
    flush();
    expect(rows[0].textContent).toContain('frame 0 / frame 100');
    expect(rows[2].textContent).toContain('frame 0 / frame 300');
    expect(rows[1].textContent).toContain('1 / 48');
    expect(await axeViolations(el)).toBe('');
  });
});
