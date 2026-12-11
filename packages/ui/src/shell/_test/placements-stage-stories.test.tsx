/** @vitest-environment jsdom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The stories of a stage under its placements draw what their hints say: an over card with its line item, a kept
// replace with the line and two bands, a 2 × 2 grid under `over`, the docking toggled with `contentInsets`; the
// stage's marks.

import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { flush } from '../../dom/index.js';
import * as Marks from '../../stage/_stories/marks.stories.js';
import * as Stories from '../_stories/placements.stories.js';

beforeEach(() => {
  vi.stubGlobal('matchMedia', () => ({ matches: false, addEventListener() {}, removeEventListener() {} }));
});
afterEach(() => {
  document.body.innerHTML = '';
});

const draw = async (render: () => HTMLElement) => {
  const el = render();
  document.body.append(el);
  await Promise.resolve();
  flush();
  return el;
};
const story = (name: keyof typeof Stories) => draw((Stories[name] as { render: () => HTMLElement }).render);

describe('the placements’ stage stories', () => {
  it('OverCard: the card without a header, the over item and its ✕ on the line', async () => {
    const el = await story('OverCard');
    expect(el.querySelector('[data-over-frame="card"][data-over-view="crop"]')).not.toBeNull();
    const line = el.querySelector('[data-msui-stage-toolbar]')!;
    expect(line.querySelector('button[aria-label="Close Crop"]')).not.toBeNull();
  });

  it('KeptReplace: the view in place, the line, the status row and two bands kept; no maximize', async () => {
    const el = await story('KeptReplace');
    expect(el.querySelector('[data-in-place-view="table"]')).not.toBeNull();
    expect(el.querySelector('[data-msui-stage-toolbar]')!.closest('[hidden]')).toBeNull();
    expect(el.querySelector('[data-stage-status]')!.closest('[hidden]')).toBeNull();
    expect(el.querySelectorAll('[data-msui-bands] [data-msui-view]').length).toBe(2);
  });

  it('Grid: four cells, the content first', async () => {
    const el = await story('Grid');
    for (const ref of ['chart', 'crop', 'table']) expect(el.querySelector(`[data-msui-view="${ref}"]`)).not.toBeNull();
    expect(el.querySelector('[data-readout="content"]')!.textContent).toMatch(/^content /);
  });

  it('ContentInsets: the readout follows the docking as it is toggled', async () => {
    const el = await story('ContentInsets');
    const readout = () => el.querySelector('[data-readout="insets"]')!.textContent;
    const over = readout();
    expect(over).toMatch(/^insets /);
    el.querySelector<HTMLButtonElement>('button')!.click();
    flush();
    expect(el.querySelector('button')!.textContent).toContain('beside');
    expect(readout()).not.toBe(over);
  });

  it('Stage/Marks: the marks under the chrome, a handle that takes the pointer', async () => {
    const el = await draw((Marks.Marks as { render: () => HTMLElement }).render);
    const marks = el.querySelector('[data-msui-stage-marks]')!;
    expect(marks.querySelector('[data-msui-hit]')).not.toBeNull();
    expect(marks.compareDocumentPosition(el.querySelector('[data-msui-stage-toolbar]')!)).toBe(
      Node.DOCUMENT_POSITION_FOLLOWING,
    );
  });
});
