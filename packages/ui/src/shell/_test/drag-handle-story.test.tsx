/** @vitest-environment jsdom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Drag by handle story draws what its hints say (shell §2.1, A view's handle): a grip in a body and chips on the
// line, each its view's handle; a press of a grip opens the view's places, Escape closes them, the focus back on it;
// the Crop chip lays Crop over first; Outline returns to its column.

import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { story } from '../../_stories/support.js';
import { flush } from '../../dom/index.js';
import * as Stories from '../_stories/placements.stories.js';
import { HandleDemo } from '../_stories/drag-handle.js';
import type { ShellModel } from '../shell-model.js';
import { key } from './fixture.js';

beforeEach(() => {
  vi.stubGlobal('matchMedia', () => ({ matches: false, addEventListener() {}, removeEventListener() {} }));
});
afterEach(() => {
  document.body.innerHTML = '';
});

const draw = async () => {
  const el = (Stories.DragByHandle as { render: () => HTMLElement }).render();
  document.body.append(el);
  await Promise.resolve();
  flush();
  return el;
};

describe('the Drag by handle story', () => {
  it('a grip in Outline’s body and the Crop and Legend chips on the line are their views’ handles', async () => {
    const el = await draw();
    const handles = [...el.querySelectorAll('[data-msui-view-handle]')].map((h) =>
      h.getAttribute('data-msui-view-handle'),
    );
    expect(handles).toContain('outline');
    const line = el.querySelector('[data-msui-stage-toolbar]')!;
    const chips = [...line.querySelectorAll('[data-msui-view-handle]')].map((h) =>
      h.getAttribute('data-msui-view-handle'),
    );
    expect(chips).toEqual(['crop', 'legend']);
  });

  it('a grip by the keys opens its view’s places; Escape closes them, the focus back on the grip', async () => {
    const el = await draw();
    const g = el.querySelector<HTMLElement>('[data-msui-view-handle="outline"]')!;
    expect(g.getAttribute('role')).toBe('button');
    g.focus();
    key(g, 'Enter');
    expect(document.querySelectorAll('[role="menu"] [role^="menuitem"]').length).toBe(7);
    key(document.activeElement!, 'Escape');
    expect(document.activeElement).toBe(g);
  });

  it('the Crop chip lays Crop over first; Outline over, then off, is back in its column', async () => {
    let shell!: ShellModel;
    const el = story(() => HandleDemo({ setup: (s) => (shell = s) }));
    document.body.append(el);
    await Promise.resolve();
    flush();
    el.querySelector<HTMLElement>('[data-msui-stage-toolbar] [data-msui-view-handle="crop"]')!.click();
    flush();
    expect(shell.placements.placementOf('crop')).toBe('over');
    shell.place('outline', 'over', undefined, { by: 'person' });
    shell.place('outline', 'off', undefined, { by: 'person' });
    expect(shell.placements.inHomeGroup('outline')).toBe(true);
    expect(shell.layout.value.hidden).not.toContain('outline');
  });
});
