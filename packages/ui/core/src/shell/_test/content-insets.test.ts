/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The content share's insets (shell §2.1): one value from the content's own box to its rectangle clear of every part
// and the stage's chrome, under `beside`, `over`, a maximize and a replace that keeps the content's chrome.

import { describe, expect, it } from 'vitest';
import { ShellModel, type ShellOptions, type ShellViewDef } from '../shell-model.js';
import { standardParts } from '../standard-parts.js';

const view = (id: string, extra: Partial<ShellViewDef> = {}): ShellViewDef => ({
  id,
  title: id,
  icon: 'box',
  render: { mount: () => () => {} },
  ...extra,
});

function shell(options: ShellOptions = {}) {
  const s = new ShellModel({ parts: standardParts(), moves: 'all', sizes: { left: 200 }, ...options });
  s.setArea(1000, 600);
  s.registerViews([
    view('files', { home: 'left' }),
    view('plot', { home: 'stage' }),
    view('track', { home: 'band', region: { size: 48 } }),
  ]);
  return s;
}

const none = { top: 0, right: 0, bottom: 0, left: 0, bottomLeft: 0, bottomRight: 0 };

describe('the content share’s insets', () => {
  it('beside: the content port’s insets (the bands over it, its covers) and the stage’s chrome', () => {
    const s = shell();
    expect(s.contentInsets.value).toEqual(none);
    s.show('track');
    s.setStageChrome({ top: 44, bottom: 40 });
    s.setOverChrome({ bottomLeft: 120, bottomRight: 0 });
    expect(s.contentInsets.value).toEqual({ ...none, top: 48 + 44, bottom: 40, bottomLeft: 120 });
    // a pane beside the content is not in it: the content's pane is its box
    s.place('plot', 'beside', 'right');
    expect(s.contentInsets.value).toEqual({ ...none, top: 92, bottom: 40, bottomLeft: 120 });
  });

  it('over: the docked parts and the panes beside the content are in it', () => {
    const s = shell({ docking: 'over' });
    expect(s.contentInsets.value).toEqual({ ...none, left: 200 });
    s.place('plot', 'beside', 'right');
    expect(s.contentInsets.value).toEqual({ ...none, left: 200, right: 320 });
    s.setStageChrome({ top: 44, bottom: 0 });
    expect(s.contentInsets.value.top).toBe(44);
    // one value: a write that moves nothing keeps it
    const before = s.contentInsets.value;
    s.setStageChrome({ top: 44, bottom: 0 });
    expect(s.contentInsets.value).toBe(before);
  });

  it('over, a pushing band: from the region’s box, inside the band, past a pane beside the content', () => {
    const s = shell({ docking: 'over' });
    s.place('plot', 'beside', 'top');
    s.show('track');
    s.bands.setMode('track', 'push');
    expect(s.contentInsets.value).toEqual({ ...none, top: s.paneRects.value.get('plot')!.height, left: 200 });
  });

  it('under a maximize, as without it (the content away under the pane)', () => {
    const s = shell({ docking: 'over' });
    s.place('plot', 'beside', 'right');
    const before = s.contentInsets.value;
    s.maximize('plot');
    expect(s.contentInsets.value).toEqual(before);
  });
});

// A stage's slot insets (shell §2.1): the content's clear rectangle less the stage's own line and bottom row.
describe('a stage’s slot insets', () => {
  it('over, a pane docked right: its right the pane’s width, its top without the stage’s line', () => {
    const s = shell({ docking: 'over' });
    s.place('plot', 'beside', 'right');
    s.show('track');
    s.setStageChrome({ top: 44, bottom: 40 });
    expect(s.contentInsets.value).toEqual({ ...none, top: 48 + 44, right: 320, bottom: 40, left: 200 });
    expect(s.stageInsets.value).toEqual({ ...none, top: 48, right: 320, left: 200 });
  });

  it('beside: the content port’s insets', () => {
    const s = shell();
    s.show('track');
    s.setOverChrome({ bottomLeft: 120, bottomRight: 0 });
    s.setStageChrome({ top: 44, bottom: 40 });
    expect(s.stageInsets.value).toEqual({ ...none, top: 48, bottomLeft: 120 });
  });

  it('one value: a change of the stage’s chrome or a write that moves no edge keeps it', () => {
    const s = shell({ docking: 'over' });
    s.place('plot', 'beside', 'right');
    const before = s.stageInsets.value;
    s.setStageChrome({ top: 44, bottom: 40 });
    s.setStageChrome({ top: 30, bottom: 0 });
    expect(s.stageInsets.value).toBe(before);
    s.place('plot', 'beside', 'left');
    expect(s.stageInsets.value).not.toBe(before);
    expect(s.stageInsets.value.left).toBe(200 + 320);
  });
});
