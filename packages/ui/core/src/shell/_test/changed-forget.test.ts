/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A changed view's mark goes with its view (shell §3.2): unregistered, or out of the layout and every layer, it is
// forgotten (shown again later, it is not marked from before); an unknown ref is not marked.

import { afterEach, describe, expect, it, vi } from 'vitest';
import { domView } from '../../dom/index.js';
import { ShellModel, type ShellViewDef, viewRef } from '../shell-model.js';
import { standardParts } from '../standard-parts.js';

const def = (id: string, extra: Partial<ShellViewDef> = {}): ShellViewDef => ({
  id,
  title: id,
  icon: 'file',
  render: domView(() => document.createElement('div')),
  ...extra,
});

afterEach(() => {
  vi.restoreAllMocks();
});

describe('a changed view’s mark, forgotten with its view (shell §3.2)', () => {
  it('unregistered: forgotten; registered again, not marked', () => {
    const shell = new ShellModel({ parts: standardParts() });
    shell.registerViews([def('layers')]);
    const undo = shell.registerViews([def('notes')]);
    shell.markChanged('notes');
    expect(shell.changedViews.changed.value.has('notes')).toBe(true);
    undo();
    expect(shell.changedViews.changed.value.has('notes')).toBe(false);
    shell.registerViews([def('notes')]);
    expect(shell.changedViews.changed.value.has('notes')).toBe(false);
  });

  it('an instance closed (out of the layout): forgotten; shown again, not marked from before', () => {
    const shell = new ShellModel({ parts: standardParts() });
    shell.registerViews([def('details', { home: 'float', instances: 'many' })]);
    shell.show('details', { key: 'a' });
    const ref = viewRef('details', 'a');
    shell.markChanged(ref);
    expect(shell.changedViews.changed.value.has(ref)).toBe(true);
    shell.close(ref);
    expect(shell.changedViews.changed.value.has(ref)).toBe(false);
    shell.show('details', { key: 'a' });
    expect(shell.changedViews.changed.value.has(ref)).toBe(false);
  });

  it('an unknown ref is not marked, and warned', () => {
    const shell = new ShellModel({ parts: standardParts() });
    const warn = vi.spyOn(console, 'warn').mockImplementation(() => {});
    shell.markChanged('nowhere');
    expect(shell.changedViews.changed.value.size).toBe(0);
    expect(warn).toHaveBeenCalledTimes(1);
  });
});
