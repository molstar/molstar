/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { State } from '@molstar/core/reactive';
import { describe, expect, it } from 'vitest';
import { findView } from '../layout.js';
import { ShellModel, type ShellViewDef } from '../shell-model.js';
import { standardParts } from '../standard-parts.js';

// A conditional view gives way (shell §2, Conditional views): its group shows the view it showed before, else its first.

const def = (id: string, extra: Partial<ShellViewDef> = {}): ShellViewDef => ({
  id,
  title: id,
  icon: 'file',
  render: { mount: () => () => {} },
  ...extra,
});

const setup = () => {
  const cond = new State(true);
  const s = new ShellModel({ parts: standardParts() });
  s.registerViews([def('a'), def('b'), def('c', { visible: cond })]);
  return { s, cond };
};
const active = (s: ShellModel) => findView(s.layout.value, 'a')!.group.active;
const folded = (s: ShellModel) => findView(s.layout.value, 'a')!.group.fold;

describe('a conditional view gives way', () => {
  it('shows the view it showed before it, when it goes absent', () => {
    const { s, cond } = setup();
    s.show('b');
    s.show('c');
    expect(active(s)).toBe('c');
    cond.set(false);
    expect(active(s)).toBe('b');
  });

  it('skips a view that is gone since, else the first', () => {
    const b = new State(true);
    const c = new State(true);
    const s = new ShellModel({ parts: standardParts() });
    s.registerViews([def('a'), def('b', { visible: b }), def('c', { visible: c })]);
    s.show('b');
    s.show('c');
    b.set(false);
    expect(active(s)).toBe('c');
    c.set(false);
    expect(active(s)).toBe('a');
  });

  it('leaves a view that is not the active one alone, and comes back as it was not', () => {
    const { s, cond } = setup();
    s.show('b');
    cond.set(false);
    expect(active(s)).toBe('b');
    cond.set(true);
    expect(active(s)).toBe('b');
  });

  it('keeps a folded group folded, and the person-hidden views out', () => {
    const { s, cond } = setup();
    s.show('b');
    s.show('c');
    s.close('b');
    s.fold('right');
    expect(folded(s)).toBeDefined();
    cond.set(false);
    expect(active(s)).toBe('a');
    expect(folded(s)).toBeDefined();
  });

  it('keeps the only view when nothing else is there', () => {
    const cond = new State(true);
    const s = new ShellModel({ parts: standardParts() });
    s.registerViews([def('c', { visible: cond })]);
    cond.set(false);
    expect(findView(s.layout.value, 'c')!.group.active).toBe('c');
  });

  it('remembers the view a stored layout starts with', () => {
    const c = new State(true);
    const views = [def('a'), def('b'), def('c', { visible: c })];
    const first = new ShellModel({ parts: standardParts() });
    first.registerViews(views);
    first.show('b');
    const s = new ShellModel({ parts: standardParts(), layout: JSON.parse(JSON.stringify(first.save())) });
    s.registerViews(views);
    s.show('c');
    c.set(false);
    expect(active(s)).toBe('b');
  });
});
