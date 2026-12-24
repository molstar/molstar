/** @jsxImportSource @molstar/ui/dom */
// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { State } from '@molstar/core/reactive';
import { describe, expect, it } from 'vitest';
import { domView, render } from '../../dom/index.js';
import { SectionList } from '../section-list.js';
import { ShellModel, type ShellSection } from '../shell-model.js';
import { viewContext } from '../view-frame.js';
import { standardParts } from '../standard-parts.js';

// Sections that count (shell §2, Sections that count): one empty line when every shown section says 0.

const section = (id: string, extra: Partial<ShellSection> = {}): ShellSection => ({
  id,
  slot: 'rows',
  title: id,
  render: domView(() => <p class="row">{id} rows</p>),
  ...extra,
});

const mount = (sections: ShellSection[], empty?: string) => {
  const shell = new ShellModel({ parts: standardParts() });
  shell.registerSections(sections);
  const host = document.createElement('div');
  document.body.append(host);
  const stop = render(
    () => <SectionList shell={shell} slot="rows" ctx={viewContext(shell, 'v', 'docked')} empty={empty} />,
    host,
  );
  const line = () => host.querySelector('p[class*="emptyText"]')?.textContent;
  const blocks = () => host.querySelectorAll('[data-section]');
  const shown = () => [...blocks()].filter((b) => (b.parentElement as HTMLElement).style.display !== 'none').length;
  return { shell, host, line, shown, blocks, stop };
};

describe('SectionList with counts', () => {
  it('shows its empty line when every section says 0, and the sections when one has rows', () => {
    const a = new State(0);
    const b = new State(0);
    const m = mount([section('a', { count: a }), section('b', { count: b })], 'Nothing to show.');
    expect(m.line()).toBe('Nothing to show.');
    expect(m.shown()).toBe(0);
    b.set(3);
    expect(m.line()).toBeUndefined();
    expect(m.shown()).toBe(2);
    b.set(0);
    expect(m.line()).toBe('Nothing to show.');
    m.stop();
    m.host.remove();
  });

  it('counts a section without a count as drawing', () => {
    const a = new State(0);
    const m = mount([section('a', { count: a }), section('b')], 'Nothing to show.');
    expect(m.line()).toBeUndefined();
    expect(m.blocks()).toHaveLength(2);
    m.stop();
    m.host.remove();
  });

  it('does not count a section whose when is false, and follows a section registered later', () => {
    const a = new State(0);
    const m = mount(
      [section('a', { count: a }), section('hidden', { count: new State(5), when: () => false })],
      'Nothing to show.',
    );
    expect(m.line()).toBe('Nothing to show.');
    m.shell.registerSections([section('late', { count: new State(2) })]);
    expect(m.line()).toBeUndefined();
    m.stop();
    m.host.remove();
  });

  it('draws no line without an empty prop', () => {
    const m = mount([section('a', { count: new State(0) })]);
    expect(m.line()).toBeUndefined();
    m.stop();
    m.host.remove();
  });
});
