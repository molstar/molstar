/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { flush } from '../../../../../dom/index.js';
import { standInShell } from '../docking.js';
import { MockShell } from '../frame.js';
import { HomesMock } from '../homes.js';
import { button, mount, press, unmountAll } from './support.js';

// The Homes mock's twin: a late view at the left joins without taking the screen; one at the folded bottom joins
// folded, its tab with a badge; a missing home is made at its side.

beforeEach(() => {
  vi.stubGlobal('matchMedia', () => ({ matches: false, addEventListener() {}, removeEventListener() {} }));
});
afterEach(unmountAll);

const group = (root: HTMLElement, id: string) => root.querySelector<HTMLElement>(`[data-group="${id}"]`)!;

describe('Homes mock', () => {
  it('views at the left, the right and the bottom', () => {
    const root = mount(() => <HomesMock />);
    for (const home of ['left', 'right', 'bottom']) {
      expect(root.querySelector<HTMLElement>(`[data-home="${home}"]`)!.style.display).toBe('block');
    }
  });

  it('a late view at the left joins its group, the active view stays', () => {
    const shell = standInShell();
    const root = mount(() => <HomesMock shell={shell} />);
    press(button(root, 'Register Search at the left'));
    flush();
    expect(shell.group('left').views).toEqual(['files', 'search']);
    expect(shell.group('left').active).toBe('files');
    expect(button(group(root, 'left'), 'Search')).toBeTruthy();
    expect(button(group(root, 'left'), 'Files').getAttribute('aria-pressed')).toBe('true');
  });

  it('a late view at the folded bottom joins folded, its tab with a badge', () => {
    const shell = standInShell();
    const root = mount(() => <HomesMock shell={shell} />);
    press(button(root, 'Fold bottom'));
    flush();
    press(button(root, 'Register Output at the bottom'));
    flush();
    expect(shell.group('bottom').fold).toBe('person');
    expect(shell.group('bottom').active).toBe('notes');
    const header = group(root, 'bottom').querySelector<HTMLElement>('[data-folded]')!;
    expect(header).not.toBeNull();
    expect(button(header, 'Output')).toBeTruthy();
    expect(header.querySelector('[data-badge="4"]')).not.toBeNull();
    expect(root.querySelector<HTMLElement>('[data-home="bottom"]')!.style.height).toBe('32px');
  });

  it('a home that is not there is made at its side', () => {
    const shell = new MockShell({
      rail: false,
      views: [{ id: 'notes', title: 'Notes', icon: 'scroll-text' }],
      groups: [{ id: 'right', home: 'right', lower: false, views: ['notes'], active: 'notes' }],
    });
    expect(shell.free.value.x).toBe(0);
    shell.register({ id: 'search', title: 'Search', icon: 'search' }, 'left');
    expect(shell.group('left').home).toBe('left');
    expect(shell.free.value.x).toBe(340);
  });
});
