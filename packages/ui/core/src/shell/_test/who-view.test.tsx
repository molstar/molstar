// @vitest-environment jsdom
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Who changed the layout, from the view (shell §2, Who did it): a press, a key, a drag and a splitter are the person's;
// a hold's demo (the story) driven as a person does: what they opened during the tour stays.

import { afterEach, beforeAll, describe, expect, it, vi } from 'vitest';
import { flush, flushFrame, render } from '../../dom/index.js';
import { pointer, stubPointerCapture } from '../../testing/gestures.js';
import { HoldDemo } from '../_stories/folds.stories.js';
import { KeeperDemo } from '../_stories/keeper.stories.js';
import { edgeMenu } from '../band-view.js';
import { dockLoader } from '../dock-load.js';
import { findGroup, findView, viewOpen } from '../layout.js';
import type { LayoutChange, ShellModel } from '../shell-model.js';
import { mountDocked } from './dock-geometry.js';
import { closeViews } from '../view-helpers.js';
import { key, type Mounted, probeView } from './fixture.js';

beforeAll(() => dockLoader.load());

let cleanup: (() => void) | undefined;
afterEach(() => {
  cleanup?.();
  cleanup = undefined;
});

function mount() {
  const m: Mounted = mountDocked();
  cleanup = () => m.dispose();
  const told: LayoutChange[] = [];
  m.shell.onChange((c) => told.push(c));
  const by = (fn: () => void) => {
    told.length = 0;
    fn();
    flush();
    return told.map((c) => c.by);
  };
  return { m, by };
}

const tab = (m: Mounted, title: string) => m.qa('[role="tab"]').find((t) => t.textContent?.includes(title))!;

describe('every way in says who', () => {
  it('a press on a tab, a rail button; a key on a splitter; a drag of a tab, one change', () => {
    const { m, by } = mount();
    expect(by(() => tab(m, 'Properties').click())).toEqual(['person']);
    expect(by(() => m.railButton('Outline')!.click())).toEqual(['person']);
    const splitter = m.q('[role="separator"]')!;
    expect(by(() => key(splitter, 'ArrowRight'))).toEqual(['person']);
    const files = tab(m, 'Files');
    expect(
      by(() => {
        files.dispatchEvent(pointer('pointerdown', { x: 40, y: 16 }));
        files.dispatchEvent(pointer('pointermove', { x: 46, y: 18 }));
        files.dispatchEvent(pointer('pointermove', { x: 790, y: 200 }));
        flushFrame();
        files.dispatchEvent(pointer('pointerup', { x: 790, y: 200 }));
      }),
    ).toEqual(['person']);
    expect(findView(m.shell.layout.value, 'files')!.group.views).toContain('notes');
  });

  it('a splitter’s drag: each of its writes; a window pressed to the top', () => {
    stubPointerCapture();
    const { m, by } = mount();
    const splitter = m.q('[role="separator"]')!;
    const told = by(() => {
      splitter.dispatchEvent(pointer('pointerdown', { x: 300, y: 100 }));
      splitter.dispatchEvent(pointer('pointermove', { x: 320, y: 100 }));
      flushFrame();
      splitter.dispatchEvent(pointer('pointermove', { x: 340, y: 100 }));
      flushFrame();
      splitter.dispatchEvent(pointer('pointerup', { x: 340, y: 100 }));
    });
    expect(told.length).toBeGreaterThan(0);
    expect(new Set(told)).toEqual(new Set(['person']));
    m.shell.float('files');
    m.shell.float('notes');
    flush();
    expect(by(() => m.win('files')!.dispatchEvent(pointer('pointerdown', { x: 1, y: 1 })))).toEqual(['person']);
  });
});

describe('several operations of one press are one change', () => {
  it('a window of three tabs closed by its ✕; one step', () => {
    const { m, by } = mount();
    m.shell.float('files');
    for (const v of ['notes', 'outline']) m.shell.dock(v, findView(m.shell.layout.value, 'files')!.group.id);
    flush();
    expect(findView(m.shell.layout.value, 'files')!.group.views).toHaveLength(3);
    expect(by(() => closeViews(m.shell, ['files', 'notes', 'outline']))).toEqual(['person']);
    expect(m.shell.undoLayout()).toBe(true);
    expect(m.shell.canUndoLayout.value).toBe(false);
  });

  it('a folded band hidden, shown from its edge’s menu', () => {
    const { m, by } = mount();
    m.shell.registerViews([probeView('strip', { home: 'band' }).def]);
    m.shell.show('strip');
    m.shell.bands.fold('strip', true);
    m.shell.close('strip');
    const row = edgeMenu(m.shell, 'top').find((i) => (i as { id?: string }).id === 'band-open:strip') as {
      run(): void;
    };
    expect(by(() => row.run())).toEqual(['person']);
    expect(m.shell.bands.of('strip')?.folded).toBeFalsy();
  });
});

it('the Keeper story says each write', async () => {
  vi.useFakeTimers();
  let shell!: ShellModel;
  const root = document.createElement('div');
  document.body.append(root);
  const dispose = render(() => <KeeperDemo setup={(s) => (shell = s)} />, root);
  cleanup = () => {
    dispose();
    root.remove();
  };
  flush();
  const said = () => root.querySelector('[data-writes]')!.textContent;
  shell.float('inspect');
  await vi.advanceTimersByTimeAsync(200);
  flush();
  expect(said()).toMatch(/^\d+$/);
});

describe('the Hold story', () => {
  it('a panel opened during the tour stays, the rest comes back; the last change is said', () => {
    let shell!: ShellModel;
    const root = document.createElement('div');
    root.className = 'msui-root';
    document.body.append(root);
    const dispose = render(() => <HoldDemo setup={(s) => (shell = s)} />, root);
    cleanup = () => {
      dispose();
      root.remove();
    };
    flush();
    const button = (text: string) => [...root.querySelectorAll('button')].find((b) => b.textContent?.trim() === text)!;
    const tour = () => {
      button('Begin or end the tour').click();
      flush();
    };
    const size = findGroup(shell.layout.value, 'left')!.group.size;
    button('Widen the left for a while').click();
    tour();
    expect(shell.layout.value.rail).toBe(false);
    expect(viewOpen(shell.layout.value, 'files')).toBe(false);
    expect(root.textContent).toContain('Last changed by: hold:tour');
    shell.show('notes', { by: 'person' });
    flush();
    expect(root.textContent).toContain('Last changed by: person');
    button('Widen the left for a while').click();
    tour();
    const l = shell.layout.value;
    expect(l.rail).toBe(true);
    expect(viewOpen(l, 'files')).toBe(true);
    expect(viewOpen(l, 'notes')).toBe(true);
    expect(findGroup(l, 'left')!.group.size).toBe(size);
  });
});
