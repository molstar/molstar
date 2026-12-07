/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Back in a card's title bar and a reactive view title (shell §3.6, §2.1), through the Cards stories' composition, with
// the events a browser sends.

import { State } from '@molstar/core/reactive';
import { afterEach, describe, expect, it } from 'vitest';
import { flush, render } from '../../dom/index.js';
import type { ShellModel } from '../shell-model.js';
import { CardsShell, type CardsModel } from '../_stories/cards.js';
import { key, microtasks } from './fixture.js';

let cleanup: (() => void) | undefined;
afterEach(() => {
  cleanup?.();
  cleanup = undefined;
});

function mount(setup: (s: ShellModel) => void, model: CardsModel = { name: new State('Binding site') }) {
  const container = document.createElement('div');
  container.className = 'msui-root';
  document.body.append(container);
  let shell!: ShellModel;
  const dispose = render(() => <CardsShell model={model} setup={setup} shellRef={(s) => (shell = s)} />, container);
  flush();
  cleanup = () => {
    dispose();
    container.remove();
  };
  const card = () => container.querySelector<HTMLElement>('[data-card]');
  const title = () => card()?.querySelector('h2')?.textContent;
  const back = () => card()?.querySelector<HTMLButtonElement>('button[aria-label^="Back to"]') ?? null;
  return { shell, container, card, title, back, model };
}

/** A press as a browser sends it: pointer and mouse down, the focus, pointer and mouse up, the click. */
function click(el: HTMLElement) {
  const init = { bubbles: true, cancelable: true, composed: true, button: 0 };
  el.dispatchEvent(new PointerEvent('pointerdown', init));
  el.dispatchEvent(new MouseEvent('mousedown', init));
  el.focus();
  el.dispatchEvent(new PointerEvent('pointerup', init));
  el.dispatchEvent(new MouseEvent('mouseup', init));
  el.dispatchEvent(new MouseEvent('click', init));
  flush();
}

const button = (root: HTMLElement | null, text: string) =>
  [...(root?.querySelectorAll('button') ?? [])].find((b) => b.textContent?.trim() === text) as HTMLButtonElement;

describe('Back in a card', () => {
  it('a card opened from another shows Back; a press returns to the card it came from, a step at a time', async () => {
    const m = mount((s) => s.show('snapshots'));
    expect(m.title()).toBe('Snapshots');
    // Opened from nothing: no Back.
    expect(m.back()).toBeNull();
    click(button(m.card(), 'Open the step'));
    await microtasks();
    expect(m.card()?.dataset.card).toBe('step');
    expect(m.back()?.getAttribute('aria-label')).toBe('Back to Snapshots');
    click(button(m.card(), 'Canvas settings'));
    await microtasks();
    expect(m.title()).toBe('Canvas settings');
    // Back to the step, named by its view's title: the step's own (its name) went with its view.
    expect(m.back()?.getAttribute('aria-label')).toBe('Back to Step');
    click(m.back()!);
    await microtasks();
    expect(m.card()?.dataset.card).toBe('step');
    expect(m.title()).toBe('Binding site');
    click(m.back()!);
    await microtasks();
    expect(m.card()?.dataset.card).toBe('snapshots');
    expect(m.back()).toBeNull();
    expect(m.shell.back()).toBe(false);
  });

  it('an Alt+← in a text input never goes back; the key the host bound to view.back does, outside a field', async () => {
    const m = mount((s) => {
      s.show('snapshots');
      s.show('step');
    });
    await microtasks();
    const input = m.card()?.querySelector('input') as HTMLInputElement;
    input.focus();
    // ← and ⌥← (a word move on macOS) in a field stay the field's.
    expect(key(input, 'ArrowLeft').defaultPrevented).toBe(false);
    expect(key(input, 'ArrowLeft', { altKey: true }).defaultPrevented).toBe(false);
    expect(key(input, 'ArrowLeft', { altKey: true, shiftKey: true }).defaultPrevented).toBe(false);
    await microtasks();
    expect(m.card()?.dataset.card).toBe('step');
    // The story's binding (its keymap: the shell binds none), outside a field: back.
    const backButton = m.back()!;
    backButton.focus();
    expect(key(backButton, 'ArrowLeft', { altKey: true }).defaultPrevented).toBe(true);
    await microtasks();
    expect(m.card()?.dataset.card).toBe('snapshots');
    // Nowhere to go back to: the command is refused (its reason), the card stays.
    key(m.card()!, 'ArrowLeft', { altKey: true });
    await microtasks();
    expect(m.card()?.dataset.card).toBe('snapshots');
    m.shell.show('step');
    await microtasks();
    key(m.card()!, 'Escape');
    await microtasks();
    expect(m.card()).toBeNull();
    expect(m.shell.card.value).toBeUndefined();
  });

  it('a card already in the chain cuts it there; Back hides when no target remains', async () => {
    const m = mount((s) => {
      s.show('snapshots', { anchor: document.body });
      s.show('step');
      s.show('canvas');
      s.show('snapshots');
    });
    // Snapshots again: the chain cut at it (nothing before it), no anchors kept in it.
    expect(m.shell.card.value?.ref).toBe('snapshots');
    expect(m.shell.card.value?.back).toBeUndefined();
    m.shell.show('step');
    m.shell.show('canvas');
    m.shell.show('step');
    const chain: string[] = [];
    for (let b = m.shell.card.value?.back; b; b = b.back) chain.push(b.ref);
    expect(chain).toEqual(['snapshots']);
    expect(m.shell.card.value?.back?.anchor).toBeUndefined();
    // A target registered again (its old registration gone) is skipped; none left, Back hides.
    m.shell.show('canvas');
    await microtasks();
    expect(m.back()?.getAttribute('aria-label')).toBe('Back to Step');
    m.shell.registerViews([{ ...m.shell.view('step')! }]);
    await microtasks();
    expect(m.back()?.getAttribute('aria-label')).toBe('Back to Snapshots');
    m.shell.registerViews([{ ...m.shell.view('snapshots')! }]);
    await microtasks();
    expect(m.back()).toBeNull();
    expect(m.shell.back()).toBe(false);
    expect(m.shell.card.value?.ref).toBe('canvas');
  });

  it('showing the same card again keeps where it came from; a docked show closes the cards', () => {
    const m = mount((s) => {
      s.show('snapshots');
      s.show('step');
      s.show('step');
    });
    expect(m.shell.card.value?.back?.ref).toBe('snapshots');
    m.shell.show('home');
    expect(m.shell.card.value).toBeUndefined();
  });
});

describe('a reactive view title', () => {
  it("follows the state it is given, in place, and the undo gives the view's own back", async () => {
    const m = mount((s) => {
      s.show('snapshots');
      s.show('step');
    });
    await microtasks();
    const h2 = m.card()?.querySelector('h2') as HTMLElement;
    expect(h2.textContent).toBe('Binding site');
    m.model.name.set('Cluster pocket');
    flush();
    await microtasks();
    // The same heading element, its text changed.
    expect(m.card()?.querySelector('h2')).toBe(h2);
    expect(h2.textContent).toBe('Cluster pocket');
    expect(m.shell.paneTitle('step').value).toBe('Cluster pocket');
    m.model.name.set('  ');
    await microtasks();
    expect(h2.textContent).toBe('Untitled step');
    // The view goes (its card closes): its own title goes with it; the view's name is back.
    m.shell.close('step');
    await microtasks();
    expect(m.shell.paneTitle('step').value).toBe('Step');
  });

  it('the last title set wins; an earlier undo takes nothing back', () => {
    const m = mount(() => {});
    const a = new State('A');
    const undoA = m.shell.setPaneTitle('canvas', a);
    const undoB = m.shell.setPaneTitle('canvas', 'B');
    a.set('A2');
    expect(m.shell.paneTitle('canvas').value).toBe('B');
    undoA();
    expect(m.shell.paneTitle('canvas').value).toBe('B');
    undoB();
    expect(m.shell.paneTitle('canvas').value).toBe('Canvas settings');
  });
});
