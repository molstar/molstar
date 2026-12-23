/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import path from 'node:path';
import { State } from '@molstar/core/reactive';
import { afterEach, describe, expect, it } from 'vitest';
import { render } from '../../../dom/index.js';
import { Icon } from '../../icon/icon.js';
import { openMenu } from '../../context-menu/context-menu.js';
import { type ButtonProps, ActionToolbar, Button, OverlayButton } from '../button.js';

afterEach(() => {
  document.body.innerHTML = '';
});

function mount(content: () => Node) {
  const container = document.createElement('div');
  document.body.append(container);
  render(content, container);
  return container.querySelector('button')!;
}

describe("Button's icon", () => {
  it("a registered icon's name is drawn as its Icon, never as text (Settings' Options showed its name)", () => {
    const b = mount(() => <Button icon="sliders-horizontal" title="Options" />);
    expect(b.textContent).toBe('');
    expect(b.querySelector('svg')).not.toBeNull();
    expect(b.getAttribute('aria-label')).toBe('Options');
    expect(b.hasAttribute('data-icon-only')).toBe(true);
  });

  it('a node is drawn as it is', () => {
    const b = mount(() => <Button icon={<Icon name="rotate-ccw" />}>Reset</Button>);
    expect(b.querySelector('svg')).not.toBeNull();
    expect(b.textContent).toBe('Reset');
  });
});

describe('OverlayButton (a control on a drawing, styles §8.5)', () => {
  it("a named, focusable icon chip placed by its caller; its press bubbles (a tooltip layer's hide), its click acts", () => {
    let clicks = 0;
    let pressed = 0;
    const container = document.createElement('div');
    document.body.append(container);
    container.addEventListener('pointerdown', () => pressed++);
    render(
      () => <OverlayButton label="Clear the box" style="left: 10px; top: 4px" onClick={() => clicks++} />,
      container,
    );
    const b = container.querySelector('button')!;
    expect(b.getAttribute('aria-label')).toBe('Clear the box');
    expect(b.getAttribute('data-tip')).toBe('Clear the box');
    expect(b.getAttribute('type')).toBe('button');
    expect(b.querySelector('svg')).not.toBeNull();
    expect(b.style.left).toBe('10px');
    b.focus();
    expect(document.activeElement).toBe(b);
    // not swallowed: the tooltip layer hides on the root's pointerdown (tooltip.ts); the drawing's own listeners are
    // kept off by placing it beside the drawing, not by stopping the press
    b.dispatchEvent(new MouseEvent('pointerdown', { bubbles: true }));
    expect(pressed).toBe(1);
    b.click();
    expect(clicks).toBe(1);
  });
});

describe("Button's reason (an action that cannot run now)", () => {
  it('greyed but focusable: aria-disabled, the reason its tooltip and description, a press does nothing', () => {
    const reason = new State<string | undefined>('Select something first');
    let ran = 0;
    const b = mount(() => <Button icon="focus" title="Focus" reason={reason} onClick={() => ran++} />);
    expect(b.disabled).toBe(false);
    expect(b.getAttribute('aria-disabled')).toBe('true');
    expect(b.dataset.tip).toBe('Select something first');
    expect(b.getAttribute('aria-description')).toBe('Select something first');
    b.click();
    expect(ran).toBe(0);
    reason.set(undefined);
    expect(b.hasAttribute('aria-disabled')).toBe(false);
    expect(b.dataset.tip).toBe('Focus');
    b.click();
    expect(ran).toBe(1);
  });
});

// Consumers: Selection's summary actions and Measure's kinds (the struct viewer's selection-view tests).
describe('ActionToolbar', () => {
  it('one toolbar: plain actions icon buttons named by their verb, menus a short label and a chevron, groups marked', () => {
    let pressed = '';
    const container = document.createElement('div');
    document.body.append(container);
    render(
      () => (
        <ActionToolbar
          label="Selection actions"
          actions={[
            { id: 'focus', label: 'Focus', icon: 'focus', run: () => (pressed = 'focus') },
            { id: 'all', label: 'Select all', icon: 'scan', groupStart: true, run: () => (pressed = 'all') },
            {
              id: 'expand',
              label: 'Expand to',
              short: 'Expand',
              icon: 'maximize',
              menu: true,
              reason: 'Select something first',
              run: () => (pressed = 'expand'),
            },
          ]}
        />
      ),
      container,
    );
    const bar = container.querySelector('[role="toolbar"]')!;
    expect(bar.getAttribute('aria-label')).toBe('Selection actions');
    const [focus, all, expand] = [...bar.querySelectorAll('button')];
    expect(focus.getAttribute('aria-label')).toBe('Focus');
    expect(focus.hasAttribute('data-icon-tool')).toBe(true);
    expect(focus.querySelector('svg')).not.toBeNull();
    expect(all.hasAttribute('data-group-start')).toBe(true);
    expect(expand.getAttribute('aria-haspopup')).toBe('menu');
    expect(expand.textContent?.trim()).toBe('Expand');
    expect(expand.getAttribute('aria-label')).toBe('Expand to');
    expect(expand.getAttribute('aria-disabled')).toBe('true');
    expand.click();
    expect(pressed).toBe('');
    all.click();
    expect(pressed).toBe('all');
  });
});

// its consumers: ActionToolbar's actions with a reason (Selection's Clear, Clipping's Cut them again) in every variant
describe('a button with a reason (aria-disabled) has no hover or press look in any variant', () => {
  const css = readFileSync(path.resolve(import.meta.dirname, '../_generated/button.module.css.ts'), 'utf8');
  it('every hover and press rule of a variant skips it (a ghost never fills, a danger never turns red)', () => {
    const rules = css.match(/:(hover|active):not\([^)]*\)/g) ?? [];
    expect(rules.length).toBeGreaterThanOrEqual(5);
    for (const r of rules) expect(r).toContain('[aria-disabled="true"]');
  });
});

// its consumers: Selection's Expand to and Around (ActionToolbar menu actions on the shared menu)
describe('a menu action says whether its menu is open', () => {
  it('aria-expanded false, true while its menu (the shared one, anchored to it) is open, false again', () => {
    const root = document.createElement('div');
    document.body.append(root);
    render(
      () => (
        <ActionToolbar
          label="Actions"
          actions={[
            {
              id: 'expand',
              label: 'Expand to',
              icon: 'chevron-down',
              menu: true,
              run: (at) => {
                openMenu({ below: at! }, [{ id: 'a', label: 'A', run: () => {} }], { root });
              },
            },
          ]}
        />
      ),
      root,
    );
    const b = root.querySelector<HTMLButtonElement>('[data-action="expand"]')!;
    expect(b.getAttribute('aria-expanded')).toBe('false');
    b.click();
    expect(b.getAttribute('aria-expanded')).toBe('true');
    document.querySelector<HTMLElement>('[role="menuitem"]')!.click();
    expect(b.getAttribute('aria-expanded')).toBe('false');
    root.remove();
  });
});

describe('the app’s data-* attributes', () => {
  it('Button writes them; a reactive one is followed, undefined removes it; its own stay its', () => {
    const key = new State<string | undefined>('first');
    const b = mount(() => <Button title="Run" icon="play" data-testid="run" data-key={key} data-tip="ignored" />);
    expect(b.getAttribute('data-testid')).toBe('run');
    expect(b.getAttribute('data-key')).toBe('first');
    // its own tip is its title's
    expect(b.getAttribute('data-tip')).toBe('Run');
    key.set('second');
    expect(b.getAttribute('data-key')).toBe('second');
    key.set(undefined);
    expect(b.hasAttribute('data-key')).toBe(false);
    key.set('back');
    expect(b.getAttribute('data-key')).toBe('back');
  });

  it('OverlayButton writes them, a reactive one followed', () => {
    const at = new State<string | undefined>('corner');
    const b = mount(() => <OverlayButton label="Remove" data-box="3" data-at={at} />);
    expect(b.getAttribute('data-box')).toBe('3');
    expect(b.getAttribute('data-at')).toBe('corner');
    at.set(undefined);
    expect(b.hasAttribute('data-at')).toBe(false);
  });

  it('an ActionToolbar item writes them on its button; data-action stays the toolbar’s', () => {
    const kind = new State<string | undefined>('a');
    const container = document.createElement('div');
    document.body.append(container);
    render(
      () => (
        <ActionToolbar
          label="Actions"
          actions={[{ id: 'cut', label: 'Cut', icon: 'scissors', run() {}, 'data-kind': kind, 'data-action': 'mine' }]}
        />
      ),
      container,
    );
    const b = container.querySelector('button')!;
    expect(b.getAttribute('data-kind')).toBe('a');
    expect(b.dataset.action).toBe('cut');
    kind.set('b');
    expect(b.getAttribute('data-kind')).toBe('b');
    kind.set(undefined);
    expect(b.hasAttribute('data-kind')).toBe(false);
  });
});

it('takes no reason, state or key beside an action: they are the action\u2019s (action §4)', () => {
  const action = { label: 'Go', run: () => {} };
  const refused: ButtonProps[] = [
    // @ts-expect-error the action's
    { action, reason: 'No' },
    // @ts-expect-error the action's
    { action, pressed: true },
    // @ts-expect-error the action's
    { action, 'aria-keyshortcuts': 'K' },
    // @ts-expect-error an action's
    { labelled: true },
  ];
  expect(refused).toHaveLength(4);
});
