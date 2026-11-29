/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it } from 'vitest';
import { render } from '../../../dom/index.js';
import { Icon } from '../../icon/icon.js';
import { Button, OverlayButton } from '../button.js';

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
