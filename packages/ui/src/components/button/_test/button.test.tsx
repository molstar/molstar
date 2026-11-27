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
import { Button } from '../button.js';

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
