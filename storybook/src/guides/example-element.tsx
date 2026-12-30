/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { type Child, defineElements } from '@molstar/ui/dom';
import { UiElement } from '@molstar/ui/elements/ui-element';
import { type Example, ExamplePage } from './example-page.js';

class ExampleElement extends UiElement<Example> {
  static readonly tag = 'example-page';
  protected render(of: Example): Child {
    return <ExamplePage of={of} />;
  }
}

defineElements([ExampleElement]);

export function mountExample(of: Example): HTMLElement {
  const el = document.createElement(ExampleElement.tag) as ExampleElement;
  el.model = of;
  return el;
}
