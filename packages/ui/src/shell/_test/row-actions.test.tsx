/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A row's trailing actions (styles §8.5): a list's rows show them always, a dense tree's rows (`Tree`'s `treeitem`) on
// hover. One rule in `view.module.css`, read from the generated CSS and applied as the page applies it (its top-level
// selector: jsdom cannot parse the nested reveal), then the computed opacity read in both consumers of `ViewRow`.

import { describe, expect, it } from 'vitest';
import { Button } from '../../components/button/button.js';
import { Tree } from '../../components/tree/tree.js';
import { flush, render } from '../../dom/index.js';
import { state } from '../../state.js';
import { styleText } from '../../styles/registry.js';
import { ViewRow } from '../view-frame.js';

describe('a row’s actions (styles §8.5)', () => {
  it('a list’s row shows them always; a tree’s row hides them until hover, a row state shown in both', () => {
    const container = document.createElement('div');
    document.body.append(container);
    const rows = state([{ id: 'a' }]);
    const actions = (name: string) => (
      <>
        <Button variant="ghost" size="xs" icon="trash-2" title={`Remove ${name}`} />
        <Button variant="ghost" size="xs" icon="eye-off" title={`Show ${name}`} rowState />
      </>
    );
    const dispose = render(
      () => (
        <>
          <div class="msui-list">
            <ViewRow icon="scissors" label="Plane 1" trailing={actions('the cut')} />
          </div>
          <Tree
            rows={rows}
            rowKey={(r) => r.id}
            level={() => 0}
            render={() => ({ label: 'Cartoon', icon: 'cartoon', trailing: actions('the row') })}
            aria-label="Scene"
          />
        </>
      ),
      container,
    );
    flush();
    const css = styleText();
    const hidden =
      /\n(\.msui-shell-view-row[^{\n]*\.msui-shell-view-rowTrailing :is\(button[^{]*?) \{\n {2}opacity: 0;/.exec(
        css,
      )![1];
    const style = document.createElement('style');
    style.textContent = `${hidden} { opacity: 0; }`;
    document.head.append(style);
    try {
      const opacity = (title: string) =>
        getComputedStyle(container.querySelector(`button[aria-label="${title}"]`) as HTMLElement).opacity;
      // the list's row: its action shown (the author: "should the controls be always visible?")
      expect(container.querySelector('[role="treeitem"] button[aria-label="Remove the cut"]')).toBeNull();
      expect(opacity('Remove the cut')).not.toBe('0');
      // the tree's row: on hover only
      expect(container.querySelector('[role="treeitem"] button[aria-label="Remove the row"]')).not.toBeNull();
      expect(opacity('Remove the row')).toBe('0');
      // a state of the row shows in both
      expect(opacity('Show the cut')).not.toBe('0');
      expect(opacity('Show the row')).not.toBe('0');
    } finally {
      style.remove();
      dispose();
      container.remove();
    }
  });
});
