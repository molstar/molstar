/** @vitest-environment jsdom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { createElement } from 'react';
import { act } from 'react';
import { createRoot } from 'react-dom/client';
import { BehaviorSubject } from 'rxjs';
import { afterEach, describe, expect, it } from 'vitest';
import type { PluginContext } from '@molstar/plugin/context';
import { LociLabelManager } from '@molstar/plugin/state/manager/loci-label';
import { PluginReactContext } from '@molstar/plugin-ui/base';
import { LociLabels } from '@molstar/plugin-ui/controls';

// The classic UI's hover label (`LociLabels`, plugin-ui's controls): it observes `behaviors.labels.highlight`, so the
// engine's label manager labels every highlight for it, as before the manager left the unobserved ones unlabelled.

(globalThis as typeof globalThis & { IS_REACT_ACT_ENVIRONMENT: boolean }).IS_REACT_ACT_ENVIRONMENT = true;

/** MarkerAction.Highlight (`@molstar/core`'s, not a dependency here). */
const Highlight = 1;

afterEach(() => {
  document.body.innerHTML = '';
});

describe('the classic UI’s hover label', () => {
  it('shows the label of every highlight, and the current one when mounted after a highlight', () => {
    const highlight = new BehaviorSubject<{ labels: ReadonlyArray<string> }>({ labels: [] });
    let mark: ((loci: unknown, action: number, noRender?: boolean) => void) | undefined;
    const plugin = {
      behaviors: { labels: { highlight } },
      managers: { interactivity: { lociHighlights: { addProvider: (fn: typeof mark) => (mark = fn) } } },
    } as unknown as PluginContext;
    const manager = new LociLabelManager(plugin);
    manager.addProvider({
      label: (loci) => `<b>Residue ${(loci as unknown as { elements: number[] }).elements[0]}</b>`,
    });
    const loci = (i: number) => ({ kind: 'data-loci', tag: 't', data: {}, elements: [i] });

    // highlighted before the label is mounted (nobody observing): shown at mount
    mark!({ loci: loci(10) }, Highlight);
    const host = document.createElement('div');
    document.body.appendChild(host);
    const root = createRoot(host);
    act(() =>
      root.render(createElement(PluginReactContext.Provider, { value: plugin as never }, createElement(LociLabels))),
    );
    expect(host.querySelector('.msp-highlight-simple-row')?.innerHTML).toBe('<b>Residue 10</b>');

    // each highlight while mounted: its label, as v5's
    manager.clearProviders();
    manager.addProvider({ label: () => '<b>ALA 11</b>' });
    act(() => mark!({ loci: loci(11) }, Highlight));
    const rows = [...host.querySelectorAll('.msp-highlight-simple-row')].map((e) => e.innerHTML);
    expect(rows).toEqual(['<b>ALA 11</b> <small>|| × 2</small>']);
    act(() => root.unmount());
  });
});
