/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A file kept on the footer's row: the info line says it, an `x` ends the info line and clears it, the lesser action
// (Save again) only while there is something; both drawn by `shown`.

import { afterEach, describe, expect, it } from 'vitest';
import { flush, render } from '../../../dom/index.js';
import { state } from '../../../state.js';
import { Icon } from '../../icon/icon.js';
import { ActionFooter } from '../action-footer.js';

const disposers: (() => void)[] = [];
afterEach(() => {
  for (const d of disposers.splice(0)) d();
  document.body.innerHTML = '';
});

function mount() {
  const host = document.createElement('div');
  document.body.append(host);
  const saved = state(true);
  const did: string[] = [];
  const info = state('Saved 1tqn_spin.mp4 · 0.9 MB');
  disposers.push(
    render(
      () => (
        <ActionFooter
          label="Render"
          info={info}
          secondary={{ label: 'Save again', onClick: () => did.push('save'), shown: saved }}
          dismiss={{
            label: 'Clear the file',
            onClick: () => {
              did.push('clear');
              saved.set(false);
              info.set('1288 × 720 · 120 frames · 4.0 s');
            },
            shown: saved,
          }}
          onApply={() => did.push('render')}
        />
      ),
      host,
    ),
  );
  flush();
  const names = () => [...host.querySelectorAll('button')].map((b) => b.getAttribute('aria-label') ?? b.textContent);
  return { host, saved, did, names };
}

describe('the info line’s dismiss and a secondary action by `shown`', () => {
  it('while shown: the x ends the info line (named, its tooltip), then Save again, then the action', () => {
    const t = mount();
    expect(t.names()).toEqual(['Clear the file', 'Save again', 'Render']);
    const x = t.host.querySelector<HTMLButtonElement>('[aria-label="Clear the file"]')!;
    expect(x.previousElementSibling?.textContent).toBe('Saved 1tqn_spin.mp4 · 0.9 MB');
    expect(x.getAttribute('data-tip')).toBe('Clear the file');
    // Lucide's x: its two strokes, the only content (no text)
    expect(x.querySelector('svg')?.innerHTML).toBe((Icon({ name: 'x' }) as SVGSVGElement).innerHTML);
    expect(x.textContent).toBe('');
    t.host.querySelector<HTMLButtonElement>('button:nth-of-type(2)')!.click();
    expect(t.did).toEqual(['save']);
  });

  it('pressed: it clears, both go, the focus it had moves to the action', async () => {
    const t = mount();
    const x = t.host.querySelector<HTMLButtonElement>('[aria-label="Clear the file"]')!;
    x.focus();
    x.click();
    flush();
    await Promise.resolve();
    expect(t.did).toEqual(['clear']);
    expect(t.names()).toEqual(['Render']);
    expect(t.host.textContent).toContain('1288 × 720');
    expect(document.activeElement?.textContent).toBe('Render');
    // a file again: both back
    t.saved.set(true);
    flush();
    expect(t.names()).toEqual(['Clear the file', 'Save again', 'Render']);
  });

  it('without `shown`, a secondary action is drawn as before', () => {
    const host = document.createElement('div');
    document.body.append(host);
    disposers.push(render(() => <ActionFooter secondary={{ label: 'Copy', onClick: () => {} }} />, host));
    flush();
    expect(host.querySelector('button')?.textContent).toBe('Copy');
  });
});
