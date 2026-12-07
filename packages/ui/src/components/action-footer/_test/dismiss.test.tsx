/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A result kept on the footer's row: the info line says it, an `x` ends the info line and clears it, the lesser action
// only while there is a result; both drawn by `shown`. A removal says where the focus goes (dom §7): read after a key.

import { afterEach, describe, expect, it } from 'vitest';
import { render } from '../../../dom/index.js';
import { state } from '../../../state.js';
import { Icon } from '../../icon/icon.js';
import { ActionFooter } from '../action-footer.js';

const disposers: (() => void)[] = [];
afterEach(() => {
  for (const d of disposers.splice(0)) d();
  document.body.innerHTML = '';
});

/** Every queued microtask and the runtime's microtask lane run (a macrotask turn). */
const settle = () => new Promise((r) => setTimeout(r, 0));

/**
 * A key on the focused element as a browser sends it: keydown (keyup for Space), and a button's activation (its click)
 * where the key activates it and no handler prevented it; jsdom sends no activation of its own.
 */
function pressKey(key: 'Enter' | ' ') {
  const target = document.activeElement as HTMLElement;
  const init = { key, bubbles: true, cancelable: true };
  const down = target.dispatchEvent(new KeyboardEvent('keydown', init));
  if (key === 'Enter') {
    if (down && target instanceof HTMLButtonElement) target.click();
    return;
  }
  const up = target.dispatchEvent(new KeyboardEvent('keyup', init));
  if (down && up && target instanceof HTMLButtonElement) target.click();
}

async function mount() {
  const host = document.createElement('div');
  document.body.append(host);
  const kept = state(true);
  const did: string[] = [];
  const info = state('Exported report.csv · 12 kB');
  disposers.push(
    render(
      () => (
        <ActionFooter
          label="Export"
          info={info}
          secondary={{ label: 'Export again', onClick: () => did.push('again'), shown: kept }}
          dismiss={{
            label: 'Clear the result',
            onClick: () => {
              did.push('clear');
              kept.set(false);
              info.set('120 rows');
            },
            shown: kept,
          }}
          onApply={() => did.push('export')}
        />
      ),
      host,
    ),
  );
  await settle();
  const names = () => [...host.querySelectorAll('button')].map((b) => b.getAttribute('aria-label') ?? b.textContent);
  const x = () => host.querySelector<HTMLButtonElement>('[aria-label="Clear the result"]');
  return { host, kept, did, names, x };
}

describe('the info line’s dismiss and a secondary action by `shown`', () => {
  it('while shown: the x ends the info line (named, its tooltip), then the lesser action, then the action', async () => {
    const t = await mount();
    expect(t.names()).toEqual(['Clear the result', 'Export again', 'Export']);
    const x = t.x()!;
    expect(x.previousElementSibling?.textContent).toBe('Exported report.csv · 12 kB');
    expect(x.getAttribute('data-tip')).toBe('Clear the result');
    // Lucide's x: its two strokes, the only content (no text)
    expect(x.querySelector('svg')?.innerHTML).toBe((Icon({ name: 'x' }) as SVGSVGElement).innerHTML);
    expect(x.textContent).toBe('');
  });

  it.each([
    ['Enter', 'Enter'],
    ['Space', ' '],
  ] as const)('%s on the x: it clears, both go, the focus moves to the action', async (_, key) => {
    const t = await mount();
    t.x()!.focus();
    expect(document.activeElement).toBe(t.x());
    pressKey(key);
    await settle();
    expect(t.did).toEqual(['clear']);
    expect(t.names()).toEqual(['Export']);
    expect(t.host.textContent).toContain('120 rows');
    expect(document.activeElement?.textContent).toBe('Export');
    // a result again: both back
    t.kept.set(true);
    await settle();
    expect(t.names()).toEqual(['Clear the result', 'Export again', 'Export']);
  });

  it('without `shown`, a secondary action is drawn as before', async () => {
    const host = document.createElement('div');
    document.body.append(host);
    disposers.push(render(() => <ActionFooter secondary={{ label: 'Copy', onClick: () => {} }} />, host));
    await settle();
    expect(host.querySelector('button')?.textContent).toBe('Copy');
  });
});
