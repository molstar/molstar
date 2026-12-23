/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What a viewer over the shell and the stage asked of them (Struct*'s shell): a card's own width (shell §3.6), a
// focused view claiming Escape before the card closes (shell §4), a window placed at a corner of the main area
// (`cornerRect`, shell §2), and the stage's bottom-row slots (stage §2).

import { afterEach, describe, expect, it } from 'vitest';
import { flush, render } from '../../dom/index.js';
import { Stage } from '../../stage/stage.js';
import { StageModel } from '../../stage/stage-model.js';
import { ownCardWidth } from '../layers-view.js';
import { cornerRect, MinWindow } from '../layout.js';
import { key, microtasks, type Mounted, mountShell, probeView } from './fixture.js';

let m: Mounted | undefined;
afterEach(() => {
  m?.dispose();
  m = undefined;
});

describe("a card's own width", () => {
  it('ownCardWidth: its own, at least the column, at most half the shell; unmeasured, its own', () => {
    expect(ownCardWidth(640, 340, 1400)).toBe(640);
    expect(ownCardWidth(640, 340, 1000)).toBe(500);
    expect(ownCardWidth(640, 340, 500)).toBe(340);
    expect(ownCardWidth(640, 340, 0)).toBe(640);
  });

  it("the card's element takes the computed width as the shell's width changes; one without stays the column's", async () => {
    m = mountShell([
      probeView('scene'),
      probeView('export', { home: 'card', cardWidth: 640 }),
      probeView('canvas', { home: 'card' }),
    ]);
    m.shell.setWidth(1000);
    m.shell.show('export');
    flush();
    await microtasks();
    const card = m.q('[data-card="export"]')!;
    expect(card.style.width).toBe('500px');
    m.shell.setWidth(1600);
    flush();
    expect(card.style.width).toBe('640px');
    m.shell.show('canvas');
    flush();
    await microtasks();
    expect(m.q('[data-card="canvas"]')!.style.width).toBe('');
  });
});

describe('a focused view claims Escape', () => {
  it('while the focus is in a view marked data-msui-escape="own", Escape is the view\'s; the next one closes the card', async () => {
    m = mountShell([probeView('scene'), probeView('pane', { home: 'card' })]);
    m.shell.show('pane');
    flush();
    await microtasks();
    const input = m.q<HTMLInputElement>('[data-card="pane"] [data-input="pane"]')!;
    const box = input.parentElement!;
    box.setAttribute('data-msui-escape', 'own');
    input.focus();
    let seen = 0;
    input.addEventListener('keydown', (e) => {
      if (e.key !== 'Escape') return;
      seen++;
      // the view ends what it was drawing and gives Escape back
      box.removeAttribute('data-msui-escape');
    });
    key(input, 'Escape');
    flush();
    expect(seen).toBe(1);
    expect(m.shell.card.value?.ref).toBe('pane');
    key(input, 'Escape');
    flush();
    expect(m.shell.card.value).toBeUndefined();
  });
});

describe('a window at a corner of the main area', () => {
  it('cornerRect: inset px in from the corner, clamped to the area; the unmeasured area before a size', () => {
    const area = { width: 1000, height: 700 };
    expect(cornerRect(area, { width: 420, height: 480 }, 'top-right', 12)).toEqual({
      x: 568,
      y: 12,
      width: 420,
      height: 480,
    });
    expect(cornerRect(area, { width: 420, height: 480 }, 'bottom-left', 12)).toEqual({
      x: 12,
      y: 208,
      width: 420,
      height: 480,
    });
    // larger than the area: the area wins, at the corner
    expect(cornerRect({ width: 300, height: 200 }, { width: 420, height: 480 }, 'top-right', 12)).toEqual({
      x: 0,
      y: 0,
      width: Math.max(MinWindow.width, 300),
      height: Math.max(MinWindow.height, 200),
    });
    expect(cornerRect({ width: 0, height: 0 }, { width: 400, height: 300 }, 'top-right', 0).x).toBe(800);
  });

  it("a view floated at a corner is placed there (the shell's own window)", () => {
    m = mountShell([probeView('scene'), probeView('plot')]);
    m.shell.setArea(1000, 700);
    m.shell.show('plot', {
      target: { kind: 'float', rect: cornerRect(m.shell.area.value, { width: 420, height: 400 }, 'top-right', 12) },
    });
    flush();
    const w = m.shell.layout.value.windows.find((x) => x.group.views.includes('plot'));
    expect(w?.rect).toEqual({ x: 568, y: 12, width: 420, height: 400 });
  });
});

describe("the stage's bottom row", () => {
  it('slots show in the order they came, the newest last (nearest the toolbar); hidden ones go, shown again come last', () => {
    const model = new StageModel({ empty: false });
    const container = document.createElement('div');
    document.body.append(container);
    const dispose = render(
      () => (
        <Stage
          model={model}
          canvas={<div />}
          corner={<div data-tools="" />}
          row={{ selection: () => <span data-slot="selection" />, frames: () => <span data-slot="frames" /> }}
        />
      ),
      container,
    );
    try {
      const slots = () =>
        [...container.querySelectorAll('[data-msui-stage-row] [data-slot]')].map((e) => e.getAttribute('data-slot'));
      expect(slots()).toEqual([]);
      model.showInRow('frames', true);
      model.showInRow('selection', true);
      flush();
      expect(slots()).toEqual(['frames', 'selection']);
      // the row sits before the toolbar, in the corner
      const row = container.querySelector('[data-msui-stage-row]')!;
      expect(row.nextElementSibling?.querySelector('[data-tools]')).toBeTruthy();
      model.showInRow('frames', false);
      model.showInRow('frames', true);
      model.showInRow('frames', true);
      flush();
      expect(slots()).toEqual(['selection', 'frames']);
    } finally {
      dispose();
      container.remove();
      model.dispose();
    }
  });
});
