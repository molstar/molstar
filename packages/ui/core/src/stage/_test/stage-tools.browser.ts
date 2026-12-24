/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A press a tool claims, in Chromium (stage §3.4), by hand (`pnpm -C packages/ui/core test:browser`): what a Mol* canvas
// turns its camera by (core's `InputObserver`) hears nothing of it, by mouse and by touch; and the story's drawing:
// Escape in mid drag, Space's pan and its tap. The page is `stage-tools.fixture.tsx` (`openFixture`).

import type { CDPSession, Page } from 'playwright';
import { afterAll, beforeAll, beforeEach, describe, expect, it } from 'vitest';
import { type FixturePage, openFixture } from '../../_test/browser-page.js';
import type { StageToolsPage } from './stage-tools.fixture.js';

declare const window: { stageTools: StageToolsPage };

let fixture: FixturePage;
let page: Page;
let cdp: CDPSession;

beforeAll(async () => {
  fixture = await openFixture('stage-tools', 'stage/_test/stage-tools.fixture.tsx', { width: 1100, height: 760 });
  page = fixture.page;
  cdp = await page.context().newCDPSession(page);
});
beforeEach(async () => {
  await page.reload();
  expect(fixture.errors).toEqual([]);
});
afterAll(async () => {
  await fixture?.close();
});

const heard = () => page.evaluate(() => window.stageTools.heard());
const dragged = async (x: number, y: number, button: 'left' | 'right' = 'left') => {
  await page.mouse.move(x, y);
  await page.mouse.down({ button });
  await page.mouse.move(x + 60, y + 20, { steps: 5 });
  await page.mouse.up({ button });
};

describe('what a camera turns by', () => {
  it('by mouse: nothing of a claimed press, its click and its cancel too; the press again with no tool', async () => {
    await dragged(200, 150);
    expect(await heard()).toEqual({ canvas: [], tool: ['move', 'up'] });
    await page.mouse.click(200, 150);
    expect(await heard()).toEqual({ canvas: [], tool: ['click'] });
    await page.mouse.down();
    await page.mouse.move(260, 150, { steps: 3 });
    await page.keyboard.press('Escape');
    await page.mouse.move(320, 150, { steps: 3 });
    await page.mouse.up();
    expect(await heard()).toEqual({ canvas: [], tool: ['move', 'cancel'] });
    await page.evaluate(() => window.stageTools.setTool(false));
    await dragged(200, 150);
    expect((await heard()).canvas).toEqual(['drag', 'end']);
  });

  it('the other buttons stay the canvas’s, and the wheel but while a press is claimed', async () => {
    await dragged(200, 150, 'right');
    expect(await heard()).toEqual({ canvas: ['drag', 'end'], tool: [] });
    await page.mouse.down();
    await page.mouse.wheel(0, 40);
    await page.waitForTimeout(100);
    await page.mouse.up();
    expect(await heard()).toEqual({ canvas: [], tool: ['click'] });
    await page.mouse.wheel(0, 40);
    await page.waitForTimeout(100);
    expect(await heard()).toEqual({ canvas: ['wheel'], tool: [] });
  });

  it('by touch: nothing of a claimed finger; a second one gives the canvas its pinch', async () => {
    await cdp.send('Emulation.setTouchEmulationEnabled', { enabled: true, maxTouchPoints: 2 });
    const touch = (type: 'touchStart' | 'touchMove' | 'touchEnd', ...points: [number, number][]) =>
      cdp.send('Input.dispatchTouchEvent', { type, touchPoints: points.map(([x, y], id) => ({ x, y, id })) });
    await touch('touchStart', [200, 150]);
    for (let i = 1; i <= 6; i++) await touch('touchMove', [200 + i * 12, 150]);
    await touch('touchEnd');
    expect(await heard()).toEqual({ canvas: [], tool: ['move', 'up'] });
    await touch('touchStart', [200, 150]);
    await touch('touchMove', [240, 150]);
    await touch('touchStart', [240, 150], [300, 150]);
    for (let i = 1; i <= 6; i++) await touch('touchMove', [240 - i * 8, 150], [300 + i * 8, 150]);
    await touch('touchEnd');
    const both = await heard();
    expect(both.tool).toEqual(['move', 'cancel']);
    expect(both.canvas).toContain('pinch');
    await page.evaluate(() => window.stageTools.setTool(false));
    await touch('touchStart', [200, 150]);
    for (let i = 1; i <= 6; i++) await touch('touchMove', [200 + i * 12, 150]);
    await touch('touchEnd');
    expect((await heard()).canvas).toContain('drag');
  });
});

describe('the story’s drawing', () => {
  const at = async (dx: number, dy: number) => {
    const r = await page.$eval('#drawing [data-msui-stage-canvas]', (el) => {
      const b = el.getBoundingClientRect();
      return { x: b.left, y: b.top };
    });
    return [r.x + dx, r.y + dy] as const;
  };
  const shapes = () => page.$$eval('#drawing rect', (r) => r.length);
  const pan = () => page.$eval('#drawing svg g', (g) => (g as SVGGElement).style.transform);
  const readout = () => page.textContent('#drawing [data-readout]');
  const tool = () => page.getAttribute('#drawing [data-line-block="tools"] button[aria-pressed="true"]', 'aria-label');

  it('a drag draws and pans nothing; Escape in mid drag leaves nothing, the tool on; the next ends the tool', async () => {
    const [x, y] = await at(400, 200);
    const [before, still] = [await shapes(), await pan()];
    await dragged(x, y);
    expect([await shapes(), await pan()]).toEqual([before + 1, still]);
    await page.mouse.move(x, y + 30);
    await page.mouse.down();
    await page.mouse.move(x + 60, y + 60, { steps: 4 });
    expect(await shapes()).toBe(before + 2);
    await page.keyboard.press('Escape');
    expect(await shapes()).toBe(before + 1);
    await page.mouse.up();
    expect([await tool(), await pan()]).toEqual(['Draw', still]);
    await page.keyboard.press('Escape');
    expect(await tool()).toBe('Select: shape');
  });

  it('Space right after a click on the tool’s button is the canvas’s; on one the keyboard focused, the button’s', async () => {
    const button = page.locator('#drawing button[aria-label="Draw"]');
    await button.evaluate((el) => {
      el.addEventListener('click', () => (el.dataset.clicks = String(Number(el.dataset.clicks ?? 0) + 1)));
    });
    const clicks = async () => Number(await button.getAttribute('data-clicks'));
    const [x, y] = await at(400, 200);
    const before = await shapes();
    // another tool first, then this one by the mouse: the focus stays on its button
    await page.locator('#drawing button[aria-label="Erase"]').click();
    await button.click();
    await page.mouse.move(x, y, { steps: 3 });
    expect(await button.evaluate((el) => document.activeElement === el)).toBe(true);
    await page.keyboard.press(' ');
    expect([await clicks(), await tool()]).toEqual([1, 'Draw']);
    const still = await pan();
    await page.keyboard.down(' ');
    await dragged(x, y);
    await page.keyboard.up(' ');
    expect([await clicks(), await tool(), await shapes()]).toEqual([1, 'Draw', before]);
    expect(await pan()).not.toBe(still);
    await button.click();
    await page.keyboard.press('ArrowRight');
    await page.keyboard.press('ArrowLeft');
    await page.mouse.move(x, y, { steps: 3 });
    expect(await button.evaluate((el) => document.activeElement === el)).toBe(true);
    await page.keyboard.press(' ');
    expect(await clicks()).toBe(3);
  });

  it('Space held, the drag pans and the key runs nothing; tapped, it runs at its release', async () => {
    const [x, y] = await at(400, 200);
    const [before, still] = [await shapes(), await pan()];
    await page.focus('#drawing [data-msui-stage-canvas]');
    await page.keyboard.down(' ');
    await dragged(x, y);
    await page.keyboard.up(' ');
    expect(await shapes()).toBe(before);
    expect(await pan()).not.toBe(still);
    expect(await readout()).toContain('Space pressed 0 times');
    await page.keyboard.down(' ');
    expect(await readout()).toContain('Space pressed 0 times');
    await page.keyboard.up(' ');
    expect(await readout()).toContain('Space pressed 1 times');
  });
});

describe('a tool of an app’s own, the story’s lasso', () => {
  type Point = readonly [number, number];
  const picked = () => page.textContent('#lasso [data-testid="lasso-picked"]');
  const line = () => page.$eval('#lasso [data-msui-tool-drawing] path', (p) => p.getAttribute('d'));
  const width = () => page.$eval('#lasso [data-msui-tool-drawing] path', (p) => Number(p.getAttribute('stroke-width')));
  const pan = () => page.$eval('#lasso svg g', (g) => (g as SVGGElement).style.transform);
  let loop: Point[];
  beforeEach(async () => {
    const r = await page.$eval('#lasso', (el) => {
      (el as HTMLElement).style.visibility = 'visible';
      const b = el.querySelector('[data-msui-stage-canvas]')!.getBoundingClientRect();
      return { x: b.left, y: b.top };
    });
    loop = [
      [30, 60],
      [500, 60],
      [500, 330],
      [30, 330],
      [30, 70],
    ].map(([x, y]) => [r.x + x, r.y + y] as const); // prettier-ignore
  });
  const by: Record<string, (type: 'down' | 'move' | 'up', p: Point, force: number) => Promise<unknown>> = {
    mouse: (type, [x, y]) =>
      type === 'move' ? page.mouse.move(x, y) : page.mouse.move(x, y).then(() => page.mouse[type]()),
    touch: (type, [x, y], force) =>
      cdp.send('Input.dispatchTouchEvent', {
        type: ({ down: 'touchStart', move: 'touchMove', up: 'touchEnd' } as const)[type],
        touchPoints: type === 'up' ? [] : [{ x, y, id: 0, force }],
      }),
    pen: (type, [x, y], force) =>
      cdp.send('Input.dispatchMouseEvent', {
        type: ({ down: 'mousePressed', move: 'mouseMoved', up: 'mouseReleased' } as const)[type],
        x,
        y,
        button: 'left',
        buttons: type === 'up' ? 0 : 1,
        pointerType: 'pen',
        force: type === 'up' ? 0 : force,
      }),
  };

  for (const kind of Object.keys(by))
    it(`by ${kind}: a loop picks and pans nothing; Escape in mid drag leaves nothing`, async () => {
      if (kind === 'touch') await cdp.send('Emulation.setTouchEmulationEnabled', { enabled: true, maxTouchPoints: 1 });
      const [send, still] = [by[kind], await pan()];
      await send('down', loop[0], 0.2);
      for (const p of loop.slice(1)) await send('move', p, 0.8);
      if (kind === 'pen') expect(await width()).toBeCloseTo(1 + 6 * 0.8, 1);
      expect(await line()).toMatch(/^M.*L/);
      await send('up', loop[4], 0);
      const n = Number.parseInt((await picked())!, 10);
      expect(n).toBeGreaterThan(2);
      await send('down', loop[0], 0.5);
      await send('move', loop[2], 0.5);
      await page.keyboard.press('Escape');
      expect(await line()).toBe('');
      await send('up', loop[2], 0);
      expect([await picked(), await pan()]).toEqual([`${n} picked`, still]);
    });

  it('Space held, the canvas pans', async () => {
    const still = await pan();
    await page.focus('#lasso [data-msui-stage-canvas]');
    await page.keyboard.down(' ');
    await dragged(...loop[0]);
    await page.keyboard.up(' ');
    expect([await line(), await picked()]).toEqual(['', '0 picked']);
    expect(await pan()).not.toBe(still);
  });
});
