/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// @module-tag heavy

import { chromium } from 'playwright';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { render } from '../../../dom/index.js';
import { ViewRow } from '../../../shell/view-frame.js';
import { styleText } from '../../../styles/registry.js';
import '../../../styles/base.js';
import { PlaybackBar } from '../playback.js';
import { ReferenceStory } from '../bar-model.js';
import type { PositionFormat } from '../timeline-model.js';
import { Durationless, Timeline, type TimelineModel } from '../timeline-model.js';
import { TimelineRow } from '../timeline-row.js';

// The playback parts within their boxes (playback §3, §4), read in a laid-out page: the components' own markup and CSS
// in Chromium, since jsdom lays nothing out. A part's box holds everything it draws: nothing lines out of it, nothing
// is cut by it. The bar's widths start at 240, its least with every part (a narrower container takes `compact`).

let browser: import('playwright').Browser;
beforeAll(async () => {
  // Playwright's own Chromium where installed, else the system's Chrome.
  browser = await chromium.launch().catch(() => chromium.launch({ channel: 'chrome' }));
});
afterAll(async () => {
  await browser?.close();
});

/** The markup `content` renders, as a string (jsdom is only the renderer). */
function markup(content: () => Node): string {
  const el = document.createElement('div');
  document.body.append(el);
  const dispose = render(content, el);
  const html = el.innerHTML;
  dispose();
  el.remove();
  return html;
}

interface Fit {
  /** The box's own width, and how wide what it holds runs. */
  width: number;
  scroll: number;
  /** What lies outside the box's edges (a box never clipped by it: its part is drawn past it). */
  outside: string[];
  parts: string;
  /** The speed control's width (-1: none in the row). */
  speed: number;
}

/** Lays `html` out in a column `width` wide, and reads the box `selector` names. */
async function fit(html: string, width: number, selector: string): Promise<Fit> {
  const page = await browser.newPage({ viewport: { width: width + 40, height: 300 } });
  try {
    await page.setContent(
      `<!doctype html><style>${styleText()}</style><body style="margin:0"><div style="width:${width}px">${html}</div>`,
    );
    return await page.evaluate((sel) => {
      const box = document.querySelector<HTMLElement>(sel)!;
      const r = box.getBoundingClientRect();
      const outside: string[] = [];
      for (const el of box.querySelectorAll<HTMLElement>('*')) {
        const b = el.getBoundingClientRect();
        if (b.width === 0 || el.closest('svg') !== (el.tagName === 'svg' ? el : null)) continue;
        if (b.right > r.right + 0.5 || b.left < r.left - 0.5)
          outside.push(
            `${el.tagName.toLowerCase()}.${String((el.className as unknown as { baseVal?: string }).baseVal ?? el.className)}`,
          );
      }
      const parts = [...box.querySelectorAll<HTMLElement>('[data-row] > *, section > *')]
        .map(
          (k) =>
            `${String(k.className).replace('msui-playback-', '').split(' ')[0]} ${k.getBoundingClientRect().width.toFixed(1)}`,
        )
        .join(', ');
      const speed = box.querySelector('button[aria-label=Speed]')?.getBoundingClientRect().width ?? -1;
      return { width: r.width, scroll: box.scrollWidth, outside, parts, speed };
    }, selector);
  } finally {
    await page.close();
  }
}

const Widths = [180, 190, 200, 210, 220, 240, 260, 320, 480];

describe('a timeline row in a row’s content (a tree row’s text column)', () => {
  const models: [string, () => TimelineModel][] = [
    ['timed', () => new Timeline({ duration: 4, speeds: [0.5, 1, 2] })],
    ['timed, no speed', () => new Timeline({ duration: 4 })],
    ['counted', () => new Timeline({ count: 120, speeds: [0.5, 1, 2] })],
    ['durationless', () => new Durationless({ speeds: [1, 2] })],
  ];
  for (const [name, make] of models)
    for (const width of Widths)
      it(`${name}, in a ${width} px column: nothing past its box`, { tags: ['heavy'] }, async () => {
        const model = make();
        const html = markup(() => (
          <ViewRow label="Lane" content={<TimelineRow model={model} label="Transition" lead={false} />} />
        ));
        const f = await fit(html, width, '[aria-label=Lane]');
        expect(f.scroll, `the content runs ${f.scroll} px in a ${f.width} px box: ${f.parts}`).toBeLessThanOrEqual(
          Math.ceil(f.width),
        );
        expect(f.outside).toEqual([]);
        // a control that is there acts: reachable at every width, never removed to make room
        if (model.speeds?.length) expect(f.speed, 'the speed control has no box').toBeGreaterThan(8);
      });

  it('a longer position (an app’s format) is still within its box', { tags: ['heavy'] }, async () => {
    const format: PositionFormat = (p, unit) => (unit === 'seconds' ? `${(p * 1000).toFixed(2)} ps` : String(p));
    const model = new Timeline({ duration: 400, speeds: [1, 2] });
    const html = markup(() => (
      <ViewRow label="Lane" content={<TimelineRow model={model} format={format} lead={false} />} />
    ));
    const f = await fit(html, 200, '[aria-label=Lane]');
    expect(f.scroll).toBeLessThanOrEqual(Math.ceil(f.width));
    expect(f.outside).toEqual([]);
  });
});

describe('the playback bar in its container', () => {
  const bars: [string, (story: ReferenceStory) => Node][] = [
    ['steps and a clip', (story) => <PlaybackBar sequence={story.sequence} clip={story.clip} />],
    ['compact', (story) => <PlaybackBar sequence={story.sequence} clip={story.clip} layout="compact" />],
    ['inline', (story) => <PlaybackBar sequence={story.sequence} clip={story.clip} variant="inline" />],
    ['folded', (story) => <PlaybackBar sequence={story.sequence} clip={story.clip} foldable />],
    ['unfolded', (story) => <PlaybackBar sequence={story.sequence} clip={story.clip} foldable expanded />],
    ['frames', (story) => <PlaybackBar sequence={story.sequence} frames />],
  ];
  for (const [name, bar] of bars)
    for (const width of [240, 260, 280, 320, 360, 520]) {
      it(`${name}, in ${width} px: nothing past its box`, { tags: ['heavy'] }, async () => {
        const story = new ReferenceStory({
          steps: [{ title: 'Overview' }, { title: 'Opening', clip: 2, autoplay: false }, { title: 'Spin' }],
        });
        story.goTo(1);
        const html = markup(() => bar(story));
        story.dispose();
        const f = await fit(html, width, 'section');
        expect(f.scroll, `the bar runs ${f.scroll} px in a ${f.width} px box: ${f.parts}`).toBeLessThanOrEqual(
          Math.ceil(f.width),
        );
        expect(f.outside).toEqual([]);
      });
    }
});
