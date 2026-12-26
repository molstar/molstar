/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// core's `MaxDrawingWeight` in a browser: a drawing that weighs just less, whichever way it multiplies, is drawn while
// the page still answers. Each in a Chromium of its own, killed after 20 s with all its processes: one that does not
// answer cannot be closed.

import { spawn } from 'node:child_process';
import { mkdtempSync, rmSync, writeFileSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { join } from 'node:path';
import { pathToFileURL } from 'node:url';
import { drawingWeight, MaxDrawingWeight } from '@molstar/core/util/drawing-weight';
import { afterAll, describe, expect, it } from 'vitest';
import { browserPath } from '../../../_test/browser-page.js';

const Limit = 20_000;
const out = mkdtempSync(join(tmpdir(), 'msui-drawing-'));
afterAll(() => rmSync(out, { recursive: true, force: true }));

/** How long a Chromium takes from its start to a picture of a page with the drawing; undefined: killed. */
function timeOf(name: string, svg: string): Promise<number | undefined> {
  const page = join(out, `${name}.html`);
  const src = `data:image/svg+xml;base64,${Buffer.from(svg).toString('base64')}`;
  writeFileSync(page, `<!doctype html><img width="600" height="400" src="${src}">`);
  const start = performance.now();
  return new Promise((done, fail) => {
    const child = spawn(
      browserPath(),
      [
        '--headless',
        `--user-data-dir=${join(out, name)}`,
        `--screenshot=${join(out, name)}.png`,
        pathToFileURL(page).href,
      ],
      { detached: true, stdio: 'ignore' },
    );
    let isKilled = false;
    const timer = setTimeout(() => {
      isKilled = true;
      process.kill(-child.pid!, 'SIGKILL');
    }, Limit);
    child.on('error', fail);
    child.on('exit', () => {
      clearTimeout(timer);
      done(isKilled ? undefined : performance.now() - start);
    });
  });
}

const svg = (body: string) => `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 600 400">${body}</svg>`;
const Path = '<path d="M10 10L90 90L10 90Z"/>';
/** Levels that each name the one below `n` times, as many as weigh less than `most`. */
function tower(most: number, wrap: (id: string, s: string) => string, link: (id: string) => string, n = 10): string {
  let last = '';
  for (let levels = 1; levels < 30; levels++) {
    let body = '';
    for (let i = 0; i < levels; i++) body += wrap(`l${i}`, i ? link(`l${i - 1}`).repeat(n) : Path.repeat(n));
    const now = svg(body + link(`l${levels - 1}`));
    const w = drawingWeight(now);
    if (typeof w === 'string') throw new Error(w);
    if (w.weight > most) return last;
    last = now;
  }
  return last;
}
const Area = 'x="0" y="0" width="100" height="100"';
const Ways: Record<string, (most: number) => string> = {
  use: (m) =>
    tower(
      m,
      (id, s) => `<g id="${id}">${s}</g>`,
      (id) => `<use href="#${id}"/>`,
      3,
    ),
  pattern: (m) =>
    tower(
      m,
      (id, s) => `<pattern id="${id}" ${Area} patternUnits="userSpaceOnUse">${s}</pattern>`,
      (id) => `<rect ${Area} fill="url(#${id})"/>`,
      3,
    ),
  marker: (m) =>
    tower(
      m,
      (id, s) => `<marker id="${id}" markerWidth="9" markerHeight="9">${s}</marker>`,
      (id) => `<path d="M9 9L50 50" stroke="red" marker-start="url(#${id})"/>`,
      3,
    ),
  mask: (m) =>
    tower(
      m,
      (id, s) => `<mask id="${id}" ${Area} maskUnits="userSpaceOnUse">${s}</mask>`,
      (id) => `<rect ${Area} fill="#fff" mask="url(#${id})"/>`,
      3,
    ),
  filter: (m) =>
    svg(
      `<filter id="f">${'<feTurbulence baseFrequency="0.1"/><feGaussianBlur stdDeviation="9"/>'.repeat(5)}</filter>${'<rect width="600" height="400" filter="url(#f)"/>'.repeat(m / 600)}`,
    ),
  plain: (m) => svg('<rect width="600" height="400" fill="red" opacity="0.1"/>'.repeat(m - 2)),
};

describe('a drawing that weighs as much as is shown', () => {
  it('is drawn within seconds', async () => {
    const least = (await timeOf('empty', svg('')))!;
    for (const [name, make] of Object.entries(Ways)) {
      const drawing = make(MaxDrawingWeight);
      const { weight } = drawingWeight(drawing) as { weight: number };
      const ms = await timeOf(name, drawing);
      console.log(`${name}: weight ${Math.round(weight)}, ${drawing.length} bytes, ${ms && Math.round(ms - least)} ms`);
      expect(ms, name).toBeDefined();
      expect(ms! - least, name).toBeLessThan(5000);
    }
  });
});
