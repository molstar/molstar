// @module-tag heavy

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { mkdtemp, readFile, rm, writeFile } from 'node:fs/promises';
import { tmpdir } from 'node:os';
import { join } from 'node:path';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { findBrowser } from '../browser.js';
import { check } from '../check.js';
import { record } from '../record.js';

// `check` in an installed browser (skipped without one): what it says of pages that are whole and of ones that are not.
// The picture is a stand-in that says what Mol*'s own element says.

const browser = await findBrowser().catch(() => undefined);
const picture = (
  draws: string,
) => `<div id="a" style="width:300px;height:200px"><canvas width="300" height="200"></canvas></div>
<script>const a = document.getElementById('a'); const c = a.firstChild.getContext('2d'); ${draws}
a.molstar = { app: { ready: Promise.resolve({ ok: true }) }, describe: async () => 'structure: 1TUP' }</script>`;
const Rainbow = `for (let i = 0; i < 300; i++) { c.fillStyle = 'hsl(' + i + ' 90% 50%)'; c.fillRect(i, 20, 1, 150) }`;

describe.skipIf(!browser)('check', () => {
  let folder: string;
  beforeAll(async () => void (folder = await mkdtemp(join(tmpdir(), 'molstar-app-check-'))));
  afterAll(() => rm(folder, { recursive: true, force: true }));
  const look = async (html: string, o = {}) => {
    await writeFile(join(folder, 'index.html'), `<!DOCTYPE html>${html}`);
    return check({ page: folder, timeout: 8000, ...o });
  };

  it('a whole page is whole from a disk and from a server, its picture drawn, a screenshot of it', async () => {
    const report = await look(picture(Rainbow), { screenshot: join(folder, 'a.png') });
    expect(report.opened).toMatchObject([
      { from: 'disk', ok: true, shows: ['structure: 1TUP'], drawn: [true], errors: [] },
      { from: 'server', ok: true, drawn: [true] },
    ]);
    expect((await readFile(join(folder, 'a.png'))).subarray(1, 4).toString()).toBe('PNG');
  });

  it('what it asks of the network, what is not beside it and what failed, each with a step', async () => {
    const report = await look(
      `<img src="gone.png">${picture(Rainbow)}<script>fetch('https://db.org/1abc.cif').catch(() => {}); null.x</script>`,
      { from: 'server' },
    );
    expect(report.ok).toBe(false);
    expect(report.opened[0]).toMatchObject({ asked: ['https://db.org/1abc.cif'], missing: ['gone.png'] });
    expect(report.opened[0].errors[0]).toMatch(/TypeError/);
    expect(report.next.join('\n')).toContain(`--data 'https://db.org/1abc.cif'`);
    expect(report.next.join('\n')).toContain('gone.png is not beside the page');
  });

  it('an empty picture is told, though nothing failed', async () => {
    const report = await look(picture(''), { from: 'disk' });
    expect(report.opened[0]).toMatchObject({ ok: false, drawn: [false], errors: [expect.stringContaining('empty')] });
    // what is behind and over a canvas is not in it
    const over = await look(
      `<body style="background:linear-gradient(red,blue)"><canvas style="background:linear-gradient(45deg,lime,navy)"></canvas><p style="margin-top:-90px">Words over it, many of them</p>`,
      { from: 'disk' },
    );
    expect(over.opened[0]).toMatchObject({ ok: false, drawn: [false] });
  });

  it('a picture that is made only when it is pressed: seen after the press, asked for without it', async () => {
    const page = `<div id="a" style="width:300px;height:200px"></div><button>Turn it in 3D</button><script>
      document.querySelector('button').onclick = () => {
        const a = document.getElementById('a'); a.innerHTML = '<canvas width="300" height="200"></canvas>';
        const c = a.firstChild.getContext('2d'); ${Rainbow}
        a.molstar = { app: { ready: Promise.resolve({ ok: true }) }, describe: async () => 'structure: 1TUP' };
      }</script>`;
    const pressed = await look(page, { from: 'disk', press: ['Turn it in 3D'] });
    expect(pressed.opened[0]).toMatchObject({ ok: true, shows: ['structure: 1TUP'], drawn: [true], errors: [] });
    const left = await look(page, { from: 'disk' });
    expect(left.ok).toBe(false);
    expect(left.next.join()).toContain('--press');
  });

  it('ends: a dialog is answered, a script without end is told, a name that is no address is a missing file', async () => {
    const dialog = await look(`<script>alert('hello')</script>${picture(Rainbow)}`, { from: 'disk' });
    expect(dialog.ok).toBe(true);
    const from = Date.now();
    const endless = await look(`${picture(Rainbow)}<script>setTimeout(() => { for (;;); }, 50)</script>`, {
      from: 'disk',
      timeout: 1000,
    });
    expect(endless.opened[0].errors.join()).toContain('did not answer');
    expect(Date.now() - from).toBeLessThan(40_000);
    const odd = await look(`<img src="100%.png">${picture(Rainbow)}`, { from: 'server' });
    expect(odd.opened[0].missing).toEqual(['100%.png']);
  }, 60_000);

  it('a press: the control by its words, a row too, what the picture says then, and a screenshot of it', async () => {
    const page = `${picture(Rainbow)}<button id="s">Show  sticks</button><button id="d" disabled>Later</button>
<table><tr id="r"><td>R175H</td></tr></table><button id="u">Under</button><div id="o">over it</div><button>Idle</button><input id="near" type="range" min="4" max="9">
<style>#u { position: fixed; top: 0; right: 0 } #o { position: fixed; inset: 0 0 auto auto; width: 200px; height: 60px }</style>
<script>let text = 'structure: 1TUP'; a.molstar.describe = async () => text;
s.onclick = () => (text += '\\n  representation: Ball & Stick'); r.onclick = () => (text = 'structure: 1TUP');
near.oninput = () => (text = 'within ' + near.value);</script>`;
    const press = ['show sticks', 'R175H', 'Later', 'Under', 'Nowhere', 'Idle'];
    const report = await look(page, { from: 'disk', press, screenshot: join(folder, 'p.png') });
    const [sticks, row, later, under, nowhere, idle] = report.opened[0].pressed;
    expect(sticks).toMatchObject({ now: ['representation: Ball & Stick'], gone: [] });
    expect(row).toMatchObject({ now: [], gone: ['representation: Ball & Stick'] });
    expect(later.problem).toBe('it is disabled');
    expect(under.problem).toContain('<div id="o">');
    expect(nowhere.problem).toBe('there is none');
    expect(idle).toMatchObject({ now: [], gone: [], looksChanged: false });
    // (what was found drawn is judged before any press)
    expect(report.opened[0]).toMatchObject({ ok: false, drawn: [true], errors: [] });
    expect(report.opened[0].controls).toEqual(['Show sticks', 'Later', 'Under', 'Idle']);
    expect((await readFile(join(folder, 'p-1.png'))).subarray(1, 4).toString()).toBe('PNG');
    const again = await look(page, {
      from: 'disk',
      press: ['show sticks', '#near=8', '#near=12'],
      still: join(folder, 's.webp'),
      width: 390,
    });
    expect(again.opened[0].pressed[1]).toMatchObject({ now: ['within 8'] });
    expect(again.opened[0].pressed[2].problem).toBe('it takes no 12, it is at 9');
    expect((await readFile(join(folder, 's.webp'))).subarray(8, 12).toString()).toBe('WEBP');
  }, 60_000);

  it('a run is recorded: what it reads as it opens and as each button is pressed, not what it sends', async () => {
    await writeFile(join(folder, 'a.csv'), 'a');
    await writeFile(join(folder, 'b.json'), '{}');
    await writeFile(
      join(folder, 'index.html'),
      `<!DOCTYPE html><button id="b">B</button><button id="p">Ask</button><button disabled id="n">No</button>
<script>fetch(['a', 'csv'].join('.')); b.onclick = () => fetch(['b', 'json'].join('.'));
p.onclick = () => fetch('/ask', { method: 'POST' }); n.onclick = () => fetch('n')</script>`,
    );
    const said = await record({ page: folder, timeout: 8000 });
    expect(said.read).toEqual(['./a.csv', './b.json']);
    expect(said.live).toEqual([expect.stringMatching(/ask \(POST\)$/)]);
    expect(said.pressed).toEqual(['B', 'Ask']);
  });
});
