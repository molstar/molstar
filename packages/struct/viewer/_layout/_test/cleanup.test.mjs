/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// @module-tag heavy

// The layout check leaves nothing running, however it ends: no story matched, a throw, a SIGTERM mid-page. Chrome is
// found by the run's pid on its command line (`--molstar-layout-check=<pid>`). Runs the installed Chrome (as the check
// does): skipped without it.

import { execFileSync, spawn } from 'node:child_process';
import fs from 'node:fs';
import os from 'node:os';
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';

const check = path.resolve(path.dirname(fileURLToPath(import.meta.url)), '../check.mjs');
/** The installed Chrome (`channel: 'chrome'`) where it usually is. */
const hasChrome = [
  '/Applications/Google Chrome.app/Contents/MacOS/Google Chrome',
  '/opt/google/chrome/chrome',
  '/usr/bin/google-chrome',
].some((p) => fs.existsSync(p));

/** A Storybook of one story that never settles (its DOM changes every 50 ms) and has no settle of its own. */
function storybook(index) {
  const dir = fs.mkdtempSync(path.join(os.tmpdir(), 'layout-cleanup-'));
  fs.writeFileSync(path.join(dir, 'index.json'), index);
  fs.writeFileSync(
    path.join(dir, 'iframe.html'),
    '<!doctype html><html><body><div id="x"></div><script>let n = 0; setInterval(() => { document.getElementById("x").textContent = String(n++); }, 50);</script></body></html>',
  );
  return dir;
}
const OneStory = JSON.stringify({ entries: { a: { type: 'story', id: 'struct-viewer-cleanup--hangs' } } });

/** Runs the check on `dir`; `during(child)`, when given, is called 4 s in (Chrome is up, the story being laid out). */
function run(dir, extra = [], during) {
  return new Promise((resolve) => {
    const child = spawn(process.execPath, [check, '--storybook', dir, '--no-fixtures', '--rtl', 'none', ...extra], {
      stdio: ['ignore', 'pipe', 'pipe'],
    });
    let out = '';
    child.stdout.on('data', (d) => (out += d));
    child.stderr.on('data', (d) => (out += d));
    const timer = during && setTimeout(() => during(child), 4000);
    child.on('exit', (code, signal) => {
      clearTimeout(timer);
      resolve({ pid: child.pid, code, signal, out });
    });
  });
}

function chromeOf(pid) {
  const ps = execFileSync('ps', ['-ax', '-o', 'command'], { encoding: 'utf8' });
  return ps.split('\n').filter((l) => l.includes(`--molstar-layout-check=${pid}`));
}

describe.skipIf(!hasChrome)('the layout check leaves nothing running', () => {
  const dirs = [];
  beforeAll(() => {
    dirs.push(storybook(OneStory), storybook('{ not json'));
  });
  afterAll(() => {
    for (const d of dirs) fs.rmSync(d, { recursive: true, force: true });
  });

  it('fails when no story matches, its browser closed', { timeout: 60000 }, async () => {
    const r = await run(dirs[0], ['--filter', 'no-such-story']);
    expect(r.code).toBe(1);
    expect(r.out).toContain('no story matches');
    expect(chromeOf(r.pid)).toEqual([]);
  });

  it('a throw (an unreadable index) closes the browser and exits 1', { timeout: 60000 }, async () => {
    const r = await run(dirs[1]);
    expect(r.code).toBe(1);
    expect(r.out).toMatch(/JSON/);
    expect(chromeOf(r.pid)).toEqual([]);
  });

  it('SIGTERM while a page is measured closes the browser and the server', { timeout: 60000 }, async () => {
    let seen = [];
    const r = await run(dirs[0], ['--widths', '390', '--themes', 'light'], (child) => {
      seen = chromeOf(child.pid);
      child.kill('SIGTERM');
    });
    // Chrome was running when the signal came
    expect(seen.length).toBeGreaterThan(0);
    expect(r.code).toBe(143);
    expect(r.out).toContain('SIGTERM');
    expect(chromeOf(r.pid)).toEqual([]);
  });
});
