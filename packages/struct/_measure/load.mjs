/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The first load of the Struct* app, measured (viewer › The app › The start): its production build served on this
// machine the way GitHub Pages serves it (HTTP/2, gzip 6, `max-age=600`, weak etags) and opened in Playwright's own
// Chromium, headless, with a set latency, bandwidth and CPU. Nothing beyond the machine is reached.
//
//   node packages/struct/_measure/load.mjs [--build] [--profile edge,fast4g] [--runs 5] [--visit cold] [--waterfall]
//
//   --build      builds the app first (else `apps/struct-viewer/build` as it is; a development build is refused)
//   --dir        another build's folder: a kept one, to compare
//   --profile    `local` (no latency), `edge` (130 ms a request: the CDN's edge without the files), `fast4g` (Chrome's
//                preset: 165 ms, 8.1 Mbit/s); several with commas
//   --cpu        the CPU slowed down as many times (default 1)
//   --visit      `cold` (default: an empty cache), `warm` (again, the cache fresh), `back` (again after the ten minutes: every
//                file asked whether it changed)
//   --query      the page's query (`?graphics-backend=webgl`)
//   --runs       runs kept, one more made and dropped first; the figures are medians
//   --waterfall  every file asked for before ready, not only the waves
//   --json       the results as JSON
//
// What it prints, in ms from the navigation: `paint` the first paint, `start` the app's code evaluated, `plugin` the plugin
// made, `shell` the viewer in the page, `ready` its canvas attached (a build that waited for it: `struct-viewer:ready`),
// `gone` the splash removed. A wave is a
// request made after one of the wave before it was in: the round trips one after another, the page itself wave 0. They
// are counted with a latency only (without one, files of one burst end before others of it start). The size is on the
// wire, headers too, of what was in before ready.

import { execFileSync, spawnSync } from 'node:child_process';
import { createHash, X509Certificate } from 'node:crypto';
import fs from 'node:fs';
import http2 from 'node:http2';
import os from 'node:os';
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import { parseArgs } from 'node:util';
import { gzipSync } from 'node:zlib';
import { chromium } from 'playwright';

const root = path.resolve(path.dirname(fileURLToPath(import.meta.url)), '../../..');

const { values: args } = parseArgs({
  options: {
    build: { type: 'boolean', default: false },
    dir: { type: 'string', default: path.join(root, 'apps/struct-viewer/build') },
    profile: { type: 'string', default: 'edge,fast4g' },
    cpu: { type: 'string', default: '1' },
    visit: { type: 'string', default: 'cold' },
    query: { type: 'string', default: '' },
    runs: { type: 'string', default: '5' },
    waterfall: { type: 'boolean', default: false },
    json: { type: 'boolean', default: false },
  },
});

/** Latency in ms a request, bytes a second (-1: no limit). */
const Profiles = {
  local: { latency: 0, down: -1, up: -1 },
  edge: { latency: 130, down: -1, up: -1 },
  fast4g: { latency: 165, down: (9_000_000 / 8) * 0.9, up: (1_500_000 / 8) * 0.9 },
};
const profiles = args.profile.split(',');
for (const p of profiles)
  if (!Profiles[p]) throw new Error(`--profile ${p}: one of ${Object.keys(Profiles).join(', ')}`);
if (!['cold', 'warm', 'back'].includes(args.visit)) throw new Error(`--visit ${args.visit}: cold, warm or back`);
const runs = Number(args.runs);
const cpu = Number(args.cpu);
if (!(runs >= 1)) throw new Error(`--runs ${args.runs}: a number, 1 or more`);
if (!(cpu >= 1)) throw new Error(`--cpu ${args.cpu}: a number, 1 or more`);

const Marks = ['paint', 'start', 'plugin', 'shell', 'ready', 'gone'];

if (args.build) {
  const r = spawnSync(process.execPath, ['scripts/esbuild/app.mjs', 'apps/struct-viewer', '--prd'], {
    cwd: root,
    stdio: args.json ? ['ignore', 'ignore', 'inherit'] : 'inherit',
  });
  if (r.status !== 0) process.exit(r.status ?? 1);
}
const dir = path.resolve(args.dir);
const entry = path.join(dir, 'index.js');
if (!fs.existsSync(entry)) throw new Error(`No build in ${dir}: run with --build`);
// a production entry is a few long lines of imports
if (fs.readFileSync(entry, 'utf8').split('\n').length > 500)
  throw new Error(`${dir} is a development build: run with --build`);

const Types = {
  '.html': 'text/html; charset=utf-8',
  '.js': 'application/javascript; charset=utf-8',
  '.css': 'text/css; charset=utf-8',
  '.json': 'application/json; charset=utf-8',
  '.svg': 'image/svg+xml',
  '.png': 'image/png',
  '.jpg': 'image/jpeg',
  '.ico': 'image/vnd.microsoft.icon',
};
const Compressed = new Set(['.html', '.js', '.css', '.json', '.svg']);

/** A key and a certificate of this run's own, in a folder removed with it. */
function certificate() {
  const temp = fs.mkdtempSync(path.join(os.tmpdir(), 'struct-load-'));
  try {
    const at = (name) => path.join(temp, name);
    const subject = ['-subj', '/CN=localhost', '-addext', 'subjectAltName=DNS:localhost,IP:127.0.0.1'];
    execFileSync(
      'openssl',
      [
        'req',
        '-x509',
        '-newkey',
        'rsa:2048',
        '-nodes',
        '-days',
        '2',
        '-keyout',
        at('key'),
        '-out',
        at('cert'),
        ...subject,
      ],
      { stdio: 'ignore' },
    );
    return { key: fs.readFileSync(at('key')), cert: fs.readFileSync(at('cert')) };
  } catch (e) {
    throw new Error(`HTTP/2 needs a certificate and \`openssl\` made none: ${e.message}`);
  } finally {
    fs.rmSync(temp, { recursive: true, force: true });
  }
}

/** The build served as Pages serves it; `stale`: what the browser kept is asked about again. */
async function serve({ key, cert }) {
  const files = new Map();
  const read = (name) => {
    let f = files.get(name);
    if (!f) {
      const ext = path.extname(name);
      const body = fs.readFileSync(name);
      const gzip = Compressed.has(ext);
      f = {
        body: gzip ? gzipSync(body, { level: 6 }) : body,
        type: Types[ext] ?? 'application/octet-stream',
        etag: `W/"${createHash('sha1').update(body).digest('hex').slice(0, 16)}"`,
        gzip,
      };
      files.set(name, f);
    }
    return f;
  };
  const state = { stale: false };
  const server = http2.createSecureServer({ key, cert, allowHTTP1: true }, (req, res) => {
    const name = decodeURIComponent(new URL(req.url, 'https://localhost').pathname);
    const file = path.join(dir, name.endsWith('/') ? `${name}index.html` : name);
    if (!file.startsWith(dir + path.sep) || !fs.existsSync(file) || !fs.statSync(file).isFile()) {
      res.writeHead(404);
      res.end();
      return;
    }
    const f = read(file);
    const headers = {
      'content-type': f.type,
      'cache-control': `max-age=${state.stale ? 0 : 600}`,
      etag: f.etag,
      vary: 'Accept-Encoding',
      ...(f.gzip ? { 'content-encoding': 'gzip' } : {}),
    };
    if (req.headers['if-none-match'] === f.etag) {
      res.writeHead(304, headers);
      res.end();
      return;
    }
    res.writeHead(200, { ...headers, 'content-length': f.body.length });
    res.end(f.body);
  });
  const sessions = new Set();
  server.on('session', (s) => {
    sessions.add(s);
    s.on('close', () => sessions.delete(s));
  });
  await new Promise((resolve) => server.listen(0, '127.0.0.1', resolve));
  return {
    state,
    origin: `https://127.0.0.1:${server.address().port}`,
    close: () => {
      for (const s of sessions) s.destroy();
      server.close();
    },
  };
}

/** In the page, before its scripts: when the viewer is in it, when its canvas is ready, when the splash is gone. */
function watchPage() {
  const seen = {};
  window.__structLoad = seen;
  let splash = false;
  const look = () => {
    if (!seen.shell && document.querySelector('[data-struct-viewer]')) seen.shell = performance.now();
    const there = !!document.getElementById('splash');
    if (there) splash = true;
    else if (splash) {
      seen.gone = performance.now();
      observer.disconnect();
    }
  };
  const observer = new MutationObserver(look);
  observer.observe(document, { childList: true, subtree: true });
  // the app's mark; a build older than it says it is ready with its canvas there, after its `struct-viewer:ready`
  new PerformanceObserver((list) => {
    const [canvas] = list.getEntriesByName('struct-viewer:canvas');
    if (canvas) seen.ready ??= canvas.startTime;
  }).observe({ type: 'mark' });
  document.addEventListener('struct-viewer:ready', () => {
    const at = performance.now();
    // (`window.molstar` is set right after the event)
    setTimeout(() => {
      if (!window.molstar?.plugin.canvas) seen.ready ??= at;
    });
  });
}

/** The wave of each request (in the order asked): one more than the latest wave that had one in when it was asked. */
function setWaves(requests) {
  for (const [i, r] of requests.entries()) {
    r.wave = 0;
    for (let j = 0; j < i; j++) if (requests[j].to <= r.from) r.wave = Math.max(r.wave, requests[j].wave + 1);
  }
}

async function load(page, url, profile) {
  const cdp = await page.context().newCDPSession(page);
  const byId = new Map();
  const all = [];
  let zero;
  cdp.on('Network.requestWillBeSent', (e) => {
    if (!e.request.url.startsWith('https:')) return;
    zero ??= { at: e.timestamp, wall: e.wallTime };
    const r = { url: e.request.url, from: e.timestamp, to: Infinity, bytes: 0, cached: false };
    byId.set(e.requestId, r);
    all.push(r);
  });
  cdp.on('Network.requestServedFromCache', (e) => {
    const r = byId.get(e.requestId);
    if (r) r.cached = true;
  });
  cdp.on('Network.responseReceived', (e) => {
    const r = byId.get(e.requestId);
    if (r && e.response.fromDiskCache) r.cached = true;
  });
  cdp.on('Network.loadingFinished', (e) => {
    const r = byId.get(e.requestId);
    if (r) Object.assign(r, { to: e.timestamp, bytes: e.encodedDataLength });
  });
  const errors = [];
  page.on('pageerror', (e) => errors.push(e.message));
  await cdp.send('Network.enable');
  await cdp.send('Network.emulateNetworkConditions', {
    offline: false,
    latency: profile.latency,
    downloadThroughput: profile.down,
    uploadThroughput: profile.up,
  });
  if (cpu > 1) await cdp.send('Emulation.setCPUThrottlingRate', { rate: cpu });
  await page.goto(url, { waitUntil: 'commit' });
  await page.waitForFunction(() => window.__structLoad?.gone && window.__structLoad.ready, undefined, {
    timeout: 60_000,
  });
  const { origin, marks } = await page.evaluate(() => {
    const at = (name) => performance.getEntriesByName(name)[0]?.startTime;
    return {
      origin: performance.timeOrigin,
      marks: {
        ...window.__structLoad,
        paint: at('first-paint'),
        start: at('struct-viewer:start'),
        plugin: at('struct-viewer:plugin'),
      },
    };
  });
  await cdp.detach();
  if (errors.length) throw new Error(`The page failed: ${errors.join('; ')}`);
  const ms = (t) => (t - zero.at) * 1000 + zero.wall * 1000 - origin;
  const requests = all
    .filter((r) => !r.cached)
    .map((r) => ({ ...r, url: new URL(r.url).pathname, from: ms(r.from), to: ms(r.to) }))
    .filter((r) => r.from < marks.ready)
    .sort((a, b) => a.from - b.from);
  setWaves(requests);
  const done = requests.filter((r) => r.to <= marks.ready);
  return {
    marks,
    requests,
    waves: profile.latency ? Math.max(0, ...requests.map((r) => r.wave)) : undefined,
    files: done.length,
    bytes: done.reduce((s, r) => s + r.bytes, 0),
  };
}

const median = (list) => {
  const s = [...list].sort((a, b) => a - b);
  const m = s.length >> 1;
  return s.length % 2 ? s[m] : (s[m - 1] + s[m]) / 2;
};
const kB = (n) => `${(n / 1000).toFixed(0)} kB`;
const num = (n, w = 8) => (n === undefined ? '-' : Math.round(n).toString()).padStart(w);
const nameOf = (url) => url.replace('/chunks/', '').replace(/-[A-Z0-9]{8}\.js$/, '') || '/';

/**
 * Playwright's own Chromium, the whole one (the headless shell has no GPU), never an installed Chrome: `MOLSTAR_BROWSER`,
 * else this Playwright's, else the newest in its cache (none is downloaded).
 */
function chromiumPath() {
  const own = process.env.MOLSTAR_BROWSER ?? chromium.executablePath();
  if (fs.existsSync(own)) return own;
  // <cache>/chromium-<revision>/<the executable, the same in every revision>
  const parts = own.split(path.sep);
  const at = parts.findIndex((p) => /^chromium-\d+$/.test(p));
  const cache = parts.slice(0, at).join(path.sep);
  if (at > 0 && fs.existsSync(cache)) {
    const revision = (d) => Number(d.slice(d.lastIndexOf('-') + 1));
    const dirs = fs.readdirSync(cache).filter((d) => /^chromium-\d+$/.test(d));
    for (const d of dirs.sort((a, b) => revision(b) - revision(a))) {
      const file = path.join(cache, d, ...parts.slice(at + 1));
      if (fs.existsSync(file)) return file;
    }
  }
  throw new Error(`No Chromium at ${own}: \`npx playwright install chromium\`, or name one in MOLSTAR_BROWSER`);
}

const identity = certificate();
const server = await serve(identity);
const spki = createHash('sha256')
  .update(new X509Certificate(identity.cert).publicKey.export({ type: 'spki', format: 'der' }))
  .digest('base64');
let browser;
const results = [];
try {
  browser = await chromium.launch({
    // `chromium`: the headless mode that has the GPU
    channel: 'chromium',
    executablePath: chromiumPath(),
    headless: true,
    args: [
      '--enable-gpu',
      '--ignore-gpu-blocklist',
      '--enable-unsafe-webgpu',
      // trusted by its key: a certificate only waved through turns the browser's cache off
      `--ignore-certificate-errors-spki-list=${spki}`,
      '--host-resolver-rules=MAP * ~NOTFOUND, EXCLUDE 127.0.0.1',
    ],
  });
  const url = `${server.origin}/${args.query}`;
  for (const name of profiles) {
    const kept = [];
    for (let i = 0; i <= runs; i++) {
      const context = await browser.newContext({ viewport: { width: 1440, height: 900 } });
      await context.addInitScript(watchPage);
      server.state.stale = args.visit === 'back';
      if (args.visit !== 'cold') {
        const first = await context.newPage();
        await load(first, url, Profiles.local);
        await first.waitForLoadState('networkidle');
        await first.close();
      }
      const run = await load(await context.newPage(), url, Profiles[name]);
      if (i > 0) kept.push(run);
      await context.close();
    }
    const middle = [...kept].sort((a, b) => a.marks.ready - b.marks.ready)[kept.length >> 1];
    results.push({
      profile: name,
      visit: args.visit,
      cpu,
      runs,
      marks: Object.fromEntries(
        Marks.map((m) => [
          m,
          kept.every((r) => r.marks[m] !== undefined) ? median(kept.map((r) => r.marks[m])) : undefined,
        ]),
      ),
      waves: middle.waves,
      files: middle.files,
      bytes: middle.bytes,
      requests: middle.requests,
    });
  }
} finally {
  await browser?.close();
  server.close();
}

if (args.json) {
  console.log(JSON.stringify(results));
} else {
  console.log(
    `${path.relative(root, dir) || '.'}, built ${fs.statSync(entry).mtime.toISOString()}; ${args.visit}, CPU ${cpu}x, medians of ${runs}; load ${os.loadavg()[0].toFixed(1)}\n`,
  );
  console.log(
    `${'profile'.padEnd(9)}${Marks.map((m) => m.padStart(8)).join('')}${'waves'.padStart(8)}${'files'.padStart(8)}${'size'.padStart(10)}`,
  );
  for (const r of results)
    console.log(
      `${r.profile.padEnd(9)}${Marks.map((m) => num(r.marks[m])).join('')}${num(r.waves)}${num(r.files)}${kB(r.bytes).padStart(10)}`,
    );
  for (const r of results) {
    console.log(`\n${r.profile}: asked for before ready (the middle run)`);
    if (args.waterfall) {
      for (const q of r.requests)
        console.log(`  ${num(q.wave, 3)}${num(q.from)}${num(q.to)}${kB(q.bytes).padStart(9)}  ${q.url}`);
      continue;
    }
    if (r.waves === undefined) continue;
    console.log(`  wave    from      to   files     size`);
    for (let w = 0; w <= r.waves; w++) {
      const list = r.requests.filter((q) => q.wave === w);
      const names = list.sort((a, b) => b.bytes - a.bytes).map((q) => nameOf(q.url));
      const to = Math.max(...list.map((q) => q.to));
      console.log(
        `  ${num(w, 4)}${num(Math.min(...list.map((q) => q.from)))}${Number.isFinite(to) ? num(to) : '     ...'}${num(list.length)}${kB(list.reduce((s, q) => s + q.bytes, 0)).padStart(9)}  ${names.slice(0, 4).join(', ')}${names.length > 4 ? ', …' : ''}`,
      );
    }
  }
}
