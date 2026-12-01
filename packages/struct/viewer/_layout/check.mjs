/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The layout check (viewer › Visual language › Layout): every `struct-viewer-*` story laid out in Chrome headless
// (Playwright) at 1280 and 390 px wide, light and dark, then right to left at 1280 light: as it opens, each fold opened,
// each menu or popover its triggers open, its hover-only parts with hover forced; measured by `analyzeLayout` (L1 to
// L7). jsdom lays nothing out, so this is where a strip cut, a body off its inset or a row's text over its neighbour
// shows. First the fixtures (`fixtures/*.html`): each rule's page it must catch and the one it must pass. Never the
// network: the Storybook is built to a temporary folder and served on 127.0.0.1; any other origin, a service worker and
// a WebSocket are refused. The browser, the server and a Storybook it built go when it ends, however it ends.
//
//   node packages/struct/viewer/_layout/check.mjs [--storybook <built dir>] [--filter <a,b,…>] [--widths 1280,390]
//                                                 [--themes light,dark] [--concurrency 6] [--fixtures-only] [--json <file>]
//                                                 [--channel chrome] [--shots <dir>] [--rtl 1280|none] [--no-fixtures]
//
// Exit 1 on a finding or when no story matches, naming the story, the width and theme, the rule, the element (a stable selector) and its text.
// The do-and-don't pages (`*-do-dont`) draw breaks on purpose and are not checked.

import { spawnSync } from 'node:child_process';
import fs from 'node:fs';
import http from 'node:http';
import os from 'node:os';
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import { chromium } from 'playwright';
import {
  analyzeLayout,
  markFolds,
  markHoverOnly,
  markPopups,
  openFold,
  pageSignature,
  popupOpen,
  withinBudget,
} from './analyze.mjs';

const here = path.dirname(fileURLToPath(import.meta.url));
const root = path.resolve(here, '../../../..');
const args = process.argv.slice(2).filter((a) => a !== '--');
const value = (name, fallback) => {
  const i = args.indexOf(name);
  return i >= 0 ? args[i + 1] : fallback;
};

const widths = value('--widths', '1280,390').split(',').map(Number);
const themes = value('--themes', 'light,dark').split(',');
/** The width of the right-to-left pass (light): one is enough, the rules are the same mirrored. */
const rtlWidth = value('--rtl', '1280');
/** `--filter a,b`: the stories whose id includes any of them (a run scoped to what changed). */
const filters = value('--filter')?.split(',').filter(Boolean) ?? [];
const filter = filters.join(',');
const concurrency = Number(value('--concurrency', String(Math.max(2, Math.min(8, os.cpus().length - 2)))));
const jsonOut = value('--json');
/** `--shots <dir>`: a screenshot of every page as measured (to look at a finding). */
const shots = value('--shots');
/** The installed Chrome by default, as the visual tests (`scripts/visual-tests.mjs`); `--channel chromium` for Playwright's. */
const channel = value('--channel', 'chrome');
/** Stories drawing breaks on purpose (the visual language's do and don't pages). */
const Unchecked = [/-do-dont$/];
/**
 * A story over the real plugin is laid out once its own settle resolves (`__molstarStorySettle`: the plugin's settle
 * and the frames after); a mock, which has no settle, once its DOM has been still this long.
 */
const QuietMs = 800;
const SettleMaxMs = 10000;
/** After a fold opens: its body is drawn at once, a plot or a list a frame later. */
const FoldQuietMs = 250;
/** A page that keeps changing (an animation, a playing story) is measured as it is after this long. */
const FoldMaxMs = 1500;
/** A page that makes no progress (a load, a fold, a popup) in this long is reported as an error (a hang), and the run goes on. */
const PageMaxMs = 120000;
/** A popover's or a fold's transition, under reduced motion still a frame or two. */
const OpenMs = 50;
const Height = 900;
/** The pages measured at their frame's width (`data-layout-frame`), listed at the end. */
const framed = new Set();
/** At most this many reloads a page after its popup passes (each a load and its folds again). */
const MaxReloads = 6;
/** Pages laid out anew after a popup's pass changed them (`pageSignature`), counted for the summary. */
let reloads = 0;
/** `LAYOUT_DEBUG_SIGNATURE=1`: log what differed in the signature at each reload. */
const DebugSignature = !!process.env.LAYOUT_DEBUG_SIGNATURE;

const mime = {
  '.html': 'text/html',
  '.js': 'text/javascript',
  '.mjs': 'text/javascript',
  '.css': 'text/css',
  '.json': 'application/json',
  '.svg': 'image/svg+xml',
  '.woff2': 'font/woff2',
  '.wasm': 'application/wasm',
};

/** `@molstar/ui`'s sources, for the fixtures that lay out its real CSS. */
const UiSrc = path.join(root, 'packages/ui/src');

/**
 * The CSS a fixture asks for as `/ui-css/<path under ui's src>`: `foundations.css` as it is, a CSS module's generated
 * text (`_generated/<name>.module.css.ts`, its class names as the components write them), so a fixture lays out the
 * components' real rules.
 */
async function uiCss(rel) {
  const file = path.resolve(UiSrc, rel);
  if (!file.startsWith(UiSrc + path.sep)) throw new Error('outside ui');
  const text = await fs.promises.readFile(file, 'utf8');
  if (!file.endsWith('.ts')) return text;
  const at = text.indexOf('`', text.lastIndexOf('defineStyles('));
  return text
    .slice(at + 1, text.lastIndexOf('`'))
    .replace(/\\`/g, '`')
    .replace(/\\\\/g, '\\');
}

function serve(dir) {
  const server = http.createServer(async (req, res) => {
    try {
      const pathname = decodeURIComponent(new URL(req.url, 'http://localhost').pathname);
      if (pathname.startsWith('/ui-css/'))
        return res.writeHead(200, { 'content-type': 'text/css' }).end(await uiCss(pathname.slice('/ui-css/'.length)));
      const resolved = path.resolve(dir, `.${pathname}`);
      if (resolved !== dir && !resolved.startsWith(dir + path.sep)) return res.writeHead(403).end();
      const stat = await fs.promises.stat(resolved);
      const file = stat.isDirectory() ? path.join(resolved, 'index.html') : resolved;
      const body = await fs.promises.readFile(file);
      res.writeHead(200, { 'content-type': mime[path.extname(file)] ?? 'application/octet-stream' }).end(body);
    } catch {
      res.writeHead(404).end('Not found');
    }
  });
  return new Promise((resolve) => server.listen(0, '127.0.0.1', () => resolve(server)));
}

function buildStorybook() {
  const out = fs.mkdtempSync(path.join(os.tmpdir(), 'struct-layout-sb-'));
  console.log(`building the Storybook into ${out}`);
  const r = spawnSync('pnpm', ['exec', 'storybook', 'build', '--output-dir', out, '--quiet'], {
    cwd: path.join(root, 'storybook'),
    stdio: ['ignore', 'ignore', 'inherit'],
    env: { ...process.env, STORYBOOK_DISABLE_TELEMETRY: '1' },
  });
  if (r.status !== 0) throw new Error('the Storybook build failed');
  return out;
}

/**
 * A context that reaches only the local server: any other origin refused (compared exactly, not by prefix:
 * `http://127.0.0.1:80` is a prefix of `http://127.0.0.1:8000`), no service worker (its fetches pass the routes), no
 * WebSocket.
 */
async function localContext(browser, origin, options = {}) {
  const context = await browser.newContext({ reducedMotion: 'reduce', serviceWorkers: 'block', ...options });
  await context.route('**/*', (route) => {
    const url = new URL(route.request().url());
    if (url.origin === origin || url.protocol === 'data:' || url.protocol === 'blob:') return route.continue();
    return route.abort('blockedbyclient');
  });
  await context.routeWebSocket(/.*/, (ws) => ws.close({ code: 1008, reason: 'no network in the layout check' }));
  return context;
}

/** Waits until the DOM has been still `QuietMs` (or `SettleMaxMs` passed). */
async function settle(page, quiet = QuietMs, max = SettleMaxMs) {
  await page.evaluate(
    ({ quiet, max }) =>
      new Promise((resolve) => {
        let timer;
        const done = () => {
          observer.disconnect();
          clearTimeout(cap);
          resolve();
        };
        const observer = new MutationObserver(() => {
          clearTimeout(timer);
          timer = setTimeout(done, quiet);
        });
        observer.observe(document.body, { subtree: true, childList: true, attributes: true, characterData: true });
        timer = setTimeout(done, quiet);
        const cap = setTimeout(done, max);
      }),
    { quiet, max },
  );
}

/**
 * After the story's settle: what the views measure in a frame (a toolbar folding what does not fit, a strip's columns:
 * resize observers) may change the DOM a frame later, later still on a loaded machine. Waits for two frames in a row
 * with no change (at most 120 frames), counted in frames, not time.
 */
async function stillFrames(page) {
  await page.evaluate(
    () =>
      new Promise((resolve) => {
        let changed = false;
        let still = 0;
        let frames = 0;
        const observer = new MutationObserver(() => {
          changed = true;
        });
        observer.observe(document.body, { subtree: true, childList: true, attributes: true, characterData: true });
        const tick = () => {
          frames++;
          still = changed ? 0 : still + 1;
          changed = false;
          if (still >= 2 || frames >= 120) {
            observer.disconnect();
            resolve();
          } else requestAnimationFrame(tick);
        };
        requestAnimationFrame(tick);
      }),
  );
}

/** Laid out: the story's own settle where it has one (else a quiet DOM), then its fonts (a fold or a resize may ask for more). */
async function laidOut(page, quiet = QuietMs, max = SettleMaxMs) {
  const own = await page.evaluate(
    (max) =>
      typeof globalThis.__molstarStorySettle === 'function'
        ? Promise.race([globalThis.__molstarStorySettle(), new Promise((r) => setTimeout(() => r(false), max))])
        : undefined,
    max,
  );
  if (own === undefined) await settle(page, quiet, max);
  else if (own === false) await settle(page, OpenMs * 4, max);
  else await stillFrames(page);
  await page.evaluate(() => document.fonts.ready);
}

/** Sets the page right to left and keeps it so (a later write of `dir` is undone); fails if the layout does not follow. */
async function keepRtl(page) {
  const direction = await page.evaluate(() => {
    const root = document.documentElement;
    const rtl = () => root.getAttribute('dir') !== 'rtl' && root.setAttribute('dir', 'rtl');
    rtl();
    new MutationObserver(rtl).observe(root, { attributes: true, attributeFilter: ['dir'] });
    return getComputedStyle(document.body).direction;
  });
  if (direction !== 'rtl') throw new Error(`laid out ${direction}, not rtl`);
}

/**
 * Lays out one page and measures it: as it opens, then with each fold opened in turn (a list of sections may keep one
 * open), with the folds it holds opened too; then each menu or popover a trigger opens (one of each kind of trigger);
 * then its hover-only parts with hover forced. The findings of all, once each. Every fold is opened: a page with more
 * takes longer (bounded by `PageMaxMs`), never fewer checked.
 */
async function measure(page, url, width, shot, dir, budget = { at: 0 }) {
  const t0 = Date.now();
  // a step done: the page's limit (`withinBudget`) counts from here
  const progress = () => {
    budget.at = Date.now();
  };
  const lap = (what) =>
    DebugSignature &&
    console.error(`  ${Date.now() - t0} ms ${what} ${url.slice(url.indexOf('id='), url.indexOf('&'))}`);
  await open(page, url, width, dir);
  progress();
  lap('open');
  const findings = new Map();
  const add = (list) => {
    for (const f of list) findings.set(`${f.rule}|${f.selector}|${f.text}`, f);
  };
  add(await page.evaluate(analyzeLayout, { tolerance: 1, minTarget: 16 }));
  await foldPass(
    page,
    async (i) => {
      add(await page.evaluate(analyzeLayout, { tolerance: 1, minTarget: 16 }));
      if (shot) await page.screenshot({ path: `${shot}-fold${i}.png`, fullPage: true });
    },
    progress,
  );
  progress();
  lap('folds');
  // the menus and popovers: each kind of trigger opened by a press, measured, closed (Escape, or the trigger again).
  // A pass that leaves the page changed (a recorder still listening, a field typed into, a popover left open: its
  // signature, `pageSignature`, differs from before it) makes the next pass start from a page laid out anew, as the
  // folds left it: a pass never measures what an earlier one did to the page (the Help remap flake: Escape and clicks
  // reached its key recorder, timing-dependent under load)
  let popups = await page.evaluate(markPopups);
  // a page that changes by itself (a fetch in progress, a clock) is never what a pass left: no reload there (its
  // signature drifts with no pass at all); and at most `MaxReloads` a page, so a page's time stays bounded
  const drift = await page.evaluate(pageSignature);
  await page.waitForTimeout(FoldQuietMs);
  const steady = drift === (await page.evaluate(pageSignature));
  let pageReloads = 0;
  for (let i = 0; i < popups; i++) {
    const trigger = page.locator(`[data-layout-popup="${i}"]`);
    if (!(await trigger.isVisible().catch(() => false))) continue;
    progress();
    lap(`popup ${i}`);
    const before = await page.evaluate(pageSignature);
    const beforeLines = DebugSignature ? await page.evaluate(pageSignature, true) : [];
    if (
      !(await trigger.click({ timeout: 2000 }).then(
        () => true,
        () => false,
      ))
    )
      continue;
    await page.waitForTimeout(OpenMs);
    await laidOut(page, FoldQuietMs, FoldMaxMs);
    add(await page.evaluate(analyzeLayout, { tolerance: 1, minTarget: 16 }));
    if (shot) await page.screenshot({ path: `${shot}-popup${i}.png`, fullPage: true });
    await page.keyboard.press('Escape');
    await page.waitForTimeout(OpenMs);
    if (await page.evaluate(popupOpen, i)) await trigger.click({ timeout: 2000 }).catch(() => {});
    await laidOut(page, FoldQuietMs, FoldMaxMs);
    if (steady && pageReloads < MaxReloads && (await page.evaluate(pageSignature)) !== before) {
      reloads++;
      pageReloads++;
      if (DebugSignature) {
        const now = await page.evaluate(pageSignature, true);
        const was = new Set(beforeLines);
        const is = new Set(now);
        const diff = [
          ...now.filter((l) => !was.has(l)).map((l) => `+ ${l}`),
          ...beforeLines.filter((l) => !is.has(l)).map((l) => `- ${l}`),
        ];
        console.error(
          `RELOAD ${url} popup ${i}\n${diff
            .slice(0, 12)
            .map((l) => `   ${l.slice(0, 220)}`)
            .join('\n')}`,
        );
      }
      // what the pass kept goes too (a search, a keys editor's mode, kept in the page's storage and read back at the
      // load: the Help flake's second half), so the page loads as it first did
      await page.evaluate(forgetStorage).catch(() => {});
      await open(page, url, width, dir);
      await foldPass(page, undefined, progress);
      popups = await page.evaluate(markPopups);
    }
  }
  return hoverPass(page, findings, add, shot);
}

/** The page's own storage emptied (local, session, its IndexedDB databases), run in the page before a reload. */
async function forgetStorage() {
  localStorage.clear();
  sessionStorage.clear();
  const dbs = (await indexedDB.databases?.()) ?? [];
  await Promise.all(
    dbs.map(
      (d) =>
        new Promise((resolve) => {
          const r = indexedDB.deleteDatabase(d.name);
          r.onsuccess = r.onerror = r.onblocked = () => resolve(undefined);
        }),
    ),
  );
}

/** The page loaded and laid out, at its frame's width where it declares one. */
async function open(page, url, width, dir) {
  await page.setViewportSize({ width, height: Height });
  await page.goto(url, { waitUntil: 'load' });
  // right to left set after the page loads and kept: a script run as the document starts was gone by the time the
  // story rendered, so every "rtl" page was measured left to right
  if (dir === 'rtl') await keepRtl(page);
  // the story rendered (Storybook mounts it after the page's load; a fixture page is its body), else a page with no
  // plugin yet reads as settled
  await page
    .waitForFunction(
      () => {
        const root = document.querySelector('#storybook-root');
        return root ? root.childElementCount > 0 : document.body.childElementCount > 0;
      },
      undefined,
      { timeout: SettleMaxMs },
    )
    .catch(() => {});
  // a story over the real plugin fills its host once its viewer is made (`data-real`): wait for it, then its settle
  await page
    .waitForFunction(
      () => [...document.querySelectorAll('[data-real]')].every((h) => h.childElementCount > 0),
      undefined,
      { timeout: SettleMaxMs },
    )
    .catch(() => {});
  await laidOut(page);
  // a story that draws a frame of a given size (a mock of the desktop viewer, an embedded host 640 px wide, a phone
  // held sideways) says so on it (`data-layout-frame`, its width or min-width in px inline): wider than the page, it is
  // measured at that size and listed as such; its narrow layouts are stories of their own. Nothing else widens a page
  const frame = await page.evaluate(() => {
    const frames = [...document.querySelectorAll('[data-layout-frame]')];
    if (!frames.length) return 0;
    let declared = 0;
    for (const e of frames) {
      const px = /(?:^|;)\s*(?:min-)?width:\s*(\d+)px/.exec(e.getAttribute('style') ?? '');
      // the frame's width and the gutters around it (the story's padding: as much again after it as before)
      if (px) declared = Math.max(declared, Number(px[1]) + 2 * Math.max(0, e.getBoundingClientRect().left));
    }
    // a frame of a declared width is that wide (a narrower one widens nothing); one drawn at its content's size (a
    // pattern page of docked panels) is as wide as that content
    return Math.ceil(declared) || document.documentElement.scrollWidth;
  });
  if (frame > width) {
    framed.add(url);
    let at = frame;
    await page.setViewportSize({ width: at, height: Height });
    await laidOut(page, FoldQuietMs, FoldMaxMs);
    // a frame drawn at its content's size may grow with the room it gets (its gutters, a track sized by the page): as
    // wide as it then is, at most twice more
    for (let i = 0; i < 2; i++) {
      const wide = await page.evaluate(() => document.documentElement.scrollWidth);
      if (wide <= at) break;
      at = wide;
      await page.setViewportSize({ width: at, height: Height });
      await laidOut(page, FoldQuietMs, FoldMaxMs);
    }
  }
}

/** Each fold opened in turn, with the folds it holds; `each(i)` once a fold is laid out (none: a replay). */
async function foldPass(page, each, progress) {
  const folds = await page.evaluate(markFolds, { from: 0 });
  for (let i = 0; i < folds; i++) {
    if (!(await page.evaluate(openFold, i))) continue;
    if (process.env.LAYOUT_DEBUG)
      console.log(
        'fold',
        i,
        await page.evaluate((j) => document.querySelector(`[data-layout-fold="${j}"]`)?.textContent, i),
      );
    await laidOut(page, FoldQuietMs, FoldMaxMs);
    if (await page.evaluate(markFolds, { from: 0, within: i })) await laidOut(page, FoldQuietMs, FoldMaxMs);
    await each?.(i);
    progress?.();
  }
}

/** What shows only under the pointer or the focus, measured; then the page's findings. */
async function hoverPass(page, findings, add, shot) {
  // what shows only under the pointer or the focus (a row's actions): its rows hovered and focused at once
  const hovers = await page.evaluate(markHoverOnly);
  if (hovers) {
    const cdp = await page.context().newCDPSession(page);
    const { root } = await cdp.send('DOM.getDocument', { depth: -1 });
    const { nodeIds } = await cdp.send('DOM.querySelectorAll', {
      nodeId: root.nodeId,
      selector: '[data-layout-hover]',
    });
    await cdp.send('CSS.enable');
    for (const nodeId of nodeIds) {
      // a node the page removed since (a list redrawn) is skipped
      await cdp
        .send('CSS.forcePseudoState', { nodeId, forcedPseudoClasses: ['hover', 'focus-within'] })
        .catch(() => {});
    }
    await page.waitForTimeout(OpenMs);
    await laidOut(page, FoldQuietMs, FoldMaxMs);
    add(await page.evaluate(analyzeLayout, { tolerance: 1, minTarget: 16 }));
    await cdp.detach();
  }
  return [...findings.values()];
}

/** The fixtures: `<rule>.fail.html` must report `<rule>`, `<rule>.pass.html` nothing. */
async function checkFixtures(browser) {
  const dir = path.join(here, 'fixtures');
  const server = track(await serve(dir));
  const origin = `http://127.0.0.1:${server.address().port}`;
  const problems = [];
  let count = 0;
  for (const file of fs
    .readdirSync(dir)
    .filter((f) => f.endsWith('.html'))
    .sort()) {
    // `<rule>.<fail|pass>[.<case>].html`
    const [rule, kind] = file.split('.');
    const context = await localContext(browser, origin);
    const page = await context.newPage();
    const findings = await measure(page, `${origin}/${file}`, 390);
    await context.close();
    count++;
    const rules = new Set(findings.map((f) => f.rule));
    if (kind === 'fail' && !rules.has(rule))
      problems.push(`${file}: ${rule} not caught (${[...rules].join(', ') || 'nothing'})`);
    if (kind === 'pass' && findings.length)
      problems.push(`${file}: ${findings.map((f) => `${f.rule} ${f.selector}`).join('; ')}`);
  }
  server.close();
  return { count, problems };
}

// --- What a run leaves: nothing, however it ends (a throw, Ctrl+C, a kill) ---

let browser;
const servers = new Set();
let builtStorybook;
function track(server) {
  servers.add(server);
  return server;
}
async function cleanUp() {
  for (const server of servers) server.close();
  servers.clear();
  if (builtStorybook) fs.rmSync(builtStorybook, { recursive: true, force: true });
  builtStorybook = undefined;
  const b = browser;
  browser = undefined;
  await b?.close().catch(() => {});
}
for (const [signal, code] of [
  ['SIGINT', 130],
  ['SIGTERM', 143],
]) {
  process.once(signal, () => {
    console.error(`${signal}: closing the browser and the server`);
    cleanUp().finally(() => process.exit(code));
  });
}

async function main() {
  const t0 = Date.now();
  // the run's pid on Chrome's command line: what a test looks for to know none is left
  browser = await chromium.launch({ headless: true, channel, args: [`--molstar-layout-check=${process.pid}`] });
  try {
    if (!args.includes('--no-fixtures')) {
      const fixtures = await checkFixtures(browser);
      console.log(`fixtures: ${fixtures.count} pages, ${fixtures.problems.length} wrong`);
      for (const p of fixtures.problems) console.log(`  ${p}`);
      if (fixtures.problems.length) process.exitCode = 1;
      if (args.includes('--fixtures-only')) return;
    }

    const given = value('--storybook');
    if (!given) builtStorybook = buildStorybook();
    const dir = path.resolve(given ?? builtStorybook);
    const index = JSON.parse(fs.readFileSync(path.join(dir, 'index.json'), 'utf8'));
    const stories = Object.values(index.entries)
      .filter((e) => e.type === 'story' && e.id.startsWith('struct-viewer-'))
      .filter((e) => !Unchecked.some((r) => r.test(e.id)))
      .filter((e) => !filters.length || filters.some((f) => e.id.includes(f)))
      .map((e) => e.id);
    if (!stories.length) {
      console.log(`no story matches${filter ? ` "${filter}"` : ''}: nothing checked`);
      process.exitCode = 1;
      return;
    }
    const server = track(await serve(dir));
    const origin = `http://127.0.0.1:${server.address().port}`;
    const jobs = stories.flatMap((id) => [
      ...widths.flatMap((width) => themes.map((theme) => ({ id, width, theme, dir: 'ltr' }))),
      ...(rtlWidth === 'none' ? [] : [{ id, width: Number(rtlWidth), theme: 'light', dir: 'rtl' }]),
    ]);
    const results = [];
    let next = 0;
    // a context per page: a story's shell keeps its layout in the page's storage, which the next page must not read
    const worker = async () => {
      while (next < jobs.length) {
        const job = jobs[next++];
        const context = await localContext(browser, origin);
        const page = await context.newPage();
        const url = `${origin}/iframe.html?id=${job.id}&viewMode=story&globals=theme:${job.theme}`;
        try {
          const shot = shots && path.join(shots, `${job.id}@${job.width}-${job.theme}-${job.dir}`);
          if (shots) fs.mkdirSync(shots, { recursive: true });
          const budget = { at: 0 };
          const findings = await withinBudget(measure(page, url, job.width, shot, job.dir, budget), budget, PageMaxMs);
          results.push({ ...job, findings });
        } catch (e) {
          results.push({ ...job, findings: [], error: String(e?.message ?? e).split('\n')[0] });
        }
        await context.close().catch(() => {});
        if (results.length % 40 === 0)
          console.error(`  ${results.length}/${jobs.length} pages, ${Math.round((Date.now() - t0) / 1000)} s`);
      }
    };
    await Promise.all(Array.from({ length: Math.min(concurrency, jobs.length) }, worker));

    results.sort(
      (a, b) =>
        a.id.localeCompare(b.id) || a.dir.localeCompare(b.dir) || a.width - b.width || a.theme.localeCompare(b.theme),
    );
    let total = 0;
    const byRule = new Map();
    for (const r of results) {
      if (r.error) {
        console.log(`${r.id} @${r.width} ${r.theme} ${r.dir}: error ${r.error}`);
        total++;
        continue;
      }
      for (const f of r.findings) {
        total++;
        byRule.set(f.rule, (byRule.get(f.rule) ?? 0) + 1);
        console.log(`${r.id} @${r.width} ${r.theme} ${r.dir}: ${f.rule} ${f.selector} "${f.text}" (${f.detail})`);
      }
    }
    if (jsonOut) fs.writeFileSync(jsonOut, JSON.stringify(results, null, 1));
    const frames = [...new Set([...framed].map((u) => new URL(u).searchParams.get('id')).filter((id) => id))];
    if (frames.length) console.log(`measured at their frame's width (data-layout-frame): ${frames.sort().join(', ')}`);
    const rules = [...byRule].map(([k, n]) => `${k} ${n}`).join(', ');
    console.log(
      `${stories.length} stories × (${widths.length} widths × ${themes.length} themes${rtlWidth === 'none' ? '' : ' + right to left'}) = ${jobs.length} pages: ${total} findings${rules ? ` (${rules})` : ''}; ${Math.round((Date.now() - t0) / 1000)} s; ${reloads} reloads after a popup changed the page`,
    );
    if (total) process.exitCode = 1;
  } finally {
    await cleanUp();
  }
}

try {
  await main();
} catch (e) {
  console.error(e);
  process.exitCode = 1;
}
