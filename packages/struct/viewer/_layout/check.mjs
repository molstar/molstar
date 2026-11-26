/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The layout check (viewer › Visual language › Layout): every `struct-viewer-*` story laid out in Chrome headless
// (Playwright) at 1280 and 390 px wide, light and dark, its folds opened, measured by `analyzeLayout` (L1 to L7). jsdom
// lays nothing out, so this is where a strip cut, a body off its inset or a row's text over its neighbour shows. First
// the fixtures (`fixtures/*.html`): each rule's page it must catch and the one it must pass. Never the network: the
// Storybook is built to a temporary folder and served on 127.0.0.1, any other request refused.
//
//   node packages/struct/viewer/_layout/check.mjs [--storybook <built dir>] [--filter <substring>] [--widths 1280,390]
//                                                 [--themes light,dark] [--concurrency 6] [--fixtures-only] [--json <file>]
//                                                 [--channel chrome] [--shots <dir>]
//
// Exit 1 on a finding, naming the story, the width and theme, the rule, the element (a stable selector) and its text.
// The do-and-don't pages (`*-do-dont`) draw breaks on purpose and are not checked.

import { spawnSync } from 'node:child_process';
import fs from 'node:fs';
import http from 'node:http';
import os from 'node:os';
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import { chromium } from 'playwright';
import { analyzeLayout, markFolds, openFold } from './analyze.mjs';

const here = path.dirname(fileURLToPath(import.meta.url));
const root = path.resolve(here, '../../../..');
const args = process.argv.slice(2).filter((a) => a !== '--');
const value = (name, fallback) => {
  const i = args.indexOf(name);
  return i >= 0 ? args[i + 1] : fallback;
};

const widths = value('--widths', '1280,390').split(',').map(Number);
const themes = value('--themes', 'light,dark').split(',');
const filter = value('--filter');
const concurrency = Number(value('--concurrency', String(Math.max(2, Math.min(8, os.cpus().length - 2)))));
const jsonOut = value('--json');
/** `--shots <dir>`: a screenshot of every page as measured (to look at a finding). */
const shots = value('--shots');
/** The installed Chrome by default, as the visual tests (`scripts/visual-tests.mjs`); `--channel chromium` for Playwright's. */
const channel = value('--channel', 'chrome');
/** Stories drawing breaks on purpose (the visual language's do and don't pages). */
const Unchecked = [/-do-dont$/];
/** A story is laid out once its DOM has been still this long (the plugin loads a fixture, the views settle). */
const QuietMs = 800;
const SettleMaxMs = 10000;
/** After a fold opens: its body is drawn at once, a plot or a list a frame later. */
const FoldQuietMs = 250;
/** A page that keeps changing (an animation, a playing story) is measured as it is after this long. */
const FoldMaxMs = 1500;
/** A page not measured in this long is reported as an error (a hang), and the run goes on. */
const PageMaxMs = 120000;
/** The folds a page opens in turn, at most (the rest are the same patterns again). */
const MaxFolds = 40;
const Height = 900;
/** The pages measured at their frame's width (`data-layout-frame`), listed at the end. */
const framed = new Set();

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

/** Only the local server: anything else is refused (the stories read fixtures). */
async function localOnly(page, origin) {
  await page.route('**/*', (route) => {
    const url = route.request().url();
    if (url.startsWith(origin) || url.startsWith('data:') || url.startsWith('blob:')) return route.continue();
    return route.abort('blockedbyclient');
  });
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
 * Lays out one page and measures it: as it opens, then with each fold opened in turn (a list of sections may keep one
 * open), with the folds it holds opened too. The findings of all, once each.
 */
async function measure(page, url, width, shot) {
  await page.setViewportSize({ width, height: Height });
  await page.goto(url, { waitUntil: 'load' });
  await page.waitForLoadState('networkidle').catch(() => {});
  // a story over the real plugin fills its host once the fixture is loaded (`data-real`): wait for it
  await page
    .waitForFunction(
      () => [...document.querySelectorAll('[data-real]')].every((h) => h.childElementCount > 0),
      undefined,
      {
        timeout: SettleMaxMs,
      },
    )
    .catch(() => {});
  await settle(page);
  await page.evaluate(() => document.fonts.ready);
  // a story that draws a frame of a given size (a mock of the desktop viewer, an embedded host 640 px wide, a phone
  // held sideways) says so on it (`data-layout-frame`, its width or min-width in px inline): wider than the page, it is
  // measured at that size and listed as such; its narrow layouts are stories of their own. Nothing else widens a page
  const frame = await page.evaluate(() => {
    const frames = [...document.querySelectorAll('[data-layout-frame]')];
    if (!frames.length) return 0;
    let declared = 0;
    for (const e of frames) {
      const px = /(?:^|;)\s*(?:min-)?width:\s*(\d+)px/.exec(e.getAttribute('style') ?? '');
      declared = Math.max(declared, px ? Number(px[1]) : 0);
    }
    // a frame of a declared width is that wide (a narrower one widens nothing); one drawn at its content's size (a
    // pattern page of docked panels) is as wide as that content
    return declared || document.documentElement.scrollWidth;
  });
  if (frame > width) {
    framed.add(url);
    await page.setViewportSize({ width: frame, height: Height });
    await settle(page, FoldQuietMs, FoldMaxMs);
  }
  const findings = new Map();
  const add = (list) => {
    for (const f of list) findings.set(`${f.rule}|${f.selector}|${f.text}`, f);
  };
  add(await page.evaluate(analyzeLayout, { tolerance: 1, minTarget: 16 }));
  const folds = await page.evaluate(markFolds, { from: 0 });
  for (let i = 0; i < Math.min(folds, MaxFolds); i++) {
    if (!(await page.evaluate(openFold, i))) continue;
    if (process.env.LAYOUT_DEBUG)
      console.log(
        'fold',
        i,
        await page.evaluate((j) => document.querySelector(`[data-layout-fold="${j}"]`)?.textContent, i),
      );
    await settle(page, FoldQuietMs, FoldMaxMs);
    if (await page.evaluate(markFolds, { from: 0, within: i })) await settle(page, FoldQuietMs, FoldMaxMs);
    add(await page.evaluate(analyzeLayout, { tolerance: 1, minTarget: 16 }));
    if (shot) await page.screenshot({ path: `${shot}-fold${i}.png`, fullPage: true });
  }
  return [...findings.values()];
}

/** The fixtures: `<rule>.fail.html` must report `<rule>`, `<rule>.pass.html` nothing. */
async function checkFixtures(browser) {
  const dir = path.join(here, 'fixtures');
  const server = await serve(dir);
  const origin = `http://127.0.0.1:${server.address().port}`;
  const page = await browser.newPage();
  await localOnly(page, origin);
  const problems = [];
  let count = 0;
  for (const file of fs
    .readdirSync(dir)
    .filter((f) => f.endsWith('.html'))
    .sort()) {
    // `<rule>.<fail|pass>[.<case>].html`
    const [rule, kind] = file.split('.');
    const findings = await measure(page, `${origin}/${file}`, 390);
    count++;
    const rules = new Set(findings.map((f) => f.rule));
    if (kind === 'fail' && !rules.has(rule))
      problems.push(`${file}: ${rule} not caught (${[...rules].join(', ') || 'nothing'})`);
    if (kind === 'pass' && findings.length)
      problems.push(`${file}: ${findings.map((f) => `${f.rule} ${f.selector}`).join('; ')}`);
  }
  await page.close();
  server.close();
  return { count, problems };
}

async function main() {
  const t0 = Date.now();
  const browser = await chromium.launch({ headless: true, channel });
  try {
    const fixtures = await checkFixtures(browser);
    console.log(`fixtures: ${fixtures.count} pages, ${fixtures.problems.length} wrong`);
    for (const p of fixtures.problems) console.log(`  ${p}`);
    if (fixtures.problems.length) process.exitCode = 1;
    if (args.includes('--fixtures-only')) return;

    const given = value('--storybook');
    const dir = path.resolve(given ?? buildStorybook());
    const index = JSON.parse(fs.readFileSync(path.join(dir, 'index.json'), 'utf8'));
    const stories = Object.values(index.entries)
      .filter((e) => e.type === 'story' && e.id.startsWith('struct-viewer-'))
      .filter((e) => !Unchecked.some((r) => r.test(e.id)))
      .filter((e) => !filter || e.id.includes(filter))
      .map((e) => e.id);
    const server = await serve(dir);
    const origin = `http://127.0.0.1:${server.address().port}`;
    const jobs = stories.flatMap((id) => widths.flatMap((width) => themes.map((theme) => ({ id, width, theme }))));
    const results = [];
    let next = 0;
    // a context per page: a story's shell keeps its layout in the page's storage, which the next page must not read
    const worker = async () => {
      while (next < jobs.length) {
        const job = jobs[next++];
        const context = await browser.newContext({ reducedMotion: 'reduce' });
        const page = await context.newPage();
        await localOnly(page, origin);
        const url = `${origin}/iframe.html?id=${job.id}&viewMode=story&globals=theme:${job.theme}`;
        try {
          const shot = shots && path.join(shots, `${job.id}@${job.width}-${job.theme}`);
          if (shots) fs.mkdirSync(shots, { recursive: true });
          const findings = await Promise.race([
            measure(page, url, job.width, shot),
            new Promise((_, reject) =>
              setTimeout(() => reject(new Error(`not measured in ${PageMaxMs / 1000} s`)), PageMaxMs).unref(),
            ),
          ]);
          results.push({ ...job, findings });
        } catch (e) {
          results.push({ ...job, findings: [], error: String(e?.message ?? e).split('\n')[0] });
        }
        await context.close();
        if (results.length % 40 === 0)
          console.error(`  ${results.length}/${jobs.length} pages, ${Math.round((Date.now() - t0) / 1000)} s`);
      }
    };
    await Promise.all(Array.from({ length: Math.min(concurrency, jobs.length) }, worker));
    server.close();
    // a Storybook it built is its own to remove
    if (!given) fs.rmSync(dir, { recursive: true, force: true });

    results.sort((a, b) => a.id.localeCompare(b.id) || a.width - b.width || a.theme.localeCompare(b.theme));
    let total = 0;
    const byRule = new Map();
    for (const r of results) {
      if (r.error) {
        console.log(`${r.id} @${r.width} ${r.theme}: error ${r.error}`);
        total++;
        continue;
      }
      for (const f of r.findings) {
        total++;
        byRule.set(f.rule, (byRule.get(f.rule) ?? 0) + 1);
        console.log(`${r.id} @${r.width} ${r.theme}: ${f.rule} ${f.selector} "${f.text}" (${f.detail})`);
      }
    }
    if (jsonOut) fs.writeFileSync(jsonOut, JSON.stringify(results, null, 1));
    const frames = [...new Set([...framed].map((u) => new URL(u).searchParams.get('id')).filter((id) => id))];
    if (frames.length) console.log(`measured at their frame's width (data-layout-frame): ${frames.sort().join(', ')}`);
    const rules = [...byRule].map(([k, n]) => `${k} ${n}`).join(', ');
    console.log(
      `${stories.length} stories × ${widths.length} widths × ${themes.length} themes = ${jobs.length} pages: ${total} findings${rules ? ` (${rules})` : ''}; ${Math.round((Date.now() - t0) / 1000)} s`,
    );
    if (total) process.exitCode = 1;
  } finally {
    await browser.close();
  }
}

await main();
