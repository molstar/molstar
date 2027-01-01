import { execFileSync } from 'node:child_process';
import { existsSync } from 'node:fs';
import { mkdtemp, readdir, readFile, stat, writeFile } from 'node:fs/promises';
import http from 'node:http';
import { tmpdir } from 'node:os';
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import { parseArgs } from 'node:util';
import { gzipSync } from 'node:zlib';
import { chromium } from 'playwright';
import { Tasks } from './tasks.mjs';

const here = path.dirname(fileURLToPath(import.meta.url));
const { values, positionals } = parseArgs({ allowPositionals: true, options: { only: { type: 'string', default: '' } } });
const runs = JSON.parse(await readFile(path.join(positionals[0], 'prompts.json'), 'utf8'));
const Types = { '.html': 'text/html', '.js': 'text/javascript', '.mjs': 'text/javascript', '.css': 'text/css', '.json': 'application/json' };

/** The page in what was made: a zip is unzipped, a single `.html` is it, else the `index.html` nearest to the top. */
async function pageOf(out) {
  if (!existsSync(out)) throw new Error('there is no folder out');
  let at = out;
  const zips = (await readdir(out)).filter((f) => f.endsWith('.zip'));
  const isBare = (await readdir(out)).some((f) => f.endsWith('.html'));
  if (zips.length && !isBare) {
    at = await mkdtemp(path.join(tmpdir(), 'app-eval-'));
    execFileSync('unzip', ['-q', path.join(out, zips[0]), '-d', at]);
  }
  const pages = (await readdir(at, { recursive: true }))
    .filter((f) => f.endsWith('.html') && !/(?:^|\/)(?:source|node_modules)\//.test(f))
    .sort((a, b) => a.split('/').length - b.split('/').length || Number(b.endsWith('index.html')) - Number(a.endsWith('index.html')));
  if (!pages.length) throw new Error('there is no page in out');
  return path.join(at, pages[0]);
}

/** The files of the app as it was given that are not so any more. */
async function changed(app, now) {
  const from = path.join(here, 'apps', app);
  const names = await readdir(from, { recursive: true });
  const isSame = async (f) =>
    (await stat(path.join(from, f))).isDirectory() ||
    (existsSync(path.join(now, f)) && (await readFile(path.join(from, f))).equals(await readFile(path.join(now, f))));
  const same = await Promise.all(names.map(isSame));
  return names.filter((_, i) => !same[i]);
}

const describe = (page) =>
  page.evaluate(async () => {
    const under = (root) => [...root.querySelectorAll('*')].flatMap((e) => [e, ...(e.shadowRoot ? under(e.shadowRoot) : [])]);
    const all = under(document).filter((e) => e.molstar?.describe);
    return (await Promise.all(all.map((e) => e.molstar.describe()))).join('\n');
  });

/** What is said without what is hidden, and all that is under it. */
const seen = (text) => {
  let hidden = Infinity;
  return text
    .split('\n')
    .filter((l) => {
      const depth = l.search(/\S/);
      if (depth <= hidden) hidden = /\(hidden\)/.test(l) ? depth : Infinity;
      return hidden === Infinity;
    })
    .join('\n');
};

const helpers = {
  /** Waits until a picture says so of itself, in words. */
  async shows(page, words) {
    let last = '';
    for (const end = Date.now() + 20_000; Date.now() < end; await page.waitForTimeout(250))
      if (words.test((last = await describe(page).catch(() => '')))) return;
    // (made of Mol*'s own code, with no `mount`: a picture that has no words is for a person to look at)
    const isMute = await page.evaluate(
      () => !!document.querySelector('canvas') && ![...document.querySelectorAll('*')].some((e) => e.molstar?.describe),
    );
    if (isMute) throw Object.assign(new Error('LOOK'), { shot: await page.screenshot() });
    throw new Error(`the picture never showed ${words}: ${last.slice(0, 300) || 'nothing'}`);
  },
  /** Waits until no picture says so. */
  async gone(page, words) {
    for (const end = Date.now() + 20_000; Date.now() < end; await page.waitForTimeout(250))
      if (!words.test(seen(await describe(page).catch(() => '')))) return;
    throw new Error(`the picture still shows ${words}`);
  },
  /** The next step of a story, by its own button. */
  nextStep: (page) => page.getByRole('button', { name: /next/i }).first().click(),
  /** What a control does to the picture is seen in its words. */
  async changes(page, act) {
    const before = await describe(page);
    await act();
    for (const end = Date.now() + 20_000; Date.now() < end; await page.waitForTimeout(250))
      if ((await describe(page)) !== before) return;
    throw new Error('a control changed nothing in the picture');
  },
};

async function judge(run, browser) {
  const task = Tasks.find((t) => t.id === run.task);
  const file = await pageOf(path.join(run.folder, 'out'));
  const folder = path.dirname(file);
  let loaded = 0;
  let first = 0;
  const server = http.createServer(async (q, r) => {
    const at = path.join(folder, decodeURIComponent(new URL(q.url, 'http://x').pathname).replace(/^\/p53\//, '/'));
    const bytes = q.url.startsWith('/p53/') ? await readFile(at.endsWith('/') ? `${at}index.html` : at).catch(() => {}) : undefined;
    if (bytes) loaded += gzipSync(bytes).length;
    r.writeHead(bytes ? 200 : 404, { 'content-type': Types[path.extname(at)] ?? 'application/octet-stream' }).end(bytes);
  });
  await new Promise((done) => server.listen(0, '127.0.0.1', done));
  const origin = `http://127.0.0.1:${server.address().port}`;
  const context = await browser.newContext();
  try {
    const wrong = [];
    // every request that is not of the page's own place is refused
    await context.route(/^https?:/, (r) => {
      if (r.request().url().startsWith(origin)) return r.continue();
      wrong.push(`asked the network for ${r.request().url()}`);
      return r.abort();
    });
    const page = await context.newPage();
    page.on('pageerror', (e) => wrong.push(`error: ${e.message}`));
    const name = encodeURIComponent(path.basename(file));
    await page.goto(task.from === 'disk' ? `file://${encodeURI(file)}` : `${origin}/p53/${name}`);
    await task.use(page, { ...helpers, isDrawn: () => (first ||= loaded) }).catch(async (e) => {
      if (!e.shot) return wrong.unshift(e.message.split('\n')[0]);
      const shot = path.join(positionals[0], `${run.id}.png`);
      await writeFile(shot, e.shot);
      wrong.unshift(`LOOK: its picture says nothing of itself: ${shot}`);
    });
    if (task.most) {
      let size = first;
      if (task.from === 'disk')
        for (const f of await readdir(folder, { recursive: true }))
          if (!/^source\/|\.txt$/.test(f) && (await stat(path.join(folder, f))).isFile())
            size += gzipSync(await readFile(path.join(folder, f))).length;
      if (size > task.most) wrong.push(`${(size / 1e6).toFixed(1)} MB for a visitor, at most ${task.most / 1e6}`);
    }
    if (task.isOneFile) {
      const others = (await readdir(folder)).filter((f) => f !== path.basename(file));
      if (others.length) wrong.push(`more than one file: ${others.join(', ')}`);
    }
    if (task.isKept) {
      const files = await changed(task.app, path.join(run.folder, 'my-app'));
      if (files.length) wrong.push(`the app itself was changed: ${files.join(', ')}`);
    }
    if (first) console.log(`    ${run.id}: ${(first / 1e6).toFixed(2)} MB until the first picture`);
    return [...new Set(wrong)];
  } finally {
    await context.close();
    server.close();
  }
}

const browser = await chromium.launch({ channel: 'chrome' });
const queue = runs.filter((r) => r.id.includes(values.only));
const verdicts = new Map();
await Promise.all(
  Array.from({ length: 3 }, async () => {
    for (let run = queue.shift(); run; run = queue.shift())
      verdicts.set(run.id, await judge(run, browser).catch((e) => [e.message.split('\n')[0]]));
  }),
);
await browser.close();
for (const id of [...verdicts.keys()].sort()) {
  const wrong = verdicts.get(id);
  const isOpen = wrong.length === 1 && wrong[0].startsWith('LOOK');
  console.log(`${isOpen ? '?  ' : wrong.length ? 'NO ' : 'yes'} ${id}${wrong.map((w) => `\n      ${w}`).join('')}`);
}
console.log(`${[...verdicts.values()].filter((w) => !w.length).length} of ${verdicts.size}`);
