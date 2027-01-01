/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `check`: a page opened with no network, as somebody will who was sent it. What it asked for, what failed, and whether
// there is a picture, in words: who asks may see none.

import { createServer } from 'node:http';
import { createReadStream } from 'node:fs';
import { stat } from 'node:fs/promises';
import type { AddressInfo } from 'node:net';
import { basename, dirname, join, resolve } from 'node:path';
import { pathToFileURL } from 'node:url';
import { mediaType, tagsOf } from '@molstar/app-builder-extension';
import { type BrowserPage, findBrowser, withPage } from './browser.js';
import { isAsset } from './data.js';
import { isFolder, isIn, readIf, writeOne } from './disk.js';
import { isEntry } from './entries.js';
import { ExitCode, Failure } from './failure.js';
import { molstarAddress } from './molstar-files.js';
import {
  areDifferent,
  ControlNames,
  findControl,
  linesOnlyIn,
  type Pressed,
  setControl,
  SettledWords,
} from './press.js';
import { storyAddress } from './story-files.js';

export type OpenedFrom = 'disk' | 'server';

export interface CheckOptions {
  /** A folder with an `index.html`, or a page. */
  readonly page: string;
  /** Default both, but for a page of modules, which only a server gives. */
  readonly from?: OpenedFrom;
  readonly browser?: string;
  /** How long it has to draw, ms. */
  readonly timeout?: number;
  /** Where a picture of it is written, `.png`; one after each press beside it, `-1.png` and on. */
  readonly screenshot?: string;
  /** Where the first picture alone is written, `.png`, `.jpg` or `.webp`: a still to show while Mol* loads. */
  readonly still?: string;
  /** The window's width in px, default the browser's own; a phone's is about 390. */
  readonly width?: number;
  /** Controls to press, in this order: the words on each, or a CSS selector; `#near=8` gives a slider a value. */
  readonly press?: readonly string[];
}

export interface Opened {
  readonly from: OpenedFrom;
  readonly ok: boolean;
  /** What each picture of Mol* shows, in its own words. */
  readonly shows: readonly string[];
  /** Whether each has something drawn in it. */
  readonly drawn: readonly boolean[];
  /** What there is to press, by the words on it. */
  readonly controls: readonly string[];
  /** What was pressed, and what it did. */
  readonly pressed: readonly Pressed[];
  /** What it asked of the network, which it had not. */
  readonly asked: readonly string[];
  /** Files beside the page that are not there. */
  readonly missing: readonly string[];
  readonly errors: readonly string[];
}

export interface CheckReport {
  readonly ok: boolean;
  readonly opened: readonly Opened[];
  readonly notes: readonly string[];
  readonly next: readonly string[];
}

export async function check(options: CheckOptions): Promise<CheckReport> {
  const given = resolve(options.page);
  const page = (await isFolder(given)) ? join(given, 'index.html') : given;
  if (/\.zip$/i.test(page))
    throw new Failure('A .zip is not opened here', ExitCode.Usage, ['Unzip it, then check the folder.']);
  const bytes = await readIf(page);
  if (!bytes) throw new Failure(`${page} is not there`, ExitCode.Usage);
  const html = new TextDecoder().decode(bytes);
  const modules = tagsOf(html).filter((t) => t.name === 'script' && t.attributes.type === 'module' && t.attributes.src);
  const notes: string[] = [];
  let from: OpenedFrom[] = options.from ? [options.from] : ['disk', 'server'];
  if (!options.from && modules.length) {
    from = ['server'];
    notes.push(
      'It is of modules, which a browser opens from a server only, not by a double click (pack --layout file for that).',
    );
  }
  const isSource = modules.some((t) => /\.tsx?$/.test(t.attributes.src));
  const browser = await findBrowser(options.browser);
  const opened: Opened[] = [];
  for (const f of from) opened.push(await open(browser, page, f, options));
  return { ok: opened.every((o) => o.ok), opened, notes, next: nextOf(opened, isSource) };
}

export const Late = Symbol('late');
/** What the page or the browser answers in time; a script that never ends lets neither. */
export async function inTime<T>(work: Promise<T>, ms: number): Promise<T | typeof Late> {
  let timer: NodeJS.Timeout | undefined;
  const late = new Promise<typeof Late>((done) => (timer = setTimeout(() => done(Late), ms)));
  try {
    return await Promise.race([work, late]);
  } finally {
    clearTimeout(timer);
    work.catch(() => {});
  }
}

/** Serves the page's folder below a path of its own, as a project's page is on GitHub. */
export async function serve(folder: string) {
  const at = '/some/folder/';
  const server = createServer(async (request, response) => {
    let path = '';
    try {
      path = decodeURIComponent(new URL(request.url ?? '/', 'http://x').pathname);
    } catch {
      // (`100%.png`: no address of a server's)
    }
    let file = join(folder, path.slice(at.length));
    const info = path.startsWith(at) && isIn(folder, file) ? await stat(file).catch(() => undefined) : undefined;
    if (info?.isDirectory()) file = join(file, 'index.html');
    if (!info) return void response.writeHead(404).end();
    response.writeHead(200, { 'content-type': mediaType(file) });
    createReadStream(file)
      .on('error', () => response.destroy())
      .pipe(response);
  });
  await new Promise<void>((done) => server.listen(0, '127.0.0.1', done));
  const origin = `http://127.0.0.1:${(server.address() as AddressInfo).port}`;
  return { origin, address: origin + at, close: () => (server.closeAllConnections(), server.close()) };
}

async function open(browser: string, page: string, from: OpenedFrom, o: CheckOptions): Promise<Opened> {
  const server = from === 'server' ? await serve(dirname(page)) : undefined;
  try {
    const address = server ? server.address + encodeURIComponent(basename(page)) : pathToFileURL(page).href;
    return await withPage(browser, async (p) => {
      // (whatever hangs, somebody waits for this)
      const most = 2 * (o.timeout ?? 30_000) + 45_000 + (o.press?.length ?? 0) * 30_000;
      const opened = await inTime(look(p, address, server?.origin, from, o), most);
      if (opened !== Late) return opened;
      throw new Failure(`The browser did not answer in ${most / 1000} s`, ExitCode.Internal);
    });
  } finally {
    server?.close();
  }
}

/** In the page: once every picture is there or has failed, what each shows and where it is. */
export const Look = `(async () => {
  const wait = (ms) => new Promise((r) => setTimeout(r, ms));
  const until = Date.now() + TIMEOUT;
  const all = (root, out = []) => {
    for (const e of root.querySelectorAll('*')) {
      if (e.molstar && typeof e.molstar.describe === 'function') out.push(e);
      if (e.shadowRoot) all(e.shadowRoot, out);
    }
    return out;
  };
  const canvases = (root, out = []) => {
    for (const e of root.querySelectorAll('*')) {
      if (e.localName === 'canvas') out.push(e);
      if (e.shadowRoot) canvases(e.shadowRoot, out);
    }
    return out;
  };
  // (a story is drawn as it comes near the window)
  const story = document.querySelector('mvs-story');
  if (story && !all(document).length) story.scrollIntoView({ block: 'center' });
  let found = [];
  // a page may make its picture late (after its own files are read)
  while (!found.length && Date.now() < Math.min(until, Date.now() + 1e9)) {
    found = all(document);
    if (found.length || (document.readyState === 'complete' && Date.now() > until - TIMEOUT + 5000)) break;
    await wait(100);
  }
  const say = async (e) => {
    const { app } = e.molstar;
    const left = Math.max(0, until - Date.now());
    const result = await Promise.race([
      Promise.resolve(app?.ready ?? app?.loaded).catch((x) => ({ ok: false, issues: [{ message: String(x?.message ?? x) }] })),
      wait(left).then(() => 'late'),
    ]);
    const issues = result === 'late' ? ['it was not ready in time'] : (Array.isArray(result) ? result : [result])
      .filter((r) => r && r.ok === false).flatMap((r) => (r.issues?.length ? r.issues : [r]).map((i) => i.message ?? 'it failed'));
    const describe = () => Promise.race([e.molstar.describe(), wait(5000).then(() => '')]);
    let text = await describe();
    // (a story says by itself when it is there, or why not)
    const failed = () => [...e.getRootNode().querySelectorAll('[role=alert]')].some((a) => a.textContent.trim());
    while (e.getRootNode().host?.localName === 'mvs-story' && text.startsWith('Nothing is shown') && Date.now() < until && !failed()) {
      await wait(200);
      text = await describe();
    }
    return { text, issues };
  };
  const shows = await Promise.all(found.map(say));
  // (one may be made once another is there)
  for (let quiet = 0; quiet < 7 && (quiet > 0 || Date.now() < until); quiet++) {
    await wait(100);
    for (const e of all(document))
      if (!found.includes(e)) {
        found.push(e);
        shows.push(await say(e));
        quiet = 0;
      }
  }
  const boxes = (found.length ? found : canvases(document)).map((e) => {
    e.scrollIntoView({ block: 'center' });
    const r = e.getBoundingClientRect();
    return { x: r.x + scrollX, y: r.y + scrollY, width: r.width, height: r.height };
  });
  scrollTo(0, 0);
  return { shows, boxes, isMolstar: found.length > 0 };
})()`;

/** In the page: nothing is seen but its canvases, so that what is around and over a picture is not taken for it. */
const CanvasesAlone = `(() => {
  const style = document.createElement('style');
  style.textContent = 'html{visibility:hidden!important}html,body{background:none!important}';
  document.head.append(style);
  const were = [];
  globalThis.molstarAppBack = () => {
    style.remove();
    for (const [e, was] of were) was === null ? e.removeAttribute('style') : e.setAttribute('style', was);
  };
  const visit = (root) => {
    for (const e of root.querySelectorAll('*')) {
      if (e.localName === 'canvas') {
        const { visibility, display } = getComputedStyle(e);
        were.push([e, e.getAttribute('style')]);
        if (visibility !== 'collapse' && display !== 'none') e.style.setProperty('visibility', 'visible', 'important');
        e.style.setProperty('background', 'none', 'important');
      } else if (e.style && getComputedStyle(e).visibility === 'visible') {
        were.push([e, e.getAttribute('style')]);
        e.style.setProperty('visibility', 'hidden', 'important');
      }
      if (e.shadowRoot) visit(e.shadowRoot);
    }
  };
  visit(document);
  return new Promise((r) => requestAnimationFrame(() => requestAnimationFrame(() => r(true))));
})()`;

/** In the page: whether a picture (a data address) is of more than a background. */
const Colors = (data: string) => `(async () => {
  const image = new Image();
  image.src = ${JSON.stringify(data)};
  await image.decode();
  const canvas = new OffscreenCanvas(160, 120);
  const c = canvas.getContext('2d');
  c.drawImage(image, 0, 0, 160, 120);
  const { data } = c.getImageData(0, 0, 160, 120);
  const seen = new Map();
  for (let i = 0; i < data.length; i += 4) {
    const k = (data[i] >> 4) * 256 + (data[i + 1] >> 4) * 16 + (data[i + 2] >> 4);
    seen.set(k, (seen.get(k) ?? 0) + 1);
  }
  return { colors: seen.size, most: Math.max(...seen.values()) / (160 * 120) };
})()`;

/** The first line of an error, and the first place of its stack. */
export function whatAndWhere(description: string, name: (url: string) => string): string {
  const [what, ...stack] = description.split('\n');
  const at = stack.map((l) => /((?:https?|file):\/\/\S+?):(\d+):(\d+)\)?$/.exec(l)).find(Boolean);
  return at ? `${what} (${name(at[1])}, line ${at[2]}, column ${at[3]})` : what;
}

async function look(page: BrowserPage, address: string, origin: string | undefined, from: OpenedFrom, o: CheckOptions) {
  const asked = new Set<string>();
  const missing = new Set<string>();
  const errors = new Set<string>();
  const timeout = o.timeout ?? 30_000;
  const isOwn = (url: string) => /^(?:file|data|blob|about):/.test(url) || (!!origin && url.startsWith(`${origin}/`));

  page.on('Fetch.requestPaused', ({ requestId, request }) => {
    const url: string = request.url;
    // (a browser asks for an icon that no page named)
    const isIcon = !!origin && url === `${origin}/favicon.ico`;
    if (isOwn(url)) return void page.send('Fetch.continueRequest', { requestId }).catch(() => {});
    if (!isIcon) asked.add(url);
    page.send('Fetch.failRequest', { requestId, errorReason: 'InternetDisconnected' }).catch(() => {});
  });
  const name = (url: string) =>
    url.startsWith(address.replace(/[^/]*$/, '')) ? url.slice(address.replace(/[^/]*$/, '').length) : url;
  page.on('Network.responseReceived', ({ response }) => {
    if (response.status >= 400 && isOwn(response.url) && !response.url.endsWith('/favicon.ico'))
      missing.add(name(response.url));
  });
  const requests = new Map<string, string>();
  page.on('Network.requestWillBeSent', ({ requestId, request }) => requests.set(requestId, request.url));
  page.on('Network.loadingFailed', ({ requestId, errorText }) => {
    const url = requests.get(requestId);
    if (url && url.startsWith('file:') && /NOT_FOUND/.test(errorText)) missing.add(name(url));
  });
  page.on('Runtime.exceptionThrown', ({ exceptionDetails: d }) =>
    // (what failed, and the first place in a script that it names)
    errors.add(whatAndWhere(d.exception?.description ?? d.text, name)),
  );
  page.on('Runtime.consoleAPICalled', ({ type, args }) => {
    if (type === 'error')
      errors.add(
        args
          .map((a: any) => a.value ?? a.description ?? '')
          .join(' ')
          .split('\n')[0]
          .slice(0, 400),
      );
  });
  // (a dialog holds the page until somebody answers it)
  page.on('Page.javascriptDialogOpening', () => {
    page.send('Page.handleJavaScriptDialog', { accept: false }).catch(() => {});
  });
  page.on('Log.entryAdded', ({ entry }) => {
    // (what failed to load is told by its address)
    if (entry.level === 'error' && entry.source !== 'network') errors.add(String(entry.text).slice(0, 400));
  });
  for (const domain of ['Page', 'Runtime', 'Log', 'Network']) await page.send(`${domain}.enable`);
  await page.send('Fetch.enable', { patterns: [{ urlPattern: '*' }] });
  if (o.width) {
    const isPhone = o.width < 600;
    const window = { width: o.width, height: isPhone ? 844 : 800, deviceScaleFactor: 1, mobile: isPhone };
    await page.send('Emulation.setDeviceMetricsOverride', window);
  }

  const loaded = new Promise<void>((done) => page.on('Page.domContentEventFired', () => done()));
  const none = (error: string): Opened => {
    const all = [...errors, error];
    return {
      from,
      ok: false,
      shows: [],
      drawn: [],
      controls: [],
      pressed: [],
      asked: [...asked],
      missing: [...missing],
      errors: all,
    };
  };
  if ((await inTime(page.send('Page.navigate', { url: address }), timeout)) !== Late) await inTime(loaded, timeout);
  const evaluate = async (expression: string) => {
    const { result, exceptionDetails } = await page.send('Runtime.evaluate', {
      expression,
      awaitPromise: true,
      returnByValue: true,
    });
    if (exceptionDetails) throw new Error(exceptionDetails.exception?.description ?? exceptionDetails.text);
    return result.value;
  };
  // (each picture has a few seconds more to say what it shows)
  let seen = await inTime(evaluate(Look.replaceAll('TIMEOUT', String(timeout))), timeout + 15_000);
  if (seen === Late) return none(`The page did not answer in ${timeout / 1000} s: a script of it may run without end`);
  if (o.screenshot) {
    const { data } = await page.send('Page.captureScreenshot', { format: 'png' });
    await writeOne(o.screenshot, new Uint8Array(Buffer.from(data, 'base64')));
  }
  await evaluate(CanvasesAlone);
  const [box] = seen.boxes;
  if (o.still && box?.width > 1 && box.height > 1) {
    const format = { jpg: 'jpeg', jpeg: 'jpeg', webp: 'webp' }[/\.(\w+)$/.exec(o.still)?.[1] ?? ''] ?? 'png';
    const still = { format, clip: { ...box, scale: 1 }, captureBeyondViewport: true };
    const { data } = await page.send('Page.captureScreenshot', still);
    await writeOne(o.still, new Uint8Array(Buffer.from(data, 'base64')));
  }
  /** Whether each picture has something drawn in it, the page around them hidden. */
  const drawnIn = async ({ boxes, shows }: any): Promise<boolean[]> => {
    const drawn: boolean[] = [];
    for (const clip of boxes) {
      if (!(clip.width > 1 && clip.height > 1)) {
        drawn.push(false);
        continue;
      }
      const { data } = await page.send('Page.captureScreenshot', {
        format: 'png',
        clip: { ...clip, scale: 1 },
        captureBeyondViewport: true,
      });
      const { colors, most } = await evaluate(Colors(`data:image/png;base64,${data}`));
      // (the axes and the scale bar are there with nothing between them)
      const isEmpty = shows[drawn.length]?.text.startsWith('Nothing is shown');
      drawn.push(!isEmpty && colors > 12 && most < 0.998);
    }
    return drawn;
  };
  let drawn = await drawnIn(seen);
  const tellEmpty = () => {
    for (const { issues } of seen.shows) for (const i of issues) errors.add(i);
    drawn.forEach((d, i) => {
      if (!d && !errors.size)
        errors.add(
          `Picture ${i + 1} is empty: ${seen.boxes[i].height > 1 ? 'nothing is drawn in it' : 'its element has no size'}`,
        );
    });
  };
  tellEmpty();
  await evaluate('molstarAppBack()');
  const controls: string[] = await evaluate(ControlNames);
  const pressed: Pressed[] = [];
  const shot = async () => (await page.send('Page.captureScreenshot', { format: 'png' })).data as string;
  let words: string = o.press?.length ? await evaluate(SettledWords) : '';
  for (const [i, control] of (o.press ?? []).entries()) {
    const before = await shot();
    const set = await evaluate(setControl(control));
    const at = set ?? (await evaluate(findControl(control)));
    if (at.problem) {
      pressed.push({ control, problem: at.problem, now: [], gone: [], looksChanged: false });
      continue;
    }
    if (!set) {
      const mouse = { x: at.x, y: at.y, button: 'left', clickCount: 1 };
      await page.send('Input.dispatchMouseEvent', { ...mouse, type: 'mousePressed' });
      await page.send('Input.dispatchMouseEvent', { ...mouse, type: 'mouseReleased' });
    }
    const next: string = await evaluate(SettledWords);
    const after = await shot();
    if (o.screenshot)
      await writeOne(o.screenshot.replace(/(\.\w+)?$/, `-${i + 1}$1`), new Uint8Array(Buffer.from(after, 'base64')));
    pressed.push({
      control,
      now: linesOnlyIn(next, words),
      gone: linesOnlyIn(words, next),
      looksChanged: before !== after && (await evaluate(areDifferent(before, after))),
    });
    words = next;
  }
  // (a page may make its picture only when it is pressed: one behind a still)
  if (!seen.boxes.length && pressed.length) {
    const later = await inTime(evaluate(Look.replaceAll('TIMEOUT', String(timeout))), timeout + 15_000);
    if (later !== Late && later.boxes.length) {
      seen = later;
      await evaluate(CanvasesAlone);
      drawn = await drawnIn(seen);
      await evaluate('molstarAppBack()');
      tellEmpty();
    }
  }
  if (!seen.boxes.length) errors.add('There is no picture of Mol* in the page');
  return {
    from,
    ok: !asked.size && !missing.size && !errors.size && drawn.every(Boolean) && !pressed.some((p) => p.problem),
    shows: seen.shows.map((s: { text: string }) => s.text),
    drawn,
    controls,
    pressed,
    asked: [...asked],
    missing: [...missing],
    errors: [...errors],
  } satisfies Opened;
}

/** The step for each thing that a page lacks. */
function nextOf(opened: readonly Opened[], isSource: boolean): string[] {
  const asked = new Set(opened.flatMap((o) => o.asked));
  const next = new Set<string>();
  const data: string[] = [];
  for (const name of new Set(opened.flatMap((o) => o.missing)))
    next.add(
      `${name} is not beside the page: put it in the app's folder, then pack again (a file only its scripts put together: with --data ./${name}).`,
    );
  for (const address of asked) {
    if (molstarAddress(address) || storyAddress(address))
      next.add('Mol* is read from the network: molstar-app pack <app> -o <out> puts it in.');
    else if (/\.(?:m?js|css|woff2?|ttf)(?:[?#]|$)/i.test(address) || /fonts\.googleapis/.test(address))
      next.add(
        `${address} is read from the network: name it in the page's HTML or by an import, and pack brings it in.`,
      );
    else if (isAsset(address))
      next.add(`${address} is read from the network by a script: put the file in the app's folder and name it there.`);
    else data.push(address);
  }
  const errors = opened.flatMap((o) => o.errors);
  const packed = errors.flatMap((e) => /(\.\/\S+) is not packed with this page/.exec(e)?.[1] ?? []);
  // an entry by its id: its address may be the first of two
  const ids = errors.flatMap((e) => /structure\('([^']+)'\)/.exec(e)?.[1] ?? []).filter(isEntry);
  const isOfId = (address: string) => ids.some((id) => address.toLowerCase().includes(id.toLowerCase()));
  const lacks = [...new Set([...ids, ...data.filter((d) => !isOfId(d)), ...packed])];
  if (lacks.length) {
    const names = lacks.map((d) => `'${d}'`);
    next.add(
      `Pack the app again with what it read: molstar-app pack <app> -o <out> ${names.map((d) => `--data ${d}`).join(' ')}`,
    );
    next.add(`Or, where the page has a data folder of its own: molstar-app data <that folder> ${names.join(' ')}`);
  }
  if (errors.some((e) => /did not answer in|not ready in time/.test(e)))
    next.add('On a busy or a slow computer it may only need longer: --timeout 120.');
  const isBehind = (o: Opened) => o.errors.some((e) => e.startsWith('There is no picture')) && !o.pressed.length;
  if (opened.some((o) => isBehind(o) && o.controls.length))
    next.add('Where the picture comes only when something is pressed, press it: --press.');
  if (isSource)
    next.add(
      'A browser runs no TypeScript, so this is an app to pack first: molstar-app pack <app> -o <out>, then check <out>.',
    );
  const isOfModules = opened.some(
    (o) => o.from === 'disk' && o.errors.some((e) => /access to script/i.test(e) && /origin 'null'/.test(e)),
  );
  if (isOfModules)
    next.add(
      'It is made of module scripts (a build of Vite is), which a browser runs from a server only: put it on one (check --from server tries it so), or make it open by a double click: molstar-app pack <this folder> -o <out>.',
    );
  else if (opened.some((o) => o.from === 'disk' && o.errors.some((e) => /origin 'null'/.test(e))))
    next.add(
      'A script of the page reads a file by itself, which a page from a disk may not: pack the app and check what it made: there a <script type="module"> reads a packed file by its own fetch, a plain script by `(await molstar.files.get(\'./my.json\')).json()`.',
    );
  return [...next];
}
