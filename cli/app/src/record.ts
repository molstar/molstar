/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `--record`: a page run once in a browser with its network, its buttons pressed, and what it reads written down. For
// what its code puts together as it runs, which reading the code does not find.

import { basename, dirname, join, resolve } from 'node:path';
import { type BrowserPage, findBrowser, withPage } from './browser.js';
import { inTime, Late, Look, serve } from './check.js';
import { isFolder, readIf } from './disk.js';
import { ExitCode, Failure } from './failure.js';

export interface Recorded {
  /** What it read as data, as `--data` takes it: absolute, or `./my.json` of the page's own. */
  readonly read: readonly string[];
  /** What no package can have: a question to a server, a part of a file. */
  readonly live: readonly string[];
  /** The buttons pressed, by their words. */
  readonly pressed: readonly string[];
  readonly errors: readonly string[];
}

export interface RecordOptions {
  /** A page that runs from a server, or its folder. */
  readonly page: string;
  readonly browser?: string;
  /** How long it has to draw, ms. */
  readonly timeout?: number;
}

/** In the page: the next button of its own to press, by its words; none left: null. Mol*'s are in shadow roots. */
const PressNext = `(() => {
  const seen = (globalThis.__molstarAppPressed ??= new Set());
  const nameOf = (e) => (e.ariaLabel || e.textContent || e.title || '').trim().replace(/\\s+/g, ' ').slice(0, 60);
  for (const e of document.querySelectorAll('button, [role=button], [role=tab], input[type=checkbox], input[type=radio]')) {
    if (e.disabled || !e.checkVisibility() || (e.form && e.type === 'submit' && e.localName === 'button' && e.hasAttribute('type'))) continue;
    // (a list drawn again has new elements of the same words)
    const key = e.id || nameOf(e) || e.outerHTML.slice(0, 200);
    if (seen.has(key)) continue;
    seen.add(key);
    e.click();
    return nameOf(e) || e.localName;
  }
  return null;
})()`;

/** Presses at most: a table of a thousand rows has a button in each. */
const MostPresses = 60;

export async function record(options: RecordOptions): Promise<Recorded> {
  const given = resolve(options.page);
  const page = (await isFolder(given)) ? join(given, 'index.html') : given;
  if (!(await readIf(page))) throw new Failure(`${page} is not there`, ExitCode.Usage);
  const browser = await findBrowser(options.browser);
  const server = await serve(dirname(page));
  try {
    return await withPage(
      browser,
      (p) => run(p, server.address, encodeURIComponent(basename(page)), options.timeout ?? 60_000),
      { hasNetwork: true },
    );
  } finally {
    server.close();
  }
}

async function run(page: BrowserPage, folder: string, name: string, timeout: number): Promise<Recorded> {
  const read = new Set<string>();
  const live = new Set<string>();
  const errors = new Set<string>();
  const open = new Set<string>();
  let last = Date.now();
  page.on('Network.requestWillBeSent', ({ requestId, request, type, redirectResponse }) => {
    last = Date.now();
    open.add(requestId);
    // (another address of the same file)
    if (redirectResponse || (type !== 'XHR' && type !== 'Fetch') || !/^https?:/.test(request.url)) return;
    const address = request.url.startsWith(folder)
      ? `./${decodeURI(request.url.slice(folder.length)).replace(/[?#].*$/, '')}`
      : request.url.replace(/#.*$/, '');
    const isPart = Object.keys(request.headers).some((h) => h.toLowerCase() === 'range');
    if (request.method === 'GET' && !isPart) read.add(address);
    else if (request.method !== 'OPTIONS') live.add(`${address} (${isPart ? 'a part of it' : request.method})`);
  });
  const ended = ({ requestId }: { requestId?: string }) => {
    last = Date.now();
    open.delete(requestId!);
  };
  page.on('Network.loadingFinished', ended);
  page.on('Network.loadingFailed', ended);
  page.on('Runtime.exceptionThrown', ({ exceptionDetails: d }) =>
    errors.add((d.exception?.description ?? d.text).split('\n')[0]),
  );
  page.on('Page.javascriptDialogOpening', () => {
    page.send('Page.handleJavaScriptDialog', { accept: false }).catch(() => {});
  });
  for (const domain of ['Page', 'Runtime', 'Network']) await page.send(`${domain}.enable`);
  // (a button may save a file)
  await page.send('Browser.setDownloadBehavior', { behavior: 'deny' }).catch(() => {});
  const until = Date.now() + timeout;
  /** Until nothing is asked for a moment. */
  const quiet = async (most: number) => {
    const end = Date.now() + most;
    while (Date.now() < end && (open.size || Date.now() - last < 500)) await new Promise((r) => setTimeout(r, 100));
  };
  const evaluate = async (expression: string) => {
    const { result } = await page.send('Runtime.evaluate', { expression, awaitPromise: true, returnByValue: true });
    return result?.value;
  };
  const loaded = new Promise<void>((done) => page.on('Page.domContentEventFired', () => done()));
  await inTime(page.send('Page.navigate', { url: folder + name }), timeout);
  await inTime(loaded, timeout);
  const seen = await inTime(evaluate(Look.replaceAll('TIMEOUT', String(timeout))), timeout + 15_000);
  if (seen === Late) errors.add('The page did not answer in time');
  await quiet(10_000);
  const pressed: string[] = [];
  // (each has its reads; as long again as the page had to draw)
  while (pressed.length < MostPresses && Date.now() < until + timeout) {
    last = Date.now();
    const words = await inTime(evaluate(PressNext), 10_000);
    if (typeof words !== 'string') break;
    pressed.push(words);
    await quiet(15_000);
  }
  return { read: [...read].sort(), live: [...live], pressed, errors: [...errors] };
}
