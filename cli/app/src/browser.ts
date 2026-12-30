/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// An installed browser of the Chrome family, driven by its own protocol: nothing to install for `check`.

import { type ChildProcess, spawn } from 'node:child_process';
import { existsSync, rmSync } from 'node:fs';
import { mkdtemp, readdir, rm } from 'node:fs/promises';
import { homedir, tmpdir } from 'node:os';
import { delimiter, join } from 'node:path';
import { ExitCode, Failure } from './failure.js';

const Mac = ['Google Chrome', 'Chromium', 'Microsoft Edge', 'Brave Browser', 'Google Chrome Canary'];
const Names = [
  'google-chrome',
  'google-chrome-stable',
  'chromium',
  'chromium-browser',
  'microsoft-edge',
  'brave-browser',
];

/** The browser to run: `given`, `CHROME_PATH`, one installed, or one that Playwright has downloaded. */
export async function findBrowser(given?: string): Promise<string> {
  const named = given ?? process.env.CHROME_PATH;
  if (named) {
    if (existsSync(named)) return named;
    throw new Failure(`There is no browser at ${named}`, ExitCode.NoBrowser);
  }
  const { env, platform } = process;
  const places =
    platform === 'darwin'
      ? ['/Applications', join(homedir(), 'Applications')].flatMap((at) =>
          Mac.map((name) => join(at, `${name}.app/Contents/MacOS/${name}`)),
        )
      : platform === 'win32'
        ? [env.PROGRAMFILES, env['PROGRAMFILES(X86)'], env.LOCALAPPDATA].flatMap((at) =>
            at
              ? ['Google/Chrome/Application/chrome.exe', 'Microsoft/Edge/Application/msedge.exe'].map((p) =>
                  join(at, p),
                )
              : [],
          )
        : (env.PATH ?? '').split(delimiter).flatMap((at) => Names.map((name) => join(at, name)));
  const found = places.find((p) => existsSync(p)) ?? (await playwrights());
  if (found) return found;
  throw new Failure('No browser was found, so nothing was checked', ExitCode.NoBrowser, [
    'Install Chrome, Chromium or Edge, or give --browser <path> (or CHROME_PATH).',
  ]);
}

async function playwrights(): Promise<string | undefined> {
  const { env, platform } = process;
  const root =
    env.PLAYWRIGHT_BROWSERS_PATH ??
    (platform === 'darwin'
      ? join(homedir(), 'Library/Caches/ms-playwright')
      : platform === 'win32'
        ? join(env.LOCALAPPDATA ?? homedir(), 'ms-playwright')
        : join(homedir(), '.cache/ms-playwright'));
  const folders = (await readdir(root).catch(() => []))
    .filter((n) => /^chromium/.test(n))
    .sort()
    .reverse();
  for (const folder of folders)
    for (const entry of await readdir(join(root, folder), { recursive: true }).catch(() => []))
      if (
        /(?:^|[\\/])(?:chrome|chrome-headless-shell|headless_shell|Chromium|Google Chrome for Testing)(?:\.exe)?$/.test(
          entry,
        )
      ) {
        const path = join(root, folder, entry);
        if (!/\.app$/.test(path) && existsSync(path)) return path;
      }
  return undefined;
}

const Signals = ['SIGINT', 'SIGTERM', 'SIGHUP'] as const;

type Params = Record<string, any>;
type Listener = (params: Params) => void;

/** One page of the browser. */
export interface BrowserPage {
  send(method: string, params?: Params): Promise<any>;
  on(method: string, listener: Listener): void;
}

/** Runs `work` with a new page in a browser of its own, whose profile goes with it. */
export async function withPage<T>(
  path: string,
  work: (page: BrowserPage) => Promise<T>,
  { hasNetwork = false }: { readonly hasNetwork?: boolean } = {},
): Promise<T> {
  const profile = await mkdtemp(join(tmpdir(), 'molstar-app-'));
  let child: ChildProcess | undefined;
  let socket: WebSocket | undefined;
  // a command that is stopped, or fails elsewhere, leaves no browser and no profile
  const atExit = () => {
    child?.kill('SIGKILL');
    try {
      rmSync(profile, { recursive: true, force: true, maxRetries: 5, retryDelay: 50 });
    } catch {
      // (the browser's helpers may still write to it)
    }
  };
  const onSignal = (signal: NodeJS.Signals) => process.exit(signal === 'SIGINT' ? 130 : 143);
  process.once('exit', atExit);
  for (const s of Signals) process.once(s, onSignal);
  try {
    child = spawn(
      path,
      [
        '--headless=new',
        '--remote-debugging-port=0',
        `--user-data-dir=${profile}`,
        '--no-first-run',
        '--no-default-browser-check',
        '--disable-extensions',
        '--disable-background-networking',
        '--disable-component-update',
        '--disable-sync',
        '--hide-scrollbars',
        '--mute-audio',
        // a graphics card is not to be counted on, but a Mac has one: a picture by software takes seconds a frame
        `--use-angle=${process.platform === 'darwin' ? 'metal' : 'swiftshader'}`,
        '--enable-unsafe-swiftshader',
        '--window-size=1280,800',
        // (in a container: as root the browser has no sandbox to give, and its shared memory is small)
        ...(process.platform === 'linux' ? ['--disable-dev-shm-usage'] : []),
        ...(process.platform === 'linux' && process.getuid?.() === 0 ? ['--no-sandbox'] : []),
        // no name is looked up: what a page asks of the network fails, whoever asks it (a worker too)
        ...(hasNetwork ? [] : ['--host-resolver-rules=MAP * ~NOTFOUND , EXCLUDE 127.0.0.1']),
        'about:blank',
      ],
      { stdio: ['ignore', 'ignore', 'pipe'] },
    );
    const address = await addressOf(child, path);
    socket = new WebSocket(address);
    await new Promise<void>((done, fail) => {
      socket!.onopen = () => done();
      socket!.onerror = () => fail(new Failure('The browser does not answer', ExitCode.NoBrowser));
    });
    const waiting = new Map<number, { done(v: any): void; fail(e: Error): void }>();
    const listeners = new Map<string, Listener[]>();
    socket.onmessage = ({ data }) => {
      const m = JSON.parse(String(data));
      if (m.id === undefined) return listeners.get(m.method)?.forEach((l) => l(m.params));
      const w = waiting.get(m.id);
      waiting.delete(m.id);
      if (m.error) w?.fail(new Error(`${m.error.message}`));
      else w?.done(m.result);
    };
    socket.onclose = () => {
      for (const w of waiting.values()) w.fail(new Error('The browser closed'));
      waiting.clear();
    };
    let id = 0;
    const ask = (method: string, params: Params = {}, sessionId?: string) =>
      new Promise<any>((done, fail) => {
        waiting.set(++id, { done, fail });
        socket!.send(JSON.stringify({ id, method, params, ...(sessionId ? { sessionId } : {}) }));
      });
    const { targetId } = await ask('Target.createTarget', { url: 'about:blank' });
    const { sessionId } = await ask('Target.attachToTarget', { targetId, flatten: true });
    return await work({
      send: (method, params) => ask(method, params, sessionId),
      on: (method, listener) => void listeners.set(method, [...(listeners.get(method) ?? []), listener]),
    });
  } finally {
    socket?.close();
    // (a helper of the browser may keep it open after the browser ended)
    child?.stderr?.destroy();
    if (child && child.exitCode === null && child.signalCode === null) {
      const ended = new Promise((done) => child!.once('exit', done));
      child.kill();
      const forced = setTimeout(() => child!.kill('SIGKILL'), 3000);
      await ended;
      clearTimeout(forced);
    }
    await rm(profile, { recursive: true, force: true, maxRetries: 5, retryDelay: 100 }).catch(() => {});
    process.off('exit', atExit);
    for (const s of Signals) process.off(s, onSignal);
  }
}

function addressOf(child: ChildProcess, path: string): Promise<string> {
  return new Promise((done, fail) => {
    let said = '';
    const no = (why: string) => {
      clearTimeout(late);
      fail(new Failure(`The browser ${path} did not start: ${why}`, ExitCode.NoBrowser));
    };
    const late = setTimeout(() => no('no answer in 30 s'), 30_000);
    child.on('error', (e) => no(e.message));
    child.on('exit', () => no(said.trim().split('\n').slice(-2).join(' ') || 'it ended'));
    child.stderr!.on('data', (d) => {
      said = (said + d).slice(-4000);
      const m = /DevTools listening on (ws:\S+)/.exec(said);
      if (!m) return;
      clearTimeout(late);
      done(m[1]);
    });
  });
}
