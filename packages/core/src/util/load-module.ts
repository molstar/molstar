/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

/** What a browser says of a module that did not come, whatever the cause (Chrome and Firefox add its address). */
const NotLoaded =
  /Failed to fetch dynamically imported module|error loading dynamically imported module|Importing a module script failed/i;

/** A lazy module that is no longer there: the page was deployed anew since it was opened. Only a reload helps. */
export class GoneModuleError extends Error {
  constructor(cause: unknown) {
    super('the page was updated since it was opened; reload it', { cause });
    this.name = 'GoneModuleError';
  }
}

/** A lazy module that did not come, and nothing tells why: a network that failed, or a page updated since. */
export class PerhapsGoneModuleError extends Error {
  constructor(cause: unknown) {
    super(cause instanceof Error ? cause.message : String(cause), { cause });
    this.name = 'PerhapsGoneModuleError';
  }
}

/** `import('./part.js')` as `load`; one that fails for good (`GoneModuleError`, `PerhapsGoneModuleError`) is told from a network that failed. */
export async function loadModule<T>(load: () => Promise<T>): Promise<T> {
  try {
    return await load();
  } catch (e) {
    const gone = await isGone(e);
    throw gone === true ? new GoneModuleError(e) : gone ? new PerhapsGoneModuleError(e) : e;
  }
}

/**
 * Whether the server answers and has no such module; `perhaps` where it does not tell: one that takes no `HEAD` or hides
 * what it has not, one of another origin that lets no page ask, and Safari, which names no address (the page's own is
 * asked for then: the network is back, or never was away).
 */
async function isGone(e: unknown): Promise<boolean | 'perhaps'> {
  const message = e instanceof Error ? e.message : '';
  if (!NotLoaded.test(message)) return false;
  const page = globalThis.location?.href;
  const named = /https?:\/\/[^\s"']+/.exec(message)?.[0];
  const url = named ?? page;
  if (!url || !/^https?:/.test(url)) return false;
  try {
    // biome-ignore lint/style/noRestrictedGlobals: the page's own module, asked for a moment ago by its `import`
    const r = await fetch(url, { method: 'HEAD', cache: 'no-store', signal: AbortSignal.timeout(5000) });
    if (!named) return r.ok && 'perhaps';
    if (Untold.has(r.status)) return 'perhaps';
    // a server may answer a page of its own for what it has not
    return r.status === 404 || r.status === 410 || (r.ok && !/script/i.test(r.headers.get('content-type') ?? ''));
  } catch (refused) {
    // CORS refuses in the words of a network that failed: of another origin the two are not told apart
    const isOther = !!named && !!page && new URL(named).origin !== new URL(page).origin;
    return isOther && refused instanceof TypeError && globalThis.navigator?.onLine !== false && 'perhaps';
  }
}

/** The answers to a `HEAD` that do not say whether the file is there: forbidden, no such method. */
const Untold: ReadonlySet<number> = new Set([403, 405, 501]);
