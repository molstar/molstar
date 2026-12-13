/**
 * Copyright (c) 2018-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The `fs` module a Node.js host gives (`setFSModule` of `util/data-source`), read by the downloads of `file://` URLs
// and the range reads of them. Not published (`./util/internal/*` is not exported): `setFSModule` is the public setter.

let _fs: typeof import('fs') | undefined;

export function getFS() {
  if (!_fs) {
    throw new Error(
      "When running in Node.js and reading from files, call mol-util/data-source's setFSModule function first.",
    );
  }
  return _fs;
}

/** Sets the module; `undefined` unsets it (a test restoring a host that had none). */
export function setFS(fs: typeof import('fs') | undefined) {
  _fs = fs;
}

/**
 * The path a `file://` URL names, for `fs`: its pathname alone (a `?` or `#` and what follows is no part of the path,
 * as `fileURLToPath` reads it: kept, `x#/../../secret` would reach above a folder that a check of the pathname
 * confined it to), its escapes decoded (`%20`, as `pathToFileURL` writes them; kept where one is not an escape), a
 * Windows drive's leading slash dropped (`file:///C:/data/a.cif` is `C:/data/a.cif`, which `fs` reads; `/C:/...` it
 * does not) and another machine's host kept as a UNC path (`//host/share/a`). Without `node:url`, which the browser
 * bundle does not have.
 */
export function fileUrlPath(url: string) {
  // a relative path written after the scheme (`file://./a.cif`, `file://../a.cif`): as written, not a host `.`
  const rest = url.substring('file://'.length);
  if (/^\.\.?[\\/]/.test(rest)) {
    const relative = rest.replace(/[?#].*$/s, '');
    try {
      return decodeURIComponent(relative);
    } catch {
      return relative;
    }
  }
  let host = '';
  let path: string;
  try {
    const u = new URL(url);
    host = u.host;
    path = u.pathname;
  } catch {
    // not a URL the parser reads: the text after the scheme, up to a query or fragment
    path = url.substring('file://'.length).replace(/[?#].*$/s, '');
  }
  try {
    path = decodeURIComponent(path);
  } catch {
    // a `%` not followed by an escape: a path written into the URL as is
  }
  if (host !== '' && host !== 'localhost') return `//${host}${path}`;
  return /^\/[A-Za-z]:[\\/]/.test(path) ? path.slice(1) : path;
}
