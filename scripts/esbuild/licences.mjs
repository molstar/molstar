/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import fs from 'node:fs';
import path from 'node:path';

/** The file a production build writes beside an app's entries. */
export const LicencesFile = 'THIRD-PARTY-LICENSES.txt';

/**
 * The folder of the third-party package that holds a bundled input (a metafile's input path, from `root`): the package
 * after its last `node_modules/`; undefined for the workspace's own sources, for a plugin's virtual input and for a module
 * the bundle leaves out (`(disabled):`, a package's `browser: false`).
 */
export function packageDirOfInput(root, input) {
  if (input.startsWith('(disabled):')) return undefined;
  const file = input.replace(/^[\w-]+:/, '').replace(/\\/g, '/');
  const at = file.lastIndexOf('node_modules/');
  if (at < 0) return undefined;
  const parts = file.slice(at + 'node_modules/'.length).split('/');
  const n = parts[0].startsWith('@') ? 2 : 1;
  if (parts.length <= n || parts[0].startsWith('.')) return undefined;
  return path.resolve(root, file.slice(0, at + 'node_modules/'.length) + parts.slice(0, n).join('/'));
}

const LicenceFileName = /^(licen[cs]e|copying|notice)([.-].*)?$/i;

function licenceId(manifest) {
  const { license, licenses } = manifest;
  if (typeof license === 'string') return license;
  if (license?.type) return license.type;
  if (Array.isArray(licenses) && licenses.length) return licenses.map((l) => l.type ?? l).join(' OR ');
  return 'not stated';
}

/**
 * The third-party packages of a build, by name and version: the packages of every bundled input (`inputs`, the
 * metafiles' input paths from `root`) and of every copied file (`copied`: `{ name, packageDir }`), each with its
 * licence id and the text of its licence and notice files.
 */
export function collectLicences(root, inputs, copied = []) {
  const byDir = new Map();
  const add = (dir) => {
    if (!byDir.has(dir)) byDir.set(dir, { dir, copied: [] });
    return byDir.get(dir);
  };
  for (const input of inputs) {
    const dir = packageDirOfInput(root, input);
    if (dir) add(fs.realpathSync(dir)).bundled = true;
  }
  for (const { name, packageDir } of copied) add(fs.realpathSync(packageDir)).copied.push(name);
  // one entry a name and version (a package installed twice at one version): how each copy ships, merged
  const byKey = new Map();
  for (const { dir, bundled, copied } of byDir.values()) {
    const manifest = JSON.parse(fs.readFileSync(path.join(dir, 'package.json'), 'utf8'));
    const key = `${manifest.name}@${manifest.version}`;
    const known = byKey.get(key);
    if (known) {
      known.bundled ||= !!bundled;
      known.copied.push(...copied);
      continue;
    }
    const files = fs
      .readdirSync(dir)
      .filter((f) => LicenceFileName.test(f) && fs.statSync(path.join(dir, f)).isFile())
      .sort();
    byKey.set(key, {
      name: manifest.name,
      version: manifest.version,
      licence: licenceId(manifest),
      bundled: !!bundled,
      copied: [...copied],
      texts: files.map((f) => ({ file: f, text: fs.readFileSync(path.join(dir, f), 'utf8').trim() })),
    });
  }
  return [...byKey.values()]
    .map((p) => ({ ...p, copied: p.copied.sort() }))
    .sort((a, b) => a.name.localeCompare(b.name) || a.version.localeCompare(b.version));
}

/** The licences file's text: a heading, then each package's line, how it ships and its licence files' text. */
export function formatLicences(appName, packages) {
  const lines = [
    `Third-party software in ${appName}'s build: ${packages.length} package${packages.length === 1 ? '' : 's'}.`,
    "The app's own code and the Mol* packages are MIT licensed (the repository's LICENSE).",
  ];
  for (const p of packages) {
    const ships = [...(p.bundled ? ['bundled'] : []), ...p.copied.map((c) => `copied as ${c}`)].join(', ');
    lines.push('', '='.repeat(80), `${p.name} ${p.version}`, `Licence: ${p.licence}`, `Shipped: ${ships}`);
    if (!p.texts.length) lines.push('', '(no licence file in the package)');
    for (const { file, text } of p.texts) lines.push('', `--- ${file} ---`, text);
  }
  return `${lines.join('\n')}\n`;
}
