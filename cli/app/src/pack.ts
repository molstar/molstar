/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `pack`: the steps in order over an app's folder. Everything is made in memory and written last, so a pack that fails
// leaves nothing; the app itself is only read.

import { realpath } from 'node:fs/promises';
import { basename, dirname, join, resolve } from 'node:path';
import {
  type DataFile,
  type DataLayout,
  dataTable,
  inlinePage,
  type Tag,
  tagsOf,
  zipFiles,
} from '@molstar/app-export-extension';
import { type Bundled, bundle, bundleStyle, codeOf, licencesOf, type ModuleScript, plainCode } from './bundle.js';
import { findData, isAddress, readNamed } from './data.js';
import {
  download,
  type Files,
  filesUnder,
  gzipSize,
  isFolder,
  Mark,
  readIf,
  sizeWord,
  writeFolder,
  writeOne,
} from './disk.js';
import type { EntryReader } from './entries.js';
import { ExitCode, Failure, messageOf } from './failure.js';
import { type MolstarFiles, molstarAddress, molstarFiles, ScriptFile } from './molstar-files.js';

export interface PackOptions {
  /** A folder with an `index.html`, or a page. */
  readonly app: string;
  /** A folder, a `.zip` or an `.html`. */
  readonly out: string;
  readonly layout?: DataLayout;
  /** Entries, addresses and files (from the app's folder) beside those its code names. */
  readonly data?: readonly string[];
  /** Keep the app's source in the package (default true; never in an `.html`). */
  readonly source?: boolean;
  /** What cannot be read stays outside, told, instead of failing the pack. */
  readonly allowNetwork?: boolean;
  /** A folder `build/view` of `molstar`, instead of the command's own. */
  readonly molstar?: string;
  /** More conditions for the exports of npm packages. */
  readonly conditions?: readonly string[];
  readonly entries?: EntryReader;
}

export interface PackedItem {
  /** Its place in the package. */
  readonly name: string;
  readonly size: number;
  /** Where it came from. */
  readonly from?: string;
}

export interface PackReport {
  readonly out: string;
  readonly layout: DataLayout;
  readonly size: number;
  /** What a visitor's browser takes to show it, gzipped as servers send it: all but the source. */
  readonly gzipped: number;
  /** How Mol* is in it: `ready-made` (the file of `molstar`), `bundled` (what the app imports of it) or `none`. */
  readonly molstar: 'ready-made' | 'bundled' | 'none';
  readonly data: readonly PackedItem[];
  readonly brought: readonly string[];
  readonly notes: readonly string[];
  /** What stays outside (`allowNetwork`). */
  readonly left: readonly string[];
}

/** A file larger than this is refused by some hosts and by GitHub's page for uploads. */
const LargeFile = 25 * 1024 * 1024;
const Skipped = (name: string) =>
  name === 'node_modules' || name === '.git' || name === '.DS_Store' || /^\.env/.test(name);
const isOutside = (address: string) => /^(?:https?:)?\/\//i.test(address);
const isInline = (address: string) => /^(?:data|blob|about|javascript|mailto):|^#|^$/i.test(address);
const encode = (text: string) => new TextEncoder().encode(text);
const clean = (address: string) => decodeURIComponent(address.replace(/[?#].*$/, '')).replace(/^(?:\.?\/)+/, '');

export async function pack(options: PackOptions): Promise<PackReport> {
  const { out, allowNetwork = false } = options;
  const kind = /\.zip$/i.test(out) ? 'zip' : /\.html?$/i.test(out) ? 'html' : 'folder';
  const layout = options.layout ?? 'file';
  if (kind === 'html' && layout === 'modules')
    throw new Failure('One HTML file has no modules beside it', ExitCode.Usage, [
      'Leave --layout out, or give -o a folder or a .zip.',
    ]);

  const app = resolve(options.app);
  const isDir = await isFolder(app);
  const page = isDir ? join(app, 'index.html') : app;
  if (!isDir && !/\.html?$/i.test(app))
    throw new Failure(`${options.app} is no folder and no .html page`, ExitCode.Usage);
  const read = await readIf(page);
  if (!read)
    throw new Failure(`${page} is not there`, ExitCode.Usage, [
      'Give the folder that has the index.html. An app with a build: build it, then give its output (dist).',
    ]);
  const html = new TextDecoder().decode(read);
  // (the bundler tells files by their real places)
  const root = await realpath(dirname(page));
  if (kind === 'folder' && resolve(out) === dirname(page)) throw new Failure('-o is the app itself', ExitCode.Usage);

  const files: Files = new Map();
  const notes: string[] = [];
  const left = new Set<string>();
  const brought = new Set<string>();
  const failed: string[] = [];
  /** What cannot be had: left outside when that is allowed. */
  const miss = (address: string, why: string) => {
    if (allowNetwork && isOutside(address)) left.add(address);
    else failed.push(why);
  };

  const tags = tagsOf(html);
  const edits: { readonly tag: Tag; readonly text: string }[] = [];
  const imports = importsOf(tags);
  const own = (address: string) => readIf(join(root, clean(address)));

  // 1. The page's scripts
  const modules: { readonly tag: Tag; readonly script: ModuleScript }[] = [];
  const plain: string[] = [];
  let ready: MolstarFiles | undefined;
  const versions = new Set<string>();
  const readyMade = async (form: DataLayout) => {
    ready ??= await molstarFiles(form, options.molstar);
    return ready;
  };
  let hasScript = false;
  for (const tag of tags) {
    if (tag.name !== 'script') continue;
    const { src, type = '' } = tag.attributes;
    if (type === 'importmap') edits.push({ tag, text: '' });
    else if (type === 'module') {
      modules.push({
        tag,
        script: src === undefined ? { text: tag.text } : { src: isOutside(src) ? src : `./${clean(src)}` },
      });
    } else if (type && !/javascript/i.test(type)) continue;
    else if (src === undefined) plain.push(tag.text);
    else {
      const ours = molstarAddress(src);
      if (ours) {
        if (ours.version) versions.add(ours.version);
        if (layout === 'modules')
          throw new Failure(`The page takes Mol* by a plain script (${src}), which is one file`, ExitCode.Usage, [
            `Leave --layout modules out, or write: import { mount } from 'molstar' in a <script type="module">.`,
          ]);
        hasScript = true;
        edits.push({ tag, text: '<script src="molstar/molstar-view.global.js"></script>' });
      } else await takeFile(tag, 'src', src, 'scripts');
    }
  }

  let made: Bundled | undefined;
  if (modules.length) {
    // (one ready-made Mol*: the page's plain script is the module's too)
    const { names } = await readyMade(layout).catch((e) => {
      if (/["'`/]molstar\b/.test(html)) throw e;
      return { names: [] };
    });
    made = await bundle(
      modules.map((m) => m.script),
      { root, layout, isOneFile: kind === 'html', imports, names, conditions: options.conditions },
    );
    for (const [name, bytes] of made.files) files.set(name, bytes);
    for (const address of made.outside) brought.add(address);
    for (const address of made.molstar) {
      const { version } = molstarAddress(address) ?? {};
      if (version) versions.add(version);
    }
    notes.push(...made.warnings);
    const isReady = made.molstar.size > 0;
    if (isReady && made.hasMolstarPackages)
      notes.push(
        "Two copies of Mol* are in it: the ready-made one ('molstar') and its packages ('@molstar/…'). Import from one of the two.",
      );
    const style = made.files.has('app.css') ? '<link rel="stylesheet" href="app.css">\n' : '';
    const molstar =
      isReady && layout === 'file' && !hasScript ? `<script defer src="molstar/${ScriptFile}"></script>\n` : '';
    const script =
      layout === 'file' ? '<script defer src="app.js"></script>' : '<script type="module" src="app.js"></script>';
    modules.forEach(({ tag }, i) =>
      edits.push({ tag, text: i === modules.length - 1 ? style + molstar + script : '' }),
    );
  }
  const usesReady = hasScript || !!made?.molstar.size;
  if (usesReady) {
    const { files: own, version } = await readyMade(layout);
    for (const [name, bytes] of own) files.set(`molstar/${name}`, bytes);
    for (const said of versions)
      if (said !== version)
        notes.push(`The page names Mol* ${said}; ${version} is packed (--molstar <folder> for another).`);
  }

  // 2. Its styles, pictures and sounds
  /** A file the page names in `attribute`, at the same place or brought in under `folder`. */
  async function takeFile(tag: Tag, attribute: string, address: string, folder: string) {
    if (isInline(address)) return;
    if (!isOutside(address)) {
      const bytes = await own(address);
      if (!bytes) return miss(address, `${address}, which the page names, is not there`);
      files.set(clean(address), bytes);
      if (address.startsWith('/')) edits.push({ tag, text: withAttribute(html, tag, attribute, clean(address)) });
      return;
    }
    try {
      const { bytes, url } = await download(new URL(address, 'https://page.invalid/').href);
      const name = `${folder}/${basename(new URL(url).pathname) || 'file'}`;
      const free = files.has(name) ? `${folder}/${files.size}-${basename(name)}` : name;
      files.set(free, bytes);
      brought.add(address);
      edits.push({ tag, text: withAttribute(html, tag, attribute, free) });
    } catch (e) {
      miss(address, messageOf(e));
    }
  }
  let sheets = 0;
  for (const tag of tags) {
    const { name, attributes: a } = tag;
    if (name === 'link' && a.href !== undefined) {
      const rel = a.rel ?? '';
      if (/\bstylesheet\b/i.test(rel)) {
        const at = `styles/${++sheets}-${(clean(a.href).split('/').pop() || 'style').replace(/[^\w-]+/g, '-').replace(/-css$/, '')}.css`;
        try {
          const style = await bundleStyle(
            isOutside(a.href) ? new URL(a.href, 'https://x.invalid').href : `./${clean(a.href)}`,
            'app.css',
            {
              root,
              isOneFile: true,
            },
          );
          for (const [path, bytes] of style.files) files.set(path === 'app.css' ? at : path, bytes);
          for (const address of style.outside) brought.add(address);
          edits.push({ tag, text: withAttribute(html, tag, 'href', at) });
        } catch (e) {
          miss(a.href, messageOf(e));
        }
      } else if (/\bicon\b/i.test(rel)) await takeFile(tag, 'href', a.href, 'assets');
      // (hints for a network it does not ask)
      else if (/\b(?:preconnect|dns-prefetch|preload|modulepreload|prefetch)\b/i.test(rel))
        edits.push({ tag, text: '' });
    } else if (/^(?:img|audio|video|source|track)$/.test(name) && a.src) await takeFile(tag, 'src', a.src, 'assets');
    else if (name === 'a' && a.href && !isOutside(a.href) && !isInline(a.href) && /\.html?(?:[?#]|$)/i.test(a.href))
      notes.push(`The page links to ${a.href}, which is not in the package: pack it on its own.`);
  }

  // 3. Its data
  const code = (
    await Promise.all([
      ...(made?.sources ?? []).map(plainCode),
      ...modules.flatMap((m) => (m.script.text === undefined ? [] : [codeOf(m.script.text)])),
      ...plain.map((t) => codeOf(t, 'js')),
      ...[...files].filter(([n]) => n.startsWith('scripts/')).map(([, b]) => new TextDecoder().decode(b)),
    ])
  ).join('\n');
  const found = await findData(code, async (path) => !!(await own(path)));
  const data = new Map<string, { readonly file: DataFile; readonly from: string }>();
  const readData = async (named: string, from: string) => {
    try {
      const context = { from: root, page: root, ...(options.entries ? { entries: options.entries } : {}) };
      for (const file of await readNamed([named], context)) data.set(file.address, { file, from });
    } catch (e) {
      // an entry's address is not known where it cannot be read
      if (allowNetwork) left.add(named);
      else failed.push(messageOf(e));
    }
  };
  await Promise.all([
    ...found.entries.map((id) => readData(id, id)),
    ...found.addresses.map((address) => readData(address, address)),
    ...found.files.map(async (path) => {
      const bytes = await own(path);
      const address = `./${clean(path)}`;
      if (bytes) data.set(address, { file: { address, bytes }, from: clean(path) });
    }),
  ]);
  for (const named of options.data ?? []) await readData(isAddress(named) ? named : named.replace(/^\/+/, ''), named);
  if (failed.length)
    throw new Failure(
      `${failed.length === 1 ? 'Something' : 'Some things'} the app needs cannot be packed:\n  ${failed.join('\n  ')}`,
      ExitCode.Io,
      ['Correct the name, or give --allow-network to leave it on the network (the app then needs one).'],
    );

  const packed = [...data.values()].sort((a, b) => (a.file.address < b.file.address ? -1 : 1));
  // (in modules, a file of the page's own stays where its code reads it)
  const beside = layout === 'modules' ? packed.filter((d) => d.file.address.startsWith('./')) : [];
  for (const { file } of beside) files.set(clean(file.address), file.bytes);
  const tabled = packed.filter((d) => !beside.includes(d)).map((d) => d.file);
  if (tabled.length) for (const [name, bytes] of dataTable(tabled, layout).files) files.set(`data/${name}`, bytes);

  // 4. The page
  let text = applied(html, edits);
  if (tabled.length) text = inHead(text, '<script src="data/files.js"></script>');
  files.set('index.html', encode(text));

  const licences = made?.packages.size ? await licencesOf(made.packages) : '';
  if (licences) files.set('LICENSES.txt', encode(licences));

  let result: Files | Uint8Array;
  if (kind === 'html') {
    const inlined = await inlinePage(text, async (path) => files.get(path));
    for (const l of inlined.left) if (!left.has(l.address)) notes.push(`${l.address} is not in the page (${l.why})`);
    const said = [...(usesReady ? ['Mol*: MIT, https://molstar.org'] : []), licences].filter(Boolean).join('\n\n');
    // (its licences go with it: a comment of the page)
    const comment = said ? `\n<!--\n${said.replaceAll('--', '- -')}\n-->\n` : '';
    result = encode(inlined.html + comment);
  } else {
    if (options.source !== false)
      for (const [name, bytes] of await filesUnder(root, (n) => Skipped(n) || n === basename(out) || n === Mark))
        files.set(`source/${name}`, bytes);
    files.set('.nojekyll', new Uint8Array());
    files.set(
      Mark,
      encode(
        `${JSON.stringify({ madeBy: 'molstar-app pack', layout, data: packed.map((d) => d.file.address) }, undefined, 2)}\n`,
      ),
    );
    result = files;
  }

  const shown = [...files].filter(([name]) => !name.startsWith('source/') && name !== Mark);
  let size: number;
  if (result instanceof Uint8Array) {
    await writeOne(out, result);
    size = result.length;
  } else if (kind === 'zip') {
    const bytes = await zipFiles(result);
    await writeOne(out, bytes);
    size = bytes.length;
  } else {
    await writeFolder(out, result);
    size = [...result.values()].reduce((sum, b) => sum + b.length, 0);
  }
  for (const [name, bytes] of files)
    if (bytes.length > LargeFile)
      notes.push(
        `${name} is ${sizeWord(bytes.length)}: GitHub's upload page and Cloudflare Pages take files up to 25 MB.`,
      );
  if (kind === 'html' && size > LargeFile)
    notes.push(`The page is ${sizeWord(size)}: some hosts take files up to 25 MB.`);
  return {
    out,
    layout,
    size,
    gzipped: result instanceof Uint8Array ? gzipSize(result) : shown.reduce((sum, [, b]) => sum + gzipSize(b), 0),
    molstar: usesReady ? 'ready-made' : made?.hasMolstarPackages ? 'bundled' : 'none',
    data: packed.map(({ file, from }) => ({ name: file.address, size: file.bytes.length, from })),
    brought: [...brought],
    notes,
    left: [...left],
  };
}

function importsOf(tags: readonly Tag[]): Record<string, string> {
  const map = tags.find((t) => t.name === 'script' && t.attributes.type === 'importmap');
  if (!map) return {};
  try {
    return (JSON.parse(map.text) as { imports?: Record<string, string> }).imports ?? {};
  } catch {
    throw new Failure('The page’s import map is not JSON');
  }
}

/** The tag with another value of an attribute, and no check of the file's old bytes. */
function withAttribute(html: string, tag: Tag, attribute: string, value: string): string {
  return html
    .slice(tag.start, tag.end)
    .replace(/\s(?:integrity|crossorigin)(?:\s*=\s*(?:"[^"]*"|'[^']*'|[^\s"'>]+))?/gi, '')
    .replace(
      new RegExp(`(\\s${attribute}\\s*=\\s*)(?:"[^"]*"|'[^']*'|[^\\s"'>]+)`, 'i'),
      (_, before: string) => `${before}"${value.replaceAll('&', '&amp;').replaceAll('"', '&quot;')}"`,
    );
}

function applied(html: string, edits: readonly { readonly tag: Tag; readonly text: string }[]): string {
  let text = html;
  for (const { tag, text: by } of [...edits].sort((a, b) => b.tag.start - a.tag.start))
    text = text.slice(0, tag.start) + by + text.slice(tag.end);
  return text;
}

/** First of the head, before any script that reads it. */
function inHead(html: string, line: string): string {
  const at = tagsOf(html).find((t) => t.name === 'head') ?? tagsOf(html).find((t) => t.name === 'html');
  // (a page with no head begins with its doctype, which stays first)
  const from = at?.end ?? /^\s*(?:<!doctype[^>]*>)?/i.exec(html)![0].length;
  return `${html.slice(0, from)}\n${line}${html.slice(from)}`;
}
