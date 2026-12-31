/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `pack`: the steps in order over an app's folder. Everything is made in memory and written last, so a pack that fails
// leaves nothing; the app itself is only read.

import { mkdtemp, realpath, rm } from 'node:fs/promises';
import { tmpdir } from 'node:os';
import { basename, dirname, join, posix, relative, resolve } from 'node:path';
import {
  type DataFile,
  type DataLayout,
  type MolstarSize,
  dataTable,
  dataUrl,
  eachOfSet,
  FileAttributes,
  filePath,
  inlinePage,
  mediaType,
  NoteFile,
  noteText,
  readTable,
  sizeForCode,
  type Tag,
  tagsOf,
  withValue,
  zipFiles,
} from '@molstar/app-builder-extension';
import {
  type AssetReader,
  type Bundled,
  bundle,
  bundleStyle,
  codeOf,
  type ImportMap,
  licencesOf,
  type ModuleScript,
  plainCode,
  withAssets,
} from './bundle.js';
import { literalsOf } from './literals.js';
import { filesOfDocuments, findData, type FoundData, hasMolstar, isAddress, readNamed } from './data.js';
import {
  download,
  type Files,
  filesUnder,
  gzipSize,
  isFolder,
  isIn,
  isPrivate,
  Mark,
  markOf,
  posix as slashed,
  readIf,
  realOf,
  sizeWord,
  writeFolder,
  writeOne,
  writePage,
} from './disk.js';
import type { EntryReader } from './entries.js';
import { ExitCode, Failure, messageOf } from './failure.js';
import { ModuleFile, type MolstarFiles, molstarAddress, molstarFiles, ScriptFiles } from './molstar-files.js';
import { record } from './record.js';
import { StoryFile, StoryFolder, storyAddress, storyFiles } from './story-files.js';
import { isScene, withScenePage } from './template.js';

export interface PackOptions {
  /** A folder with an `index.html`, a page, or a scene alone: a MolViewSpec document, a session of the viewer. */
  readonly app: string;
  /** A folder, a `.zip` or an `.html`. */
  readonly out: string;
  readonly layout?: DataLayout;
  /** Entries, addresses and files (from the app's folder) beside those its code names. */
  readonly data?: readonly string[];
  /** Keep the app's source in the package (default true; never in an `.html`). */
  readonly source?: boolean;
  /** Run it once in a browser with its network, press its buttons, and pack what it read too. */
  readonly record?: boolean;
  /** The browser of `record`. */
  readonly browser?: string;
  /** What cannot be read stays outside, told, instead of failing the pack. */
  readonly allowNetwork?: boolean;
  /** All of Mol* in one file, else without what neither the code nor the data asks for. */
  readonly full?: boolean;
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
  /**
   * What a visitor's browser takes to show it, gzipped as servers send it: all but the source, and of Mol*'s modules
   * those of the first picture.
   */
  readonly gzipped: number;
  /** How Mol* is in it: `ready-made` (the file of `molstar`), `bundled` (what the app imports of it) or `none`. */
  readonly molstar: 'ready-made' | 'bundled' | 'none';
  /** Of a ready-made one in one file: `light` has no sequence viewer, particles or WebGPU. */
  readonly molstarSize?: MolstarSize;
  /** `<mvs-story>` is in it, which has a Mol* of its own. */
  readonly story: boolean;
  readonly data: readonly PackedItem[];
  /** The app's own files in `source/`. */
  readonly source: readonly string[];
  readonly brought: readonly string[];
  readonly notes: readonly string[];
  /** What stays outside (`allowNetwork`). */
  readonly left: readonly string[];
}

/** A file larger than this is refused by some hosts and by GitHub's page for uploads. */
const LargeFile = 25 * 1024 * 1024;
const isOutside = (address: string) => /^(?:https?:)?\/\//i.test(address);
const isInline = (address: string) => /^(?:data|blob|about|javascript|mailto):|^#|^$/i.test(address);
const encode = (text: string) => new TextEncoder().encode(text);
const asText = (bytes: Uint8Array) => new TextDecoder().decode(bytes);
const OutsideApp = Symbol('outside the app');

/** Packs an app, or a scene alone in a page of its own. */
export async function pack(options: PackOptions): Promise<PackReport> {
  if (isScene(options.app) && !(await isFolder(options.app)))
    return withScenePage(options.app, (app) => pack({ ...options, app }));
  if (!options.record) return packApp(options);
  // as it runs once packed, but for the data it lacks: an app as written may need the bundling to run at all
  const trial = await mkdtemp(join(tmpdir(), 'molstar-app-trial-'));
  try {
    const { record: _, ...rest } = options;
    await packApp({ ...rest, out: join(trial, 'app'), layout: 'file', source: false, allowNetwork: true });
    const { read, live, pressed, errors } = await record({
      page: join(trial, 'app'),
      ...(options.browser ? { browser: options.browser } : {}),
    });
    const report = await packApp({ ...rest, data: [...new Set([...(options.data ?? []), ...read])] });
    const words = pressed.length
      ? `${pressed.length} of its buttons pressed: ${pressed.slice(0, 8).join(', ')}`
      : 'no button in it';
    return {
      ...report,
      notes: [
        ...report.notes,
        `Run once, ${words}. It read ${read.length ? read.join(', ') : 'nothing more'}.`,
        ...live.map((l) => `It asked a server for ${l}, which no package has.`),
        ...errors.map((e) => `As it ran: ${e}`),
      ],
    };
  } finally {
    await rm(trial, { recursive: true, force: true });
  }
}

async function packApp(options: PackOptions): Promise<PackReport> {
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
    throw new Failure(
      `${options.app} is no folder, no .html page and no scene (.mvsj, .mvsx, .molsx, .molsj)`,
      ExitCode.Usage,
    );
  const read = await readIf(page);
  if (!read)
    throw new Failure(`${page} is not there`, ExitCode.Usage, [
      'Give the folder that has the index.html. An app with a build: build it, then give its output (dist).',
    ]);
  const html = new TextDecoder().decode(read);
  // (the bundler tells files by their real places)
  const root = await realpath(dirname(page));
  const realOut = await realOf(out);
  if (kind === 'folder' && isIn(realOut, root))
    throw new Failure(`The app is in ${out}, where the package would be written`, ExitCode.Usage, [
      'Give -o a new folder, outside the app or in it.',
    ]);

  const files: Files = new Map();
  const notes: string[] = [];
  const fromRoot = (path: string) => slashed(relative(root, path));
  const left = new Set<string>();
  const brought = new Set<string>();
  const failed: string[] = [];
  /** The app's own files that are in the package, from its folder. */
  const used = new Set<string>();
  const add = (name: string, bytes: Uint8Array) => {
    const there = files.get(name);
    if (there && Buffer.compare(there, bytes))
      throw new Failure(`Two files of the package would be ${name}: rename the app's own`, ExitCode.Usage);
    files.set(name, bytes);
  };
  /** What cannot be had: left outside when that is allowed. */
  const miss = (address: string, why: string) => {
    if (allowNetwork && isOutside(address)) left.add(address);
    else {
      failed.push(why);
      if (isOutside(address)) isNetworkMissed = true;
    }
  };
  let isNetworkMissed = false;

  const tags = tagsOf(html);
  /** What each changed tag is written as. */
  const written = new Map<Tag, string>();
  const setValue = (tag: Tag, attribute: string, value: string) =>
    written.set(tag, withValue(withoutCheck(written.get(tag) ?? html.slice(tag.start, tag.end)), attribute, value));
  const imports = importsOf(tags);
  for (const { name, attributes } of tags)
    if (name === 'base' && attributes.href !== undefined && !/^\.?\/?$/.test(attributes.href))
      throw new Failure(
        `The page reads its files from another place (<base href="${attributes.href}">)`,
        ExitCode.Usage,
        ['Take the <base> out and write the addresses from the page.'],
      );

  /** The place of a file of the app that the page reads by `address`. */
  const placeOf = (address: string): string | typeof OutsideApp => {
    const place = posix.normalize(filePath(address));
    return place === '..' || place.startsWith('../') ? OutsideApp : place;
  };
  const own = async (
    address: string,
  ): Promise<{ place: string; bytes: Uint8Array } | typeof OutsideApp | undefined> => {
    const place = placeOf(address);
    if (place === OutsideApp) return (await readIf(join(root, filePath(address)))) ? OutsideApp : undefined;
    const path = join(root, place);
    const bytes = await readIf(path);
    if (!bytes) return undefined;
    // (a link may lead out of the app)
    if (!isIn(root, await realpath(path))) return OutsideApp;
    return { place, bytes };
  };
  /** A file the page or its code names, at the same place in the package; the place, or undefined where there is none. */
  const keep = async (address: string): Promise<{ place: string; bytes: Uint8Array } | undefined> => {
    const found = await own(address);
    if (found === OutsideApp) {
      failed.push(`${address} is outside the app's folder: put it in the folder`);
      return undefined;
    }
    if (!found) return undefined;
    add(found.place, found.bytes);
    used.add(found.place);
    return found;
  };
  const toWorkers = new Set<string>();
  const asset: AssetReader = async (address, folder, isWorker) => {
    if (isOutside(address) || isInline(address)) return undefined;
    const isRooted = address.startsWith('/');
    const found = await own(isRooted ? address : posix.join(folder, address));
    if (!found || found === OutsideApp) return undefined;
    add(found.place, found.bytes);
    used.add(found.place);
    if (isWorker) toWorkers.add(found.place);
    else if (kind === 'html') return dataUrl(found.bytes, mediaType(found.place));
    // (the package may be in a folder of a site)
    if (!isRooted) return undefined;
    const from = posix.relative(folder, found.place);
    return from.startsWith('.') ? from : `./${from}`;
  };

  // 1. The page's scripts
  const modules: { readonly tag: Tag; readonly script: ModuleScript }[] = [];
  /** The plain scripts of the app's own. */
  const plain: string[] = [];
  /** What the page's own table of files has (the step `data`). */
  const before = new Map<string, DataFile>();
  let ready: MolstarFiles | undefined;
  const versions = new Set<string>();
  const readyMade = async (form: DataLayout) => {
    ready ??= await molstarFiles(form, options.molstar);
    return ready;
  };
  let hasScript = false;
  /** `<mvs-story>`: the tag that brings it, said once. */
  let hasStory = false;
  const storyTag =
    layout === 'file'
      ? `<script defer src="${StoryFolder}/${StoryFile.file.full}"></script>`
      : `<script type="module" src="${StoryFolder}/${StoryFile.modules}"></script>`;
  const storyVersions = new Set<string>();
  for (const tag of tags) {
    if (tag.name !== 'script') continue;
    const { src, type = '' } = tag.attributes;
    const story = src === undefined ? undefined : storyAddress(src);
    if (story) {
      written.set(tag, hasStory ? '' : storyTag);
      hasStory = true;
      if (story.version) storyVersions.add(story.version);
    } else if (type === 'importmap') written.set(tag, '');
    else if (type === 'module') {
      modules.push({
        tag,
        script: src === undefined ? { text: tag.text } : { src: isOutside(src) ? src : `./${filePath(src)}` },
      });
    } else if (type && !/javascript/i.test(type)) continue;
    else if (src === undefined) {
      plain.push(tag.text);
      const text = await withAssets(tag.text, '', asset);
      if (text !== tag.text)
        written.set(
          tag,
          html.slice(tag.start, tag.end).replace(tag.text, () => text),
        );
    } else {
      const ours = molstarAddress(src);
      if (ours) {
        if (ours.version) versions.add(ours.version);
        if (layout === 'modules')
          throw new Failure(`The page takes Mol* by a plain script (${src}), which is one file`, ExitCode.Usage, [
            `Leave --layout modules out, or write: import { mount } from 'molstar' in a <script type="module">.`,
          ]);
        hasScript = true;
        written.set(tag, `<script src="molstar/${ScriptFiles.full}"></script>`);
      } else await takeScript(tag, src);
    }
  }

  /** A plain script: a table of the step `data` goes into the package's, any other is kept as it is. */
  async function takeScript(tag: Tag, src: string) {
    const found = isOutside(src) ? undefined : await own(src);
    if (!found || found === OutsideApp) return takeFile(tag, 'src', src, 'scripts');
    const text = asText(found.bytes);
    const table = readTable(text);
    if (!table) {
      plain.push(text);
      const by = await withAssets(text, '', asset);
      add(found.place, by === text ? found.bytes : encode(by));
      used.add(found.place);
      if (src.startsWith('/')) setValue(tag, 'src', found.place);
      return;
    }
    for (const [address, file] of Object.entries(table)) {
      const beside = 'file' in file ? await own(posix.join(posix.dirname(found.place), file.file)) : undefined;
      const bytes =
        'base64' in file ? Buffer.from(file.base64, 'base64') : beside && beside !== OutsideApp && beside.bytes;
      if (bytes)
        before.set(address, { address, bytes: new Uint8Array(bytes), ...(file.type ? { type: file.type } : {}) });
      else failed.push(`${address}, in the table ${src}, has no file`);
    }
    written.set(tag, '');
  }

  // (a name that no file of the app has)
  let appName = 'app';
  while ((await own(`${appName}.js`)) || (await own(`${appName}.css`))) appName = `packed-${appName}`;
  let made: Bundled | undefined;
  if (modules.length) {
    // (one ready-made Mol*: the page's plain script is the module's too)
    const { names } = await readyMade(layout).catch((e) => {
      if (/["'`/]molstar\b/.test(html)) throw e;
      return { names: [] };
    });
    made = await bundle(
      modules.map((m) => m.script),
      {
        root,
        layout,
        isOneFile: kind === 'html',
        imports,
        names,
        conditions: options.conditions,
        name: appName,
        asset,
      },
    );
    for (const [name, bytes] of made.files) add(name, bytes);
    for (const path of made.sources) used.add(fromRoot(path));
    for (const address of made.outside) brought.add(address);
    for (const address of made.molstar) {
      const { version } = molstarAddress(address) ?? {};
      if (version) versions.add(version);
    }
    notes.push(...new Set(made.warnings));
    const isReady = made.molstar.size > 0;
    if (isReady && made.hasMolstarPackages)
      notes.push(
        "Two copies of Mol* are in it: the ready-made one ('molstar') and its packages ('@molstar/…'). Import from one of the two.",
      );
    const style = made.files.has(`${appName}.css`) ? `<link rel="stylesheet" href="${appName}.css">\n` : '';
    const molstar =
      isReady && layout === 'file' && !hasScript ? `<script defer src="molstar/${ScriptFiles.full}"></script>\n` : '';
    const script =
      layout === 'file'
        ? `<script defer src="${appName}.js"></script>`
        : `<script type="module" src="${appName}.js"></script>`;
    const storyLine = made.story.size && !hasStory ? `${storyTag}\n` : '';
    hasStory ||= made.story.size > 0;
    for (const address of made.story) {
      const { version } = storyAddress(address) ?? {};
      if (version) storyVersions.add(version);
    }
    // (else each is found only as the one that imports it has run: a wave after the other)
    const { first, backends } = made.startsWithScene ? await readyMade(layout) : { first: [], backends: undefined };
    const early =
      first.map((name) => `<link rel="modulepreload" href="molstar/${name}">\n`).join('') +
      (backends ? `${backendHint(backends)}\n` : '');
    modules.forEach(({ tag }, i) =>
      written.set(tag, i === modules.length - 1 ? style + early + molstar + storyLine + script : ''),
    );
  }
  const usesReady = hasScript || !!made?.molstar.size;
  if (usesReady) {
    const { version } = await readyMade(layout);
    for (const said of versions)
      if (said !== version)
        notes.push(`The page names Mol* ${said}; ${version} is packed (--molstar <folder> for another).`);
  }

  if (hasStory) {
    const { version } = await storyFiles(layout, options.molstar);
    for (const said of storyVersions)
      if (version && said !== version) notes.push(`The page names <mvs-story> ${said}; ${version} is packed.`);
    if (usesReady || made?.hasMolstarPackages)
      notes.push('Two copies of Mol* are in it: <mvs-story> has its own, beside the one of your scripts.');
  }

  // 2. Its styles, pictures and sounds
  /** Where a file that the page names is in the package: at the same place, or brought in under `folder`. */
  async function placed(address: string, folder: string): Promise<string | undefined> {
    if (isInline(address)) return undefined;
    if (!isOutside(address)) {
      const count = failed.length;
      const found = await keep(address);
      if (!found && failed.length === count) miss(address, `${address}, which the page names, is not there`);
      return found && address.startsWith('/') ? found.place : undefined;
    }
    try {
      const { bytes, url } = await download(new URL(address, 'https://page.invalid/').href);
      const last = filePath(new URL(url).pathname).split('/').pop() ?? '';
      const name = `${folder}/${last.replace(/[^\w.-]+/g, '-').replace(/^[.-]+/, '') || 'file'}`;
      const isFree = !files.has(name) && !(await own(name));
      const free = isFree ? name : `${folder}/${files.size}-${basename(name)}`;
      add(free, bytes);
      brought.add(address);
      return free;
    } catch (e) {
      return void miss(address, messageOf(e));
    }
  }
  async function takeFile(tag: Tag, attribute: string, address: string, folder: string) {
    const place = await placed(address, folder);
    if (place !== undefined) setValue(tag, attribute, place);
  }
  let sheets = 0;
  for (const tag of tags) {
    const { name, attributes: a } = tag;
    if (name === 'link' && a.href !== undefined) {
      const rel = a.rel ?? '';
      if (/\bstylesheet\b/i.test(rel)) {
        const last = filePath(a.href).split('/').pop() || 'style';
        const at = `styles/${++sheets}-${last.replace(/[^\w-]+/g, '-').replace(/-css$/, '')}.css`;
        try {
          const src = isOutside(a.href) ? new URL(a.href, 'https://x.invalid').href : `./${filePath(a.href)}`;
          const style = await bundleStyle(src, 'app.css', { root, isOneFile: true });
          for (const [path, bytes] of style.files) add(path === 'app.css' ? at : path, bytes);
          for (const address of style.outside) brought.add(address);
          for (const path of style.sources) used.add(fromRoot(path));
          setValue(tag, 'href', at);
        } catch (e) {
          miss(a.href, messageOf(e));
        }
      } else if (/\bicon\b/i.test(rel)) await takeFile(tag, 'href', a.href, 'assets');
      // (hints for a network it does not ask)
      else if (/\b(?:preconnect|dns-prefetch|preload|modulepreload|prefetch)\b/i.test(rel)) written.set(tag, '');
    } else if (name === 'style' && /url\(|@import/i.test(tag.text)) {
      try {
        const style = await bundleStyle({ text: tag.text }, 'app.css', { root, isOneFile: true });
        const css = asText(style.files.get('app.css') ?? new Uint8Array()).replace(/<(?=\/style)/gi, '\\3c ');
        for (const address of style.outside) brought.add(address);
        for (const path of style.sources) used.add(fromRoot(path));
        written.set(
          tag,
          html.slice(tag.start, tag.end).replace(tag.text, () => css),
        );
      } catch (e) {
        failed.push(`A <style> of the page: ${messageOf(e)}`);
      }
    } else if (name === 'base') written.set(tag, '');
    else if (name === 'iframe' && a.src && !isInline(a.src))
      notes.push(`The page shows another page in it (${a.src}), which is not in the package.`);
    else if (name === 'a' && a.href && !isOutside(a.href) && !isInline(a.href)) {
      if (/\.html?$/i.test(filePath(a.href)))
        notes.push(`The page links to ${a.href}, which is not in the package: pack it on its own.`);
      else if (/\.\w+$/.test(filePath(a.href))) {
        const found = await keep(a.href);
        if (!found) notes.push(`The page links to ${a.href}, which is not there.`);
        else if (kind === 'html') setValue(tag, 'href', dataUrl(found.bytes, mediaType(found.place)));
        else if (a.href.startsWith('/')) setValue(tag, 'href', found.place);
      }
    }
    for (const attribute of FileAttributes[name] ?? []) {
      const said = a[attribute];
      if (!said) continue;
      if (attribute === 'srcset') {
        const value = await eachOfSet(said, (address) => placed(address, 'assets'));
        if (value !== said) setValue(tag, attribute, value);
      } else await takeFile(tag, attribute, said, 'assets');
    }
    if (a.style && /url\(/i.test(a.style)) {
      let value = a.style;
      for (const [whole, , address] of a.style.matchAll(/url\(\s*(["']?)([^"')]+)\1\s*\)/gi)) {
        if (isInline(address)) continue;
        const place = isOutside(address) ? await placed(address, 'assets') : (await keep(address))?.place;
        const bytes = place && files.get(place);
        if (bytes) value = value.replace(whole, () => `url(${dataUrl(bytes, mediaType(place))})`);
        else if (!isOutside(address)) miss(address, `${address}, which the page names, is not there`);
      }
      if (value !== a.style) setValue(tag, 'style', value);
    }
  }

  // 3. Its data
  const isThere = async (path: string) => {
    const found = await own(path);
    if (found === OutsideApp)
      notes.push(`${path}, which its code names, is outside the app's folder: it is not packed.`);
    return !!found && found !== OutsideApp;
  };
  const inModules = async (path: string) => {
    const folder = posix.dirname(fromRoot(path));
    return findData(await plainCode(path), isThere, folder === '.' ? '' : folder, molstarsOwn);
  };
  const built = await Promise.all(
    (made?.sources ?? []).map(async (p) => hasMolstar(asText((await readIf(p)) ?? new Uint8Array()))),
  );
  let molstarsOwn: ReadonlySet<string> | undefined;
  if (built.includes(true)) {
    const { files: molstar } = await readyMade(layout);
    const scripts = [...molstar].filter(([name]) => name.endsWith('.js'));
    molstarsOwn = new Set(scripts.flatMap(([, bytes]) => literalsOf(asText(bytes)).map((l) => l.text)));
    notes.push(
      "Mol* is built into the app's own script, where the structures it shows are found by their form only: name one that is not in the list above with --data.",
    );
  }
  const finds = await Promise.all([
    ...(made?.sources ?? []).map(inModules),
    ...modules
      .flatMap((m) => (m.script.text === undefined ? [] : [codeOf(m.script.text)]))
      .map(async (t) => findData(await t, isThere)),
    ...plain.map(async (t) => findData(await codeOf(t, 'js'), isThere)),
    ...[...files].filter(([n]) => n.startsWith('scripts/')).map(([, b]) => findData(asText(b), isThere)),
  ]);
  const all = (of: (f: FoundData) => readonly string[]) => [...new Set(finds.flatMap(of))];
  for (const address of all((f) => f.outside))
    if (!brought.has(address))
      notes.push(
        `${address} is a picture on the network, named by a script: put it in the app's folder and name it there.`,
      );
  for (const place of toWorkers)
    notes.push(
      `${place} is a worker: it is in the package as it is written, and a browser starts one from a server only.`,
    );
  const data = new Map<string, { readonly file: DataFile; readonly from: string }>();
  for (const file of before.values()) data.set(file.address, { file, from: file.address });
  /** A file of the app as data, by the address that the page reads. */
  const keepable = async (path: string) => {
    const found = await own(path);
    if (!found || found === OutsideApp) return undefined;
    const address = path.startsWith('/') ? path : `./${path.replace(/^(?:\.\/)+/, '')}`;
    used.add(found.place);
    const file: DataFile = { address, bytes: found.bytes, type: mediaType(found.place) };
    return [address, { file, from: found.place }] as const;
  };
  const readData = async (named: string, from: string, isSure = true, isTold = true) => {
    try {
      const context = { from: root, page: root, ...(options.entries ? { entries: options.entries } : {}) };
      for (const file of await readNamed([named], context)) {
        data.set(file.address, { file, from });
        if (file.address.startsWith('./')) used.add(filePath(file.address));
      }
    } catch (e) {
      if (!isSure) {
        if (isTold)
          notes.push(`'${named}' in its code was read as an entry of the PDB, which it is not: it is left out.`);
      }
      // an entry's address is not known where it cannot be read
      else if (allowNetwork) left.add(named);
      else {
        failed.push(messageOf(e));
        isNetworkMissed = true;
      }
    }
  };
  const stories = tags.flatMap(({ name, attributes: a }) =>
    name === 'mvs-story' && a.src?.trim() ? [a.src.trim()] : [],
  );
  if (tags.some((t) => t.name === 'mvs-story') && !hasStory)
    notes.push('The page has a <mvs-story>, and no script that brings it: import "@molstar/mvs-stories".');
  await Promise.all([
    ...stories
      .filter(isOutside)
      .map((s) => new URL(s, 'https://x.invalid').href)
      .map((s) => readData(s, s)),
    ...stories
      .filter((s) => !isOutside(s) && !isInline(s))
      .map(async (s) => {
        const found = await keepable(s);
        if (found) data.set(...found);
        else failed.push(`${s}, the story of a <mvs-story>, is not in the app's folder`);
      }),
    ...all((f) => f.entries).map((id) => readData(id, id)),
    ...all((f) => f.perhaps).map((id) => readData(id, id, false)),
    ...all((f) => f.guessed).map((id) => readData(id, id, false, false)),
    ...all((f) => f.addresses).map((address) => (before.has(address) ? undefined : readData(address, address))),
    ...all((f) => f.files).map(async (path) => {
      const found = await keepable(path);
      if (found) data.set(...found);
    }),
  ]);
  for (const named of options.data ?? []) await readData(isAddress(named) ? named : named.replace(/^\/+/, ''), named);
  // what the documents among them read in turn
  const named = await filesOfDocuments(
    [...data.values()].map((d) => d.file),
    async (address) => {
      const found = await own(address);
      if (!found || found === OutsideApp) return undefined;
      used.add(found.place);
      return found.bytes;
    },
  );
  for (const { address, bytes, by } of named.files)
    data.set(address, { file: { address, bytes, type: mediaType(address) }, from: by });
  notes.push(...named.issues);
  for (const { address, why } of named.missed) miss(address, why);
  if (failed.length)
    throw new Failure(
      `${failed.length === 1 ? 'Something' : 'Some things'} the app needs cannot be packed:\n  ${failed.join('\n  ')}`,
      ExitCode.Io,
      [
        isNetworkMissed
          ? 'Correct the name, or give --allow-network to leave what is on the network there (the app then needs one).'
          : 'Put it in the folder of the app, or correct the name.',
      ],
    );

  const packed = [...data.values()].sort((a, b) => (a.file.address < b.file.address ? -1 : 1));
  // (in modules, a file of the page's own stays where its code reads it)
  const beside = layout === 'modules' ? packed.filter((d) => d.file.address.startsWith('./')) : [];
  for (const { file } of beside) add(placeOf(file.address) as string, file.bytes);
  const tabled = packed.filter((d) => !beside.includes(d)).map((d) => d.file);
  let line = '';
  if (tabled.length) {
    // (a folder that the app has files of its own in keeps them)
    const folder = [...files.keys()].some((n) => n === 'data/files.js') ? 'packed-data' : 'data';
    const theirs = [...files.keys()].filter((n) => n.startsWith(`${folder}/`)).map((n) => n.slice(folder.length + 1));
    for (const [name, bytes] of dataTable(tabled, layout, {}, theirs).files) add(`${folder}/${name}`, bytes);
    line = `<script src="${folder}/files.js"></script>`;
  }

  // 4. Mol*, no more of it in one file than is asked for, and the page
  let text = applied(html, written);
  const codes = [...plain, ...modules.map((m) => m.script.text ?? ''), ...packed.map((d) => `"${d.file.address}"`)];
  // (the sources, not the bundle: that names all that `molstar` has)
  codes.push(...(await Promise.all((made?.sources ?? []).map(plainCode))));
  const isLight = !options.full && named.size === 'light' && codes.every((c) => sizeForCode(c) === 'light');
  const asked: MolstarSize = isLight ? 'light' : 'full';
  let size: MolstarSize | undefined;
  if (usesReady) {
    const molstar = await molstarFiles(layout, options.molstar, asked);
    for (const [name, bytes] of molstar.files) add(`molstar/${name}`, bytes);
    if (layout === 'file') size = molstar.size;
    text = text.replaceAll(`"molstar/${ScriptFiles.full}"`, `"molstar/${ScriptFiles[molstar.size]}"`);
  }
  if (hasStory) {
    const story = await storyFiles(layout, options.molstar, asked);
    for (const [name, bytes] of story.files) add(`${StoryFolder}/${name}`, bytes);
    if (layout === 'file') size ??= story.size;
    const { full } = StoryFile.file;
    text = text.replaceAll(`"${StoryFolder}/${full}"`, `"${StoryFolder}/${StoryFile.file[story.size]}"`);
  }
  if (line) text = inHead(text, line);
  add('index.html', encode(text));

  const licences = made?.packages.size ? await licencesOf(made.packages) : '';
  if (licences) add('LICENSES.txt', encode(licences));

  let result: Files | string;
  let source: string[] = [];
  if (kind === 'html') {
    const inlined = await inlinePage(text, async (path) => files.get(path));
    for (const l of inlined.left) if (!left.has(l.address)) notes.push(`${l.address} is not in the page (${l.why})`);
    const said = [...(usesReady || hasStory ? ['Mol*: MIT, https://molstar.org'] : []), licences]
      .filter(Boolean)
      .join('\n\n');
    // (its licences go with it: a comment of the page)
    const comment = said ? `\n<!--\n${said.replace(/-(?=-)/g, '- ')}\n-->\n` : '';
    result = inlined.html + comment;
  } else {
    if (options.source !== false) {
      // (of a page alone, what it uses: the folder around it may be anything)
      const isUsed = (name: string) => isDir || used.has(name) || name === basename(page);
      const kept = isDir
        ? await filesUnder(root, (n, path) => isPrivate(n) || n === Mark || path === realOut)
        : new Map(
            [
              ...(await Promise.all(
                [...used, basename(page)].map(async (n) => [n, await readIf(join(root, n))] as const),
              )),
            ].flatMap(([n, b]) => (b ? [[n, b] as const] : [])),
          );
      source = [...kept.keys()].filter(isUsed).sort();
      for (const name of source) add(`source/${name}`, kept.get(name)!);
      // (a page of another name than index.html is packed by its own)
      if (isDir && !files.has(NoteFile)) {
        const names = (options.data ?? []).map((d) => ` --data '${d.replaceAll("'", "'\\''")}'`).join('');
        const how = `${layout === 'modules' ? ' --layout modules' : ''}${options.full ? ' --full' : ''}${names}`;
        add(NoteFile, encode(noteText({ options: how, data: packed.map((d) => d.file.address) })));
      }
    }
    add('.nojekyll', new Uint8Array());
    files.set(Mark, markOf(files, { layout, data: packed.map((d) => d.file.address) }));
    result = files;
  }

  const shown = [...files].filter(([name]) => !name.startsWith('source/') && name !== Mark && name !== NoteFile);
  let total: number;
  if (typeof result === 'string') {
    await writePage(out, result);
    total = Buffer.byteLength(result);
  } else if (kind === 'zip') {
    const bytes = await zipFiles(result);
    await writeOne(out, bytes);
    total = bytes.length;
  } else {
    await writeFolder(out, result);
    total = [...result.values()].reduce((sum, b) => sum + b.length, 0);
  }
  for (const [name, bytes] of files)
    if (bytes.length > LargeFile)
      notes.push(
        `${name} is ${sizeWord(bytes.length)}: GitHub's upload page and Cloudflare Pages take files up to 25 MB.`,
      );
  if (kind === 'html' && total > LargeFile)
    notes.push(`The page is ${sizeWord(total)}: some hosts take files up to 25 MB.`);
  // (of the ready-made modules a visitor loads those of the first picture; the rest waits until something needs it)
  const { first: always, backends } = usesReady
    ? await readyMade(layout)
    : { first: [] as string[], backends: undefined };
  // (with the larger of the two backends)
  const first = [...always, ...(backends?.webgpu ?? [])];
  const isLate = (name: string) =>
    first.length > 0 &&
    /^molstar\/.*\.js$/.test(name) &&
    name !== `molstar/${ModuleFile}` &&
    !first.includes(name.slice('molstar/'.length));
  const loaded = shown.filter(([name]) => !isLate(name));
  return {
    out,
    layout,
    size: total,
    ...(size ? { molstarSize: size } : {}),
    gzipped:
      typeof result === 'string' ? gzipSize(encode(result)) : loaded.reduce((sum, [, b]) => sum + gzipSize(b), 0),
    story: hasStory,
    molstar: usesReady ? 'ready-made' : made?.hasMolstarPackages ? 'bundled' : 'none',
    data: packed.map(({ file, from }) => ({ name: file.address, size: file.bytes.length, from })),
    source,
    brought: [...brought],
    notes,
    left: [...left],
  };
}

/**
 * The files of the graphics backend that this browser draws with, named as those of the first picture are: asked in the
 * page, since only it knows (as Mol*'s own `requestViewCode` does). One that turns out not to work leaves the other to
 * be found by Mol*, a little later.
 */
function backendHint({ webgpu, webgl }: NonNullable<MolstarFiles['backends']>): string {
  const both = JSON.stringify([webgpu, webgl]).replaceAll('<', '\\u003c');
  return `<script>for (const name of ${both}[navigator.gpu ? 0 : 1]) document.head.append(Object.assign(document.createElement('link'), { rel: 'modulepreload', href: 'molstar/' + name }));</script>`;
}

function importsOf(tags: readonly Tag[]): ImportMap {
  const map = tags.find((t) => t.name === 'script' && t.attributes.type === 'importmap');
  if (!map) return {};
  try {
    return JSON.parse(map.text) as ImportMap;
  } catch {
    throw new Failure('The page’s import map is not JSON');
  }
}

/** A tag with no check of the file's old bytes. */
const withoutCheck = (tag: string) =>
  tag.replace(/\s(?:integrity|crossorigin)(?:\s*=\s*(?:"[^"]*"|'[^']*'|[^\s"'>]+))?/gi, '');

function applied(html: string, written: ReadonlyMap<Tag, string>): string {
  let text = html;
  for (const [tag, by] of [...written].sort(([a], [b]) => b.start - a.start))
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
