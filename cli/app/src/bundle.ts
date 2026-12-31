/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The app's own code, in the copy that `pack` writes: its modules, its npm packages and what it imports by address, in
// one script (`file`) or as modules. Mol*'s ready-made file is not bundled: `import … from 'molstar'` reads it.

import { builtinModules } from 'node:module';
import { existsSync } from 'node:fs';
import { dirname, extname, join, relative, resolve } from 'node:path';
import * as esbuild from 'esbuild';
import type { DataLayout } from '@molstar/app-builder-extension';
import { besideScript, isAsset } from './data.js';
import { download, type Files, isIn, posix, readIf } from './disk.js';
import { Failure } from './failure.js';
import { literalsOf } from './literals.js';
import { molstarAddress } from './molstar-files.js';
import { StoryFile, StoryFolder, storyAddress } from './story-files.js';

export interface ModuleScript {
  /** Its path from the app's folder, or its address; else its text. */
  readonly src?: string;
  readonly text?: string;
  /** The text is of a style sheet. */
  readonly isStyle?: boolean;
}

/**
 * What stands for a file that code names (`img.src = '/logo.png'`), read from `folder` (from the page); undefined: it
 * stays as it is written.
 */
export type AssetReader = (address: string, folder: string, isWorker: boolean) => Promise<string | undefined>;

export interface BundleOptions {
  readonly root: string;
  readonly layout: DataLayout;
  /** Files small enough to be in the code are: a page of one file has nothing beside it. */
  readonly isOneFile: boolean;
  /** The page's import map. */
  readonly imports: ImportMap;
  /** The names of Mol*'s ready-made file. */
  readonly names: readonly string[];
  readonly conditions?: readonly string[];
  /** The script's name without `.js`; `app` where nothing is said. */
  readonly name?: string;
  readonly asset?: AssetReader;
}

export interface ImportMap {
  readonly imports?: Readonly<Record<string, string>>;
  readonly scopes?: Readonly<Record<string, Readonly<Record<string, string>>>>;
}

export interface Bundled {
  /** By path from the page. */
  readonly files: Files;
  /** The files of the app the code came from, absolute. */
  readonly sources: readonly string[];
  /** The npm packages in it, by folder. */
  readonly packages: ReadonlySet<string>;
  /** The addresses brought in. */
  readonly outside: readonly string[];
  /** The ready-made Mol* is imported, by these addresses. */
  readonly molstar: ReadonlySet<string>;
  /** `<mvs-story>` is, by these. */
  readonly story: ReadonlySet<string>;
  /** The page starts with a scene (`mount`, `createMount`), of modules: not one whose code a click loads. */
  readonly startsWithScene: boolean;
  /** Mol* is in the bundle, from its packages. */
  readonly hasMolstarPackages: boolean;
  readonly warnings: readonly string[];
}

const Beside = ['.png', '.jpg', '.jpeg', '.gif', '.webp', '.avif', '.svg', '.ico', '.woff', '.woff2', '.ttf', '.otf'];
const More = ['.mp3', '.wav', '.ogg', '.mp4', '.webm', '.wasm', '.eot'];
const Texts = [
  '.cif',
  '.pdb',
  '.ent',
  '.gro',
  '.sdf',
  '.mol2',
  '.xyz',
  '.csv',
  '.tsv',
  '.mvsj',
  '.md',
  '.html',
  '.glsl',
];

const Types: Readonly<Record<string, esbuild.Loader>> = {
  'text/css': 'css',
  'application/json': 'json',
  'text/typescript': 'ts',
};
const ByName: Readonly<Record<string, esbuild.Loader>> = { css: 'css', json: 'json', ts: 'ts', tsx: 'tsx', jsx: 'jsx' };

/** The app's `fetch`: a file packed with the page by its address, else the browser's own. */
const Fetch = `const own = globalThis.fetch.bind(globalThis);
const base = /^(?:https?|file):/.test(document.baseURI) ? document.baseURI : 'https://packed.invalid/';
const at = (a) => { try { const u = new URL(a, base); u.hash = ''; return u.href } catch {} };
export const fetch = async (input, init) => {
  const said = typeof input === 'string' || input instanceof URL ? at(String(input)) : undefined;
  const files = globalThis.molstarPacked ?? {};
  const key = said && (init?.method ?? 'GET') === 'GET' && Object.keys(files).find((k) => at(k) === said);
  const file = key && files[key];
  if (!file?.base64) return own(file?.file ?? input, init);
  const bytes = Uint8Array.from(atob(file.base64), (c) => c.charCodeAt(0));
  return new Response(bytes, { headers: { 'Content-Type': file.type ?? 'application/octet-stream' } });
};`;

/** What build tools put in for an app's code. */
const Define = {
  'process.env.NODE_ENV': '"production"',
  'import.meta.env': '{"MODE":"production","DEV":false,"PROD":true,"SSR":false,"BASE_URL":"./"}',
  'import.meta.hot': 'undefined',
};
/** Said to our own `onResolve` by itself. */
const Again = Symbol('again');

/** Code with the files it names put as `asset` says, and with its own address where it asks for it. */
export async function withAssets(code: string, folder: string, asset?: AssetReader): Promise<string> {
  const edits: { start: number; end: number; by: string }[] = [];
  const literals = literalsOf(code);
  if (asset)
    for (const { text, start, end } of literals) {
      const before = code.slice(Math.max(0, start - 60), start);
      const isBeside = besideScript(code, start, end);
      const isWorker = /\.m?js$/.test(text) && /\bnew\s+(?:Shared)?Worker\(\s*(?:new\s+URL\(\s*)?$/.test(before);
      if (!isWorker && (!isAsset(text) || /\b(?:from|import|import\(|require\()\s*$/.test(before))) continue;
      const by = await asset(text, isBeside ? folder : '', isWorker);
      if (by !== undefined && by !== text) edits.push({ start, end, by: JSON.stringify(by) });
    }
  if (folder)
    for (const { index: start } of code.matchAll(/\bimport\.meta\.url\b/g))
      if (!literals.some((l) => l.start < start && start < l.end))
        edits.push({ start, end: start + 15, by: `new URL(${JSON.stringify(`${folder}/`)},document.baseURI).href` });
  let out = code;
  for (const { start, end, by } of edits.sort((a, b) => b.start - a.start))
    out = out.slice(0, start) + by + out.slice(end);
  return out;
}

/**
 * A build's code (Vite) without its list of files to load ahead of each chunk: the chunks are in this bundle now, and one
 * that is not there fails the import. A chunk's styles are loaded with the page's.
 */
export function withoutPreloads(code: string): string {
  return code.replace(
    /((?:const|let|var)\s+__vite__mapDeps\s*=\s*\(i\s*,\s*m\s*=\s*__vite__mapDeps\s*,\s*d\s*=\s*\(m\.f\s*\|\|\s*\(m\.f\s*=\s*)(\[[^\]]*\])\)\)\)\s*=>\s*i\.map\(i\s*=>\s*d\[i\]\)/,
    (_, _head, list: string) => {
      const styles = literalsOf(list).flatMap(({ text }) => (/\.css$/.test(text) ? [text] : []));
      // (with no base of its own, a build says them from the page: `assets/a.css`)
      const imports = styles.map((s) => `import ${JSON.stringify(/^\.{0,2}\//.test(s) ? s : `/${s}`)};`);
      return `${imports.join('')}const __vite__mapDeps=()=>[]`;
    },
  );
}

const PlainName = /^(?:@[^/]+\/)?[^./][^/]*/;

export async function bundle(scripts: readonly ModuleScript[], o: BundleOptions): Promise<Bundled> {
  const outside = new Set<string>();
  const molstar = new Set<string>();
  const story = new Set<string>();
  const builtins = new Set(builtinModules);
  const appName = o.name ?? 'app';
  const folderOf = (file: string) => {
    const folder = posix(relative(o.root, dirname(file)));
    return folder === '.' ? '' : folder;
  };

  const plugin: esbuild.Plugin = {
    name: 'molstar-app',
    setup(build) {
      const byLength = (a: string, b: string) => b.length - a.length;
      const inMap = (map: Readonly<Record<string, string>>, path: string) => {
        if (map[path]) return map[path];
        const prefix = Object.keys(map)
          .filter((k) => k.endsWith('/') && path.startsWith(k))
          .sort(byLength)[0];
        return prefix ? map[prefix] + path.slice(prefix.length) : undefined;
      };
      const mapped = (path: string, importer: string) => {
        const { imports = {}, scopes = {} } = o.imports;
        const from = /^https?:/.test(importer) ? importer : `./${posix(relative(o.root, importer))}`;
        for (const scope of Object.keys(scopes).sort(byLength)) {
          const at = /^(?:https?:|\.\/)/.test(scope) ? scope : `./${scope.replace(/^\/+/, '')}`;
          const found = from.startsWith(at) ? inMap(scopes[scope], path) : undefined;
          if (found) return found;
        }
        return inMap(imports, path) ?? path;
      };
      build.onResolve({ filter: /.*/ }, async (args) => {
        if (args.kind === 'entry-point' || args.path.startsWith('data:') || args.pluginData === Again) return undefined;
        if (args.path.startsWith('molstar-app:'))
          return { path: args.path.slice('molstar-app:'.length), namespace: 'inline' };
        const path = mapped(args.path, args.importer);
        const isRemote = args.namespace === 'remote';
        if (path === 'molstar' || molstarAddress(path)) {
          molstar.add(path);
          return o.layout === 'file'
            ? { path: 'molstar', namespace: 'molstar' }
            : { path: './molstar/molstar-view.js', external: true };
        }
        if (storyAddress(path)) {
          story.add(path);
          return o.layout === 'file'
            ? { path: 'mvs-story', namespace: 'mvs-story' }
            : { path: `./${StoryFolder}/${StoryFile.modules}`, external: true };
        }
        if (/^(?:https?:)?\/\//i.test(path) || (isRemote && /^\.{0,2}\//.test(path))) {
          const address = new URL(path, isRemote ? args.importer : 'https://page.invalid/').href;
          return { path: address, namespace: 'remote' };
        }
        const inApp = !args.importer.includes('node_modules') && isIn(o.root, args.resolveDir || o.root);
        if (inApp && /^(?:\/|\.\.?(?:\/|$))/.test(path)) {
          // (`/a.js` and what the page's import map names are from the page, not from the importer)
          const resolveDir = path.startsWith('/') || path !== args.path ? o.root : args.resolveDir || o.root;
          const file = path.startsWith('/') ? `.${path}` : path;
          const no = { errors: [{ text: `'${path}' is outside the app's folder: pack the folder that has both` }] };
          if (!isIn(o.root, resolve(resolveDir, file))) return no;
          const { kind, importer } = args;
          const r = await build.resolve(file, { kind, importer, resolveDir, pluginData: Again });
          if (r.errors.length) return { errors: r.errors, warnings: r.warnings };
          // (by a link)
          if (r.namespace === 'file' && !isIn(o.root, r.path) && !r.path.includes('node_modules')) return no;
          // a page runs all its scripts, whatever its package.json says of side effects
          return { path: r.path, namespace: r.namespace, external: r.external, suffix: r.suffix, sideEffects: true };
        }
        const name = path.replace(/^node:/, '');
        if (builtins.has(name) && !existsSync(join(args.resolveDir, 'node_modules', name)))
          return { path: name, namespace: 'none' };
        return path === args.path
          ? undefined
          : build.resolve(path, { kind: args.kind, resolveDir: args.resolveDir || o.root, importer: args.importer });
      });
      build.onLoad({ filter: /.*/, namespace: 'inline' }, async (args) => {
        const { src, text, isStyle } = scripts[Number(args.path)];
        if (text === undefined) return { contents: `import ${JSON.stringify(src)};`, loader: 'js', resolveDir: o.root };
        return {
          contents: isStyle ? text : await withAssets(text, '', o.asset),
          loader: isStyle ? 'css' : 'ts',
          resolveDir: o.root,
        };
      });
      build.onLoad({ filter: /\.(?:[mc]?js|[mc]?ts|[jt]sx)$/, namespace: 'file' }, async (args) => {
        if (args.path.includes('node_modules') || !isIn(o.root, args.path)) return undefined;
        const bytes = await readIf(args.path);
        const text = new TextDecoder().decode(bytes);
        const contents = await withAssets(withoutPreloads(text), folderOf(args.path), o.asset);
        if (contents === text) return undefined;
        return { contents, loader: extname(args.path).slice(1).replace(/^[mc]/, '') as esbuild.Loader };
      });
      build.onLoad({ filter: /.*/, namespace: 'none' }, () => ({ contents: 'module.exports = {};', loader: 'js' }));
      build.onLoad({ filter: /.*/, namespace: 'molstar' }, () => ({
        contents: `const m = globalThis.molstar;\n${o.names.map((n) => `export const ${n} = m[${JSON.stringify(n)}];`).join('\n')}`,
        loader: 'js',
      }));
      // (its own script defines the tag)
      build.onLoad({ filter: /.*/, namespace: 'mvs-story' }, () => ({
        contents: 'export const defineMvsStory = () => {};',
        loader: 'js',
      }));
      build.onLoad({ filter: /.*/, namespace: 'remote' }, async (args) => {
        try {
          const { bytes, type, url } = await download(args.path);
          outside.add(args.path);
          const extension = extname(new URL(url).pathname).slice(1).toLowerCase();
          const isFile = [...Beside, ...More].includes(`.${extension}`);
          const loader = isFile ? (o.isOneFile ? 'dataurl' : 'file') : (Types[type] ?? ByName[extension] ?? 'js');
          return { contents: bytes, loader };
        } catch (e) {
          return { errors: [{ text: (e as Error).message }] };
        }
      });
    },
  };

  const run = (options: esbuild.BuildOptions) =>
    esbuild.build({
      absWorkingDir: o.root,
      bundle: true,
      write: false,
      metafile: true,
      minify: true,
      platform: 'browser',
      target: ['es2022'],
      logLevel: 'silent',
      legalComments: 'none',
      outdir: join(o.root, '.molstar-app-out'),
      assetNames: 'assets/[name]-[hash]',
      // (beside the script, so that Mol*'s files are at one address from all)
      chunkNames: `${appName}-[name]-[hash]`,
      conditions: [...(o.conditions ?? []), 'module', 'browser', 'import', 'default'],
      loader: {
        ...Object.fromEntries([...Beside, ...More].map((x) => [x, o.isOneFile ? 'dataurl' : 'file'])),
        ...Object.fromEntries(Texts.map((x) => [x, 'text'])),
        '.bcif': 'binary',
      } as Record<string, esbuild.Loader>,
      define: Define,
      plugins: [plugin],
      ...options,
    });

  const isFile = o.layout === 'file';
  let result: esbuild.BuildResult<{ write: false; metafile: true }>;
  try {
    result = (await run({
      stdin: {
        contents: scripts.map((_, i) => `import 'molstar-app:${i}';`).join('\n'),
        resolveDir: o.root,
        loader: 'js',
      },
      entryNames: appName,
      format: 'esm',
      splitting: !isFile,
      inject: ['molstar-app-fetch'],
      plugins: [
        {
          name: 'molstar-app-fetch',
          setup(build) {
            build.onResolve({ filter: /^molstar-app-fetch$/ }, () => ({ path: 'fetch', namespace: 'fetch' }));
            build.onLoad({ filter: /.*/, namespace: 'fetch' }, () => ({ contents: Fetch, loader: 'js' }));
          },
        },
        plugin,
      ],
      // the page's base stands for a module's own address, which a plain script has not
      ...(isFile
        ? {
            define: { ...Define, 'import.meta.url': 'document.baseURI', 'import.meta.resolve': 'undefined' },
            supported: { 'import-meta': false },
          }
        : {}),
    })) as typeof result;
  } catch (e) {
    throw bundleFailure(e);
  }
  const files: Files = new Map();
  for (const { path, contents } of result.outputFiles) {
    let name = posix(relative(join(o.root, '.molstar-app-out'), path));
    if (/^(?:stdin|<stdin>)\./.test(name)) name = `${appName}.${name.split('.').pop()}`;
    if (name !== `${appName}.js` || !isFile) files.set(name, contents);
    // a plain script has no `await` of its own, and its names would be the page's
    else files.set(name, new TextEncoder().encode(`(async()=>{${new TextDecoder().decode(contents)}\n})();\n`));
  }
  const startsWithScene = !isFile && scenesAtStart(result);
  const inputs = Object.keys(result.metafile.inputs)
    .filter((i) => !/^[\w-]+:/.test(i) && i !== '<stdin>')
    .map((i) => resolve(o.root, i));
  const packages = new Set(inputs.map(packageOf).filter((p) => p !== undefined));
  const isOwn = (i: string) => isIn(o.root, i) && !i.includes('node_modules');
  return {
    files,
    sources: inputs.filter(isOwn),
    packages,
    outside: [...outside],
    molstar,
    story,
    startsWithScene,
    hasMolstarPackages: inputs.some((i) => /[\\/](?:struct-plugin|struct[\\/]plugin)[\\/]/.test(i)),
    warnings: result.warnings.map(({ text, location }) =>
      location ? `${location.file}:${location.line}: ${text}` : text,
    ),
  };
}

/** Whether the entry, or a chunk it imports as it starts, has `mount` or `createMount` of the ready-made Mol*. */
function scenesAtStart(result: esbuild.BuildResult<{ write: false; metafile: true }>): boolean {
  const { outputs } = result.metafile;
  const seen = new Set<string>();
  const visit = (path: string): boolean => {
    if (seen.has(path)) return false;
    seen.add(path);
    const text = result.outputFiles.find((f) => posix(f.path).endsWith(`/${path}`))?.text ?? '';
    for (const [, names] of text.matchAll(/\bimport\s*([^"'()]*?)\s*from\s*["']\.\/molstar\/molstar-view\.js["']/g))
      if (/^\*|[{,]\s*(?:mount|createMount)\b/.test(names)) return true;
    return outputs[path].imports.some((i) => i.kind === 'import-statement' && !i.external && visit(i.path));
  };
  // (what is imported on demand is an entry point of esbuild's too)
  return Object.keys(outputs).some((path) => outputs[path].entryPoint === '<stdin>' && visit(path));
}

/** The folder of the npm package a file is in; none for the app's own. */
function packageOf(file: string): string | undefined {
  const at = file.lastIndexOf('node_modules');
  if (at < 0) return undefined;
  const name = PlainName.exec(posix(file.slice(at + 'node_modules/'.length)))?.[0];
  return name && file.slice(0, at + 'node_modules/'.length) + name;
}

function bundleFailure(e: unknown): Error {
  const errors = (e as { errors?: esbuild.Message[] }).errors;
  if (!errors?.length) return e as Error;
  const next = new Set<string>();
  const lines = errors.map(({ text, location }) => {
    if (/import "panels"/.test(text)) {
      next.add('Give --layout modules: the panels are in Mol*’s modules only.');
    } else if (/^Could not resolve "([^"./][^"]*)"/.test(text)) {
      const name = PlainName.exec(/"([^"]*)"/.exec(text)![1])?.[0];
      next.add(`Install it in the app's folder (npm install ${name}), or import it by its address.`);
    }
    return location ? `${location.file}:${location.line}: ${text}` : text;
  });
  return new Failure(`The app's code cannot be packed:\n  ${lines.slice(0, 8).join('\n  ')}`, undefined, [...next]);
}

/** A style sheet with what it imports and its files; `src`: from the app's folder, or an address. */
export async function bundleStyle(
  src: string | { readonly text: string },
  name: string,
  o: Pick<BundleOptions, 'root' | 'isOneFile'>,
): Promise<{ files: Files; outside: readonly string[]; sources: readonly string[] }> {
  const made = await bundle([typeof src === 'string' ? { src } : { text: src.text, isStyle: true }], {
    ...o,
    layout: 'modules',
    imports: {},
    names: [],
  });
  const files: Files = new Map();
  for (const [path, bytes] of made.files)
    if (path === 'app.css') files.set(name, bytes);
    else if (path !== 'app.js') files.set(path, bytes);
  return { files, outside: made.outside, sources: made.sources };
}

/** Code with its comments out and its types gone, as `findData` reads it. */
export async function plainCode(path: string): Promise<string> {
  const bytes = await readIf(path);
  if (!bytes) return '';
  const extension = extname(path).slice(1);
  const text = new TextDecoder().decode(bytes);
  if (!/^(?:m?js|c?ts|mts|jsx|tsx|cjs)$/.test(extension)) return /^(?:css|json)$/.test(extension) ? '' : text;
  return codeOf(text, extension.endsWith('x') ? 'tsx' : 'ts');
}

export async function codeOf(text: string, loader: esbuild.Loader = 'ts'): Promise<string> {
  try {
    return (await esbuild.transform(text, { loader, legalComments: 'none', charset: 'utf8' })).code;
  } catch {
    return text;
  }
}

/** The licences of npm packages, one after another. */
export async function licencesOf(packages: Iterable<string>): Promise<string> {
  const out: string[] = [];
  for (const folder of [...packages].sort()) {
    const manifest = await readIf(join(folder, 'package.json'));
    const {
      name = folder,
      version = '',
      license = '',
    } = manifest ? JSON.parse(new TextDecoder().decode(manifest)) : {};
    let text: Uint8Array | undefined;
    for (const file of ['LICENSE', 'LICENSE.md', 'LICENSE.txt', 'LICENCE', 'license', 'COPYING'])
      text ??= await readIf(join(folder, file));
    out.push(`${name} ${version} (${license})\n\n${text ? new TextDecoder().decode(text).trim() : ''}\n`);
  }
  return out.join(`\n${'-'.repeat(80)}\n\n`);
}
