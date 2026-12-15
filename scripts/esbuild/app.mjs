/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import * as esbuild from 'esbuild';
import { spawn } from 'node:child_process';
import fs from 'node:fs';
import { createRequire } from 'node:module';
import path from 'node:path';
import http from 'node:http';
import https from 'node:https';
import { fileURLToPath, pathToFileURL } from 'node:url';
import { sassPlugin } from 'esbuild-sass-plugin';
import { getBackendSetAlias, getBackendSetPlugin } from './backend-sets.mjs';
import { sourceJsExtensionPlugin } from './source-js-extension.mjs';
import { startBytes } from './start-closure.mjs';
import { getWorkerOptions, getWorkerOutfile } from './workers.mjs';

const root = path.resolve(path.dirname(fileURLToPath(import.meta.url)), '../..');
const args = process.argv.slice(2).filter((arg) => arg !== '--');
const value = (flag, fallback) => {
  const i = args.indexOf(flag);
  return i >= 0 ? args[i + 1] : fallback;
};
const all = args.includes('--all');
const dev = args.includes('--dev') || args.includes('--watch');
const production = args.includes('--prd') || !dev;
// `--metafile`: esbuild's metafile beside each output (`<name>.meta.json`), for size breakdowns.
const metafile = args.includes('--metafile');
// `--sourcemap`: a production build with source maps, for profiles mapped to the sources.
const sourcemap = args.includes('--sourcemap');
const serve = dev || args.includes('--serve');
const port = Number(value('--port', '1338'));
const kind = value('--kind');
/** also builds the variants of `molstar.variants` (e.g. the Viewer with one graphics backend) into `build/<variant>/` */
const variants = args.includes('--variants');
if (kind && !['app', 'example'].includes(kind)) throw new Error('--kind must be app or example.');
const positional = [];
for (let i = 0; i < args.length; i++) {
  if (['--kind', '--port'].includes(args[i])) {
    i++;
    continue;
  }
  if (!args[i].startsWith('-')) positional.push(args[i]);
}
const version = JSON.parse(fs.readFileSync(path.join(root, 'version.json'), 'utf8')).version;
const inventoryPath = path.join(root, 'scripts/workspace/inventory.json');
const inventory = fs.existsSync(inventoryPath) ? JSON.parse(fs.readFileSync(inventoryPath, 'utf8')) : { packages: [] };
const packagesByName = new Map((inventory.packages ?? []).map((p) => [p.name, p]));
const sassImporter = {
  canonicalize(specifier, { containingUrl }) {
    let file;
    if (specifier.startsWith('pkg:')) {
      const request = specifier.slice(4);
      const packageName = request.startsWith('@')
        ? request.indexOf('/', request.indexOf('/') + 1)
        : request.indexOf('/');
      if (packageName < 0) return null;
      const pkg = packagesByName.get(request.slice(0, packageName));
      const subpath = request.slice(packageName + 1);
      if (!pkg || !subpath) return null;
      const sourceRoot = path.resolve(root, pkg.path, 'src');
      file = path.resolve(sourceRoot, subpath);
      if (!file.startsWith(sourceRoot + path.sep)) return null;
    } else if (containingUrl?.protocol === 'file:' && !specifier.startsWith('http:')) {
      file = path.resolve(path.dirname(fileURLToPath(containingUrl)), specifier);
    } else return null;
    const ext = path.extname(file);
    const candidates = ext
      ? [file]
      : [
          file + '.scss',
          path.join(path.dirname(file), `_${path.basename(file)}.scss`),
          file + '.sass',
          path.join(path.dirname(file), `_${path.basename(file)}.sass`),
        ];
    const resolved = candidates.find((candidate) => fs.existsSync(candidate));
    return resolved ? pathToFileURL(resolved) : null;
  },
  load(url) {
    const file = fileURLToPath(url);
    let contents = fs.readFileSync(file, 'utf8');
    contents = contents.replace(
      /(@(?:use|forward|import)\s+)(['"])(\.{1,2}\/[^'"]+)\2/gu,
      (match, prefix, quote, specifier) => {
        const base = path.resolve(path.dirname(file), specifier);
        const ext = path.extname(base);
        const candidates = ext
          ? [base, path.join(path.dirname(base), `_${path.basename(base)}`)]
          : [
              base + '.scss',
              path.join(path.dirname(base), `_${path.basename(base)}.scss`),
              base + '.sass',
              path.join(path.dirname(base), `_${path.basename(base)}.sass`),
            ];
        const resolved = candidates.find((candidate) => fs.existsSync(candidate));
        return resolved ? `${prefix}${quote}${pathToFileURL(resolved).href}${quote}` : match;
      },
    );
    return { contents, syntax: file.endsWith('.sass') ? 'indented' : 'scss' };
  },
};
const pkgInfo = (p) => {
  const manifest = JSON.parse(fs.readFileSync(path.join(root, p.path, 'package.json'), 'utf8'));
  return { ...p, ...manifest, config: manifest.molstar ?? {} };
};
/** the browser apps and examples by how they build: esbuild here, or their own builder (`molstar.builder`) */
const browserPackages = (builder) =>
  (inventory.packages ?? []).filter((p) => {
    if (!['app', 'example'].includes(p.kind) || (kind && p.kind !== kind)) return false;
    const manifestPath = path.join(root, p.path, 'package.json');
    if (!fs.existsSync(manifestPath)) return false;
    const manifest = JSON.parse(fs.readFileSync(manifestPath, 'utf8'));
    return manifest.molstar?.platform !== 'node' && (manifest.molstar?.builder ?? undefined) === builder;
  });
const apps = browserPackages(undefined);
// A package with its own builder (a Vite example) is built by its own scripts; in dev mode its own dev server runs
// beside this one (`viteServers`), its path here sent there
const viteApps = browserPackages('vite');
const matches = (pkg, target) =>
  pkg.name === target || pkg.path === target || (kind && path.basename(pkg.path) === target);
const unknownTargets = positional.filter((target) => ![...apps, ...viteApps].some((pkg) => matches(pkg, target)));
const pick = (list) =>
  all || (kind && !positional.length) ? list : list.filter((pkg) => positional.some((target) => matches(pkg, target)));
const selected = pick(apps);
const selectedVite = serve ? pick(viteApps) : [];
if (args.includes('--help') || unknownTargets.length || !(selected.length || selectedVite.length)) {
  if (!args.includes('--help') && unknownTargets.length) console.error(`Unknown targets: ${unknownTargets.join(', ')}`);
  const usage = kind
    ? `Usage: pnpm dev:${kind}s [-- <name> ...] [--port <port>] (no names watches all)`
    : 'Usage: node scripts/esbuild/app.mjs <package-name|path> [--prd|--dev] [--variants] [--sourcemap] | --all [--prd|--dev] [--variants]';
  console.log(usage);
  console.log(
    `Available browser ${kind ? `${kind}s` : 'apps/examples'}: ${[...apps, ...viteApps].map((p) => (kind ? path.basename(p.path) : p.path)).join(', ')}`,
  );
  process.exit(args.includes('--help') ? 0 : 2);
}
for (const p of selected)
  if (!fs.existsSync(path.join(root, p.path, 'package.json')))
    throw new Error(`Missing manifest: ${p.path}/package.json`);

function staticAssetsPlugin(outdir) {
  return {
    name: 'molstar-static-assets',
    setup(build) {
      build.onLoad({ filter: /\.(jpg|jpeg|png|gif|ico|html|htm|svg|wasm|bin|dat|sdf)$/i }, async ({ path: input }) => {
        const ext = path.extname(input).toLowerCase();
        const name = path.basename(input);
        const isImage = /\.(jpg|jpeg|png|gif|svg)$/i.test(ext);
        const destDir = isImage ? path.join(outdir, 'images') : outdir;
        await fs.promises.mkdir(destDir, { recursive: true });
        await fs.promises.copyFile(input, path.join(destDir, name));
        if (/\.(html|htm|ico|sdf)$/i.test(ext)) return { contents: '', loader: 'empty' };
        return { contents: `${isImage ? 'images/' : ''}${name}`, loader: 'text' };
      });
    },
  };
}
/** The single file's images: copied to `images/` beside it, imported as URLs relative to the module. */
function moduleRelativeImagesPlugin(outdir) {
  return {
    name: 'molstar-module-relative-images',
    setup(build) {
      build.onLoad({ filter: /\.(jpg|jpeg|png|gif|svg)$/i }, async ({ path: input }) => {
        const name = path.basename(input);
        await fs.promises.mkdir(path.join(outdir, 'images'), { recursive: true });
        await fs.promises.copyFile(input, path.join(outdir, 'images', name));
        return {
          contents: `export default new URL(${JSON.stringify(`./images/${name}`)}, import.meta.url).href;`,
          loader: 'js',
        };
      });
    },
  };
}
/**
 * zod's `locales` namespace (62 translations, ~260 kB) is re-exported whole and the AI SDKs import zod as a namespace, so
 * the assistant's chunk would carry all of them. Nothing here picks a locale: the namespace is English only (the
 * default locale zod registers itself imports `en.js` directly).
 */
const zodEnglishOnlyPlugin = {
  name: 'molstar-zod-english-only',
  setup(build) {
    build.onLoad({ filter: /[\\/]zod[\\/]v4[\\/]locales[\\/]index\.js$/ }, ({ path: input }) => ({
      contents: 'export { default as en } from "./en.js";',
      resolveDir: path.dirname(input),
      loader: 'js',
    }));
  },
};
function entryFor(pkg, config) {
  const raw = path.resolve(root, pkg.path, config.entry ?? 'src/index.ts');
  if (fs.existsSync(raw)) return raw;
  if (fs.existsSync(raw + 'x')) return raw + 'x';
  throw new Error(`${pkg.name}: configured entry does not exist: ${path.relative(root, raw)}`);
}
/** `variant`: a name of `molstar.variants`, whose value is the backend set the build keeps (see `backend-sets.mjs`) */
async function buildPackage(rawPkg, variant) {
  const pkg = pkgInfo(rawPkg),
    cfg = pkg.config;
  const dir = path.join(root, pkg.path),
    outdir = variant ? path.join(dir, 'build', variant) : path.join(dir, 'build');
  const entry = entryFor(pkg, cfg);
  await fs.promises.mkdir(outdir, { recursive: true });
  const filename = cfg.filename ?? (pkg.kind === 'example' ? 'index.js' : 'molstar.js');
  const outfile = path.join(outdir, filename);
  // `format: "esm"` (the Struct* viewer, viewer › The app): an ES module entry with lazy chunks beside it, loaded by
  // `<script type="module">`; the default is one IIFE file with a global.
  const esm = cfg.format === 'esm';
  if (esm && cfg.themes?.length) throw new Error(`${pkg.name}: themes are built as IIFE files; an esm app takes none`);
  const output = esm
    ? {
        format: 'esm',
        splitting: true,
        outdir,
        entryNames: path.basename(filename, '.js'),
        chunkNames: 'chunks/[name]-[hash]',
      }
    : { format: 'iife', globalName: cfg.globalName ?? 'molstar', outfile };
  if (esm) await fs.promises.rm(path.join(outdir, 'chunks'), { recursive: true, force: true });
  let startMeta;
  const options = {
    absWorkingDir: root,
    entryPoints: [entry],
    bundle: true,
    platform: 'browser',
    ...output,
    tsconfig: fs.existsSync(path.join(dir, 'tsconfig.json'))
      ? path.join(dir, 'tsconfig.json')
      : path.join(root, 'tsconfig.json'),
    minify: production,
    sourcemap: !production || sourcemap,
    conditions: ['molstar-src', 'import', 'default'],
    external: ['crypto', 'fs', 'path', 'stream'],
    // the workspace sources (the working directory is the repository root)
    alias: variant
      ? getBackendSetAlias(cfg.variants[variant], (m) => `./packages/graphics/src/gl/backends/${m}.ts`)
      : undefined,
    plugins: [
      // the passes' programs of the kept backend only
      ...(variant ? [getBackendSetPlugin(cfg.variants[variant])] : []),
      sourceJsExtensionPlugin,
      zodEnglishOnlyPlugin,
      staticAssetsPlugin(outdir),
      sassPlugin({ type: 'css', embedded: false, importers: [sassImporter], silenceDeprecations: ['import'] }),
    ],
    define: {
      'process.env.NODE_ENV': JSON.stringify(production ? 'production' : 'development'),
      'process.env.DEBUG': JSON.stringify(process.env.DEBUG || false),
      __MOLSTAR_PLUGIN_VERSION__: JSON.stringify(version),
    },
    logLevel: 'info',
  };
  if (pkg.kind === 'example') {
    options.plugins.push({
      name: 'molstar-example-css',
      setup(build) {
        build.onEnd(async (result) => {
          const indexCss = path.join(outdir, 'index.css');
          if (!result.errors.length && fs.existsSync(indexCss)) {
            await fs.promises.rename(indexCss, path.join(outdir, 'molstar.css'));
          }
        });
      },
    });
  }
  if (dev) {
    const ctx = await esbuild.context(options);
    await ctx.watch();
    contexts.push(ctx);
  } else {
    // an ESM build's metafile always: its entry's budget is on its start closure (below)
    const result = await esbuild.build({ ...options, metafile: metafile || esm });
    if (metafile)
      await fs.promises.writeFile(
        path.join(outdir, `${path.basename(filename, '.js')}.meta.json`),
        JSON.stringify(result.metafile),
      );
    if (esm) startMeta = result.metafile;
  }
  // `single` (the single-file Struct* viewer, viewer › The app): one more entry built as one ES module, its lazy parts inlined
  // (no splitting: esbuild bundles dynamic imports into the file), so a page imports it with no other request.
  if (cfg.single) {
    const singleOptions = {
      ...options,
      entryPoints: [path.resolve(dir, cfg.single.entry)],
      format: 'esm',
      splitting: false,
      outdir: undefined,
      entryNames: undefined,
      chunkNames: undefined,
      outfile: path.join(outdir, cfg.single.filename),
      // Images beside the file (`images/`), by a URL relative to the module (not the page): fetched only when used (a
      // background's picture), instead of inlined into every page's download.
      plugins: [
        ...options.plugins.filter((p) => p.name !== 'molstar-static-assets'),
        moduleRelativeImagesPlugin(outdir),
      ],
    };
    if (dev) {
      const ctx = await esbuild.context(singleOptions);
      await ctx.watch();
      contexts.push(ctx);
    } else {
      const result = await esbuild.build({ ...singleOptions, metafile });
      if (metafile) {
        const name = path.basename(cfg.single.filename, '.js');
        await fs.promises.writeFile(path.join(outdir, `${name}.meta.json`), JSON.stringify(result.metafile));
      }
    }
  }
  // `workers`: output names to entries, each a worker's script beside the app (`workers.mjs`), found by its URL from the
  // page as `images/` are. The single file (above) has none of its own: its page may give it one's URL.
  // With `--metafile` each has its own (`<name>.meta.json`).
  const taken = [filename, ...(cfg.single ? [cfg.single.filename] : [])];
  for (const [name, entry] of Object.entries(cfg.workers ?? {})) {
    const workerOutfile = getWorkerOutfile(outdir, name, taken);
    taken.push(name);
    const workerOptions = getWorkerOptions(options, path.resolve(dir, entry), workerOutfile);
    if (dev) {
      const ctx = await esbuild.context(workerOptions);
      await ctx.watch();
      contexts.push(ctx);
    } else {
      const result = await esbuild.build({ ...workerOptions, metafile });
      if (metafile) {
        await fs.promises.writeFile(workerOutfile.replace(/\.js$/, '.meta.json'), JSON.stringify(result.metafile));
      }
    }
  }
  // Size budgets (app.md §1): a production build fails when a file outgrows its budget (bytes: the app's `budgets.json`,
  // else `molstar.budgets`). An ESM entry's budget is on what loads at start: the entry (a stub of imports) and every chunk it imports statically.
  if (!dev) {
    // stale maps of a dev build removed, the build's own kept with `--sourcemap`
    if (!sourcemap) {
      for (const f of fs.readdirSync(outdir)) if (f.endsWith('.js.map')) await fs.promises.rm(path.join(outdir, f));
    }
    const sizeOf = (file) =>
      startMeta && file === filename
        ? startBytes(startMeta, path.relative(root, path.join(outdir, file)))
        : fs.statSync(path.join(outdir, file)).size;
    // `budgets.json` beside the manifest (one key per output file; a lane raises its entry in its own commit, so merges
    // do not conflict on the manifest), else `molstar.budgets`
    const budgetsFile = path.join(dir, 'budgets.json');
    let budgets = cfg.budgets ?? {};
    if (fs.existsSync(budgetsFile)) {
      try {
        budgets = JSON.parse(fs.readFileSync(budgetsFile, 'utf8'));
      } catch (e) {
        throw new Error(`${pkg.name}: cannot read ${budgetsFile}: ${e instanceof Error ? e.message : e}`);
      }
    }
    const over = Object.entries(budgets)
      .map(([file, budget]) => [file, budget, sizeOf(file)])
      .filter(([, budget, size]) => size > budget);
    if (over.length) {
      throw new Error(
        `${pkg.name}: over budget: ${over.map(([f, b, s]) => `${f} ${s} B > ${b} B (+${s - b} B)`).join(', ')}`,
      );
    }
  }
  for (const theme of cfg.themes ?? []) {
    const themeRoot = path.join(dir, 'src/theme');
    let themeEntry = path.join(themeRoot, `${theme}.ts`);
    if (!fs.existsSync(themeEntry)) themeEntry += 'x';
    if (!fs.existsSync(themeEntry)) throw new Error(`${pkg.name}: theme entry not found for ${theme}`);
    const themeOut = path.join(outdir, 'theme');
    const themeOptions = {
      ...options,
      entryPoints: [themeEntry],
      outfile: path.join(themeOut, `${theme}.js`),
      globalName: undefined,
      plugins: [
        sourceJsExtensionPlugin,
        sassPlugin({ type: 'css', embedded: false, importers: [sassImporter], silenceDeprecations: ['import'] }),
      ],
      sourcemap: false,
    };
    if (dev) {
      const ctx = await esbuild.context(themeOptions);
      await ctx.watch();
      contexts.push(ctx);
    } else await esbuild.build(themeOptions);
  }
  console.log(
    `${dev ? 'Watching' : 'Built'} ${pkg.name}${variant ? ` (${variant})` : ''} → ${path.relative(root, outdir)}`,
  );
}
const contexts = [];
await Promise.all(selected.map((p) => buildPackage(p)));
if (variants && !dev) {
  for (const p of selected) {
    for (const variant of Object.keys(pkgInfo(p).config.variants ?? {})) await buildPackage(p, variant);
  }
}
if (serve) {
  const mime = {
    '.html': 'text/html',
    '.js': 'text/javascript',
    '.css': 'text/css',
    '.json': 'application/json',
    '.png': 'image/png',
    '.jpg': 'image/jpeg',
    '.svg': 'image/svg+xml',
    '.ico': 'image/x-icon',
  };
  // the Vite packages' own dev servers, a port each after this one's: their paths here redirect to them (this server
  // serves files as they are, not their TypeScript)
  const viteServers = selectedVite.map((pkg, i) => {
    const dir = path.join(root, pkg.path);
    const vitePackage = createRequire(path.join(dir, 'package.json')).resolve('vite/package.json');
    const bin = path.join(path.dirname(vitePackage), 'bin', 'vite.js');
    const vitePort = port + 1 + i;
    const child = spawn(process.execPath, [bin, '--port', String(vitePort), '--strictPort'], {
      cwd: dir,
      stdio: 'ignore',
    });
    return { pkg, port: vitePort, child };
  });
  const certfile = path.join(root, 'dev.pem');
  const keyfile = path.join(root, 'dev-key.pem');
  const sslEnabled = fs.existsSync(certfile) && fs.existsSync(keyfile);
  const protocol = sslEnabled ? 'https' : 'http';
  const handler = async (req, res) => {
    try {
      const url = new URL(req.url, `${protocol}://localhost`);
      const pathname = decodeURIComponent(url.pathname);
      const vite = viteServers.find(({ pkg }) => pathname === `/${pkg.path}` || pathname.startsWith(`/${pkg.path}/`));
      if (vite) {
        const rest = pathname.slice(vite.pkg.path.length + 1).replace(/^\/?(build\/)?/, '');
        res.writeHead(302, { location: `http://localhost:${vite.port}/${rest}${url.search}` }).end();
        return;
      }
      const resolved = path.resolve(root, `.${pathname}`);
      if (!resolved.startsWith(root + path.sep) && resolved !== root) {
        res.writeHead(403).end();
        return;
      }
      const stat = await fs.promises.stat(resolved);
      if (stat.isDirectory() && !url.pathname.endsWith('/')) {
        res.writeHead(302, { location: `${url.pathname}/${url.search}` }).end();
        return;
      }
      const file = stat.isDirectory() ? path.join(resolved, 'index.html') : resolved;
      const size = (await fs.promises.stat(file)).size;
      const type = mime[path.extname(file)] ?? 'application/octet-stream';
      // a single byte range (a particle pack read by range), else the whole file, streamed
      const range = /^bytes=(\d*)-(\d*)$/.exec(req.headers.range ?? '');
      if (range && (range[1] || range[2])) {
        const start = range[1] ? Number(range[1]) : Math.max(0, size - Number(range[2]));
        const end = range[1] && range[2] ? Math.min(size - 1, Number(range[2])) : size - 1;
        if (start >= size || start > end) {
          res.writeHead(416, { 'content-range': `bytes */${size}` }).end();
          return;
        }
        res.writeHead(206, {
          'content-type': type,
          'content-length': end - start + 1,
          'content-range': `bytes ${start}-${end}/${size}`,
          'accept-ranges': 'bytes',
        });
        fs.createReadStream(file, { start, end }).pipe(res);
        return;
      }
      res.writeHead(200, { 'content-type': type, 'content-length': size, 'accept-ranges': 'bytes' });
      fs.createReadStream(file).pipe(res);
    } catch {
      res.writeHead(404).end('Not found');
    }
  };
  const server = sslEnabled
    ? https.createServer({ cert: fs.readFileSync(certfile), key: fs.readFileSync(keyfile) }, handler)
    : http.createServer(handler);
  await new Promise((resolve) => server.listen(port, '0.0.0.0', resolve));
  for (const pkg of selected) console.log(`${pkg.name}: ${protocol}://localhost:${port}/${pkg.path}/build/`);
  for (const { pkg, port: vitePort } of viteServers) console.log(`${pkg.name} (Vite): http://localhost:${vitePort}/`);
  await new Promise((resolve) => {
    const close = async () => {
      server.close();
      for (const { child } of viteServers) child.kill();
      await Promise.all(contexts.map((c) => c.dispose()));
      resolve();
    };
    process.once('SIGINT', close);
    process.once('SIGTERM', close);
  });
}
