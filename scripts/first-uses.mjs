/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// First uses in the built viewer (Playwright, the installed Chrome): a structure opened, 3 s at rest, one setting
// changed, and how long until a frame shows it whole. Build the viewer first (`pnpm run build` in apps/viewer); run on
// an otherwise idle machine.
//
// usage: node scripts/first-uses.mjs --structure <file.bcif> [--backends webgpu,webgl2] [--uses illumination,camera,...]
//                                    [--caches cold,warm] [--runs 3] [--rest 3000] [--builds <dir>,<dir>] [--out <file>]
//
//   cold   every shader's text is another each time (`unique-text.ts`), so neither Chrome's cache nor the driver's has it
//   warm   a second page of the same browser with the texts of the first
//
// A row, medians of the runs: what loading compiled and the time to its whole picture (`load`), what compiled at rest
// (`rest`); of the use: compiled, the time to the first frame drawn (`first`), to the first with nothing left to
// compile (`whole`), and the longest gap between two animation frames meanwhile (`gap`: the page stands still).
// The use `drag` changes no setting: the view spins from then on, with a short `--rest` while the likely settings still
// compile; `frames` drawn within its first second.

import fs from 'node:fs';
import http from 'node:http';
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import * as esbuild from 'esbuild';
import { chromium } from 'playwright';

const root = path.resolve(path.dirname(fileURLToPath(import.meta.url)), '..');
const args = process.argv.slice(2).filter((a) => a !== '--');
const value = (name, fallback) => {
  const i = args.indexOf(name);
  return i >= 0 ? args[i + 1] : fallback;
};

const structure = value('--structure');
if (!structure || !fs.existsSync(structure)) {
  console.error('--structure <file.bcif>: a structure is needed');
  process.exit(1);
}
const backends = value('--backends', 'webgpu,webgl2').split(',');
const uses = value(
  '--uses',
  'illumination,camera,transparency,occlusion,outline,shadow,dof,bloom,antialiasing,multi-sample',
).split(',');
const caches = value('--caches', 'cold,warm').split(',');
const runs = Number(value('--runs', '3'));
const rest = Number(value('--rest', '3000'));
const builds = value('--builds', path.join(root, 'apps/viewer/build')).split(',');
const out = value('--out');

for (const build of builds) {
  if (!fs.existsSync(path.join(build, 'molstar.js'))) {
    console.error(`no viewer build in ${build}`);
    process.exit(1);
  }
}

const bundle = async (contents, options) => {
  const result = await esbuild.build({
    absWorkingDir: root,
    stdin: { contents, resolveDir: path.join(root, 'tests/src'), loader: 'ts' },
    tsconfig: path.join(root, 'tests/tsconfig.json'),
    bundle: true,
    conditions: ['molstar-src', 'import', 'default'],
    write: false,
    ...options,
  });
  return result.outputFiles[0].text;
};
const texts = await bundle(`export * from './shader-variants/unique-text.js';`, {
  format: 'iife',
  globalName: 'uniqueText',
});
/** the parameters the effects have where turned on, by their definitions: the viewer's props have none of one that is off */
const { effects } = await import(
  `data:text/javascript;base64,${Buffer.from(
    await bundle(
      `import { PostprocessingParams as P } from '@molstar/graphics/canvas3d/passes/postprocessing';
      const on = (p, name = 'on') => p.map(name).defaultValue;
      export const effects = {
        occlusion: on(P.occlusion), shadow: on(P.shadow), outline: on(P.outline), dof: on(P.dof), bloom: on(P.bloom),
        fxaa: on(P.antialiasing, 'fxaa'), smaa: on(P.antialiasing, 'smaa'),
      };`,
      { format: 'esm', platform: 'node' },
    ),
  ).toString('base64')}`
);

const page = `<!doctype html><meta charset="utf-8"><link rel="stylesheet" href="molstar.css">
<style>html,body{margin:0;height:100%}#app{position:absolute;inset:0}</style>
<div id="app"></div><script src="molstar.js"></script>`;
const mime = { '.js': 'text/javascript', '.css': 'text/css' };
const server = http.createServer((req, res) => {
  const { pathname } = new URL(req.url, 'http://localhost');
  if (pathname === '/structure') return void fs.createReadStream(structure).pipe(res);
  const [, build, ...rest] = decodeURIComponent(pathname).split('/');
  const dir = path.resolve(builds[Number(build)] ?? '.');
  if (!rest.join('/')) return void res.writeHead(200, { 'content-type': 'text/html' }).end(page);
  const file = path.join(dir, rest.join('/'));
  if (!file.startsWith(dir + path.sep) || !fs.existsSync(file)) return void res.writeHead(404).end();
  res.writeHead(200, { 'content-type': mime[path.extname(file)] ?? 'application/octet-stream' });
  fs.createReadStream(file).pipe(res);
});
await new Promise((resolve) => server.listen(0, '127.0.0.1', resolve));

/** in the page, before its scripts: counts what compiles, each text made another by a number from `seed` on */
function instrument(seed) {
  const compiled = { count: 0 };
  window.compiled = compiled;
  let unique = seed;
  const wrap = (type, name, of) => {
    if (!type) return;
    const original = type.prototype[name];
    type.prototype[name] = function (...args) {
      return original.apply(this, of(args));
    };
  };
  const counted = (args) => ((compiled.count += 1), args);
  wrap(window.GPUDevice, 'createShaderModule', ([d]) => [{ ...d, code: uniqueText.uniqueWgsl(d.code, unique++) }]);
  for (const kind of ['Render', 'Compute']) {
    wrap(window.GPUDevice, `create${kind}Pipeline`, counted);
    wrap(window.GPUDevice, `create${kind}PipelineAsync`, counted);
  }
  wrap(window.WebGL2RenderingContext, 'shaderSource', ([shader, code]) => [
    shader,
    code.includes('gl_FragCoord') || /out_FragData|gl_FragColor|gl_FragData/.test(code)
      ? uniqueText.uniqueGlsl(code, unique++)
      : code,
  ]);
  wrap(window.WebGL2RenderingContext, 'linkProgram', counted);
}

/** in the page: a structure opened, the rest, one use */
async function measure({ backend, use, rest, effects }) {
  const wait = (ms) => new Promise((r) => setTimeout(r, ms));
  const { compiled } = window;
  const start = performance.now();
  const viewer = await window.molstar.Viewer.create('app', { layoutShowControls: false, graphicsBackend: backend });
  const { plugin } = viewer;
  const { canvas3d, canvas3dContext } = plugin;
  const { pending } = canvas3d.graphics.resources;

  /** the frames from `begin` on: until one is drawn with nothing pending, and none is for half a second */
  const settle = async (begin, quietMs = 500) => {
    const drawn = [];
    let gap = 0;
    let last = performance.now();
    let running = true;
    const frame = () => {
      const t = performance.now();
      gap = Math.max(gap, t - last);
      last = t;
      if (running) requestAnimationFrame(frame);
    };
    requestAnimationFrame(frame);
    const sub = canvas3d.didDraw.subscribe(() =>
      drawn.push({ t: performance.now(), n: compiled.count, ready: pending.isReady() }),
    );
    drawn.length = 0;
    let count = compiled.count;
    await begin();
    let quiet = performance.now();
    while (performance.now() - quiet < quietMs) {
      await wait(20);
      if (compiled.count !== count || !pending.isReady()) {
        count = compiled.count;
        quiet = performance.now();
      }
    }
    running = false;
    sub.unsubscribe();
    // what the last frame had: what compiles after it is for the next rest (`Canvas3DAttribs.idlePrecompile`)
    const needed = drawn.at(-1)?.n ?? compiled.count;
    // the first frame with all of it, and nothing left pending
    const whole = drawn.find((d) => d.ready && d.n === needed);
    return { drawn, gap, count: needed, whole: whole?.t ?? performance.now() };
  };

  const loading = await settle(() => viewer.loadStructureFromUrl('/structure', 'mmcif', true));
  const loaded = compiled.count;
  await wait(rest);
  const rested = compiled.count;

  const { props } = canvas3d;
  const post = (values) => canvas3d.setProps({ postprocessing: { ...props.postprocessing, enabled: true, ...values } });
  const change = {
    illumination: () => canvas3d.setProps({ illumination: { ...props.illumination, enabled: true } }),
    camera: () =>
      canvas3d.setProps({
        camera: { ...props.camera, mode: props.camera.mode === 'perspective' ? 'orthographic' : 'perspective' },
      }),
    transparency: () =>
      canvas3dContext.setProps({
        transparency: canvas3dContext.props.transparency === 'blended' ? 'wboit' : 'blended',
      }),
    drag: () =>
      canvas3d.setProps({
        trackball: { ...props.trackball, animate: { name: 'spin', params: { speed: 0.2, axis: [0, -1, 0] } } },
      }),
    'multi-sample': () => canvas3d.setProps({ multiSample: { ...props.multiSample, mode: 'on' } }),
    antialiasing: () => {
      const name = props.postprocessing.antialiasing.name === 'smaa' ? 'fxaa' : 'smaa';
      post({ antialiasing: { name, params: effects[name] } });
    },
  }[use];
  const effect = props.postprocessing[use];
  if (!change && !effect) return { error: `no use '${use}'` };
  const run =
    change ??
    (() => post({ [use]: effect.name === 'on' ? { name: 'off', params: {} } : { name: 'on', params: effects[use] } }));
  const t = performance.now();
  const used = await settle(run, use === 'drag' ? 1200 : undefined);
  return {
    load: loading.whole - start,
    loaded,
    rested: rested - loaded,
    used: Math.max(0, used.count - rested),
    first: (used.drawn.find((d) => d.t >= t)?.t ?? NaN) - t,
    whole: used.whole - t,
    gap: used.gap,
    frames: used.drawn.filter((d) => d.t >= t && d.t < t + 1000).length,
  };
}

const median = (a) => [...a].sort((x, y) => x - y)[a.length >> 1];
const columns = ['load', 'loaded', 'rested', 'used', 'first', 'whole', 'gap', 'frames'];
const rows = [];
const url = (build) => `http://127.0.0.1:${server.address().port}/${build}/`;
// another number each run of this script, a text apart by each shader: no earlier one is on disk
let seed = (Date.now() % 40_000) * 100_000;

for (const [build, dir] of builds.entries()) {
  for (const backend of backends) {
    for (const use of uses) {
      const results = Object.fromEntries(caches.map((c) => [c, []]));
      for (let run = 0; run < runs; ++run) {
        const browser = await chromium.launch({
          channel: 'chrome',
          args: [
            '--enable-gpu',
            '--ignore-gpu-blocklist',
            '--enable-unsafe-webgpu',
            '--enable-webgpu-developer-features',
          ],
        });
        try {
          seed += 10_000;
          const context = await browser.newContext({ viewport: { width: 1280, height: 800 } });
          await context.addInitScript(`${texts}\n(${instrument})(${seed % 0x0fffffff});`);
          // the warm page after the cold one, whether that is shown or not
          for (const cache of ['cold', 'warm']) {
            if (cache === 'warm' && !caches.includes('warm')) continue;
            const page = await context.newPage();
            page.on('pageerror', (e) => console.error(String(e)));
            await page.goto(url(build));
            const result = await page.evaluate(measure, { backend, use, rest, effects });
            if (result.error) throw new Error(result.error);
            results[cache]?.push(result);
            await page.close();
          }
        } finally {
          await browser.close();
        }
      }
      for (const cache of caches) {
        const row = { build: dir, backend, use, cache };
        for (const c of columns) row[c] = median(results[cache].map((r) => r[c]));
        rows.push({ ...row, runs: results[cache] });
        console.log(
          [backend, use, cache].map((v) => v.padEnd(13)).join('') +
            columns.map((c) => `${c} ${Math.round(row[c])}`.padEnd(12)).join(''),
        );
      }
    }
  }
}
server.close();
if (out) fs.writeFileSync(out, JSON.stringify(rows));
