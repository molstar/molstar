/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// Frame times of a particle pack in the built viewer (Playwright, the installed Chrome with a window, WebGPU), through
// the viewer's "Visual Effect (test)" action. Build the viewer first (`pnpm run build` in apps/viewer); run on an
// otherwise idle machine: the card's memory other programs hold counts too.
//
// usage: node scripts/frame-times.mjs --pack <file.mspk> [--effects banded,overlay,spacefill,cartoon,gaussian-surface]
//                                     [--stores off,on] [--views close,whole] [--runs 2] [--builds <dir>,<dir>]
//                                     [--camera <x,y,z,radius>] [--fade fragment|instance] [--tolerance 8]
//                                     [--images <dir>] [--out <file.json>]
//
//   --stores         off, on the particle page store
//   --builds         the viewer's build folders to compare, both of one kind (minified or not); apps/viewer/build
//   --camera         the center and radius the views are of, printed by a run without it: give it to compare runs
//   --images <dir>   the canvas of each view: compare the pictures before the times
//
// A row is the time a frame of finished frames, three in flight (`ms`), a frame alone from its start to its end on the
// GPU (`alone`) and its part on the CPU (`cpu`), medians, and the draw calls (`indirect` ones and `replayed` bundles').
// How it is measured, each for a way of timing that gave wrong figures:
// - finished frames (`onSubmittedWorkDone`), not started ones: a canvas not held to the display's rate starts more
// - ticked here alone: the canvas paused and the plugin's animation loop stopped, or that loop draws a frame more in
//   between; the frames drawn are counted against those asked for, and a row where they differ is marked
// - one canvas size (printed): the viewer's panels open, a smaller canvas took half the time
// - one camera for all, by the first page's bounds: the bounds differ by path and build
// - the levels of detail made and some seconds passed before the first frame counted
// - a fresh page a case, the builds and stores in turn a run, not one after all of the other

import fs from 'node:fs';
import http from 'node:http';
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import { chromium } from 'playwright';

const root = path.resolve(path.dirname(fileURLToPath(import.meta.url)), '..');
const args = process.argv.slice(2).filter((a) => a !== '--');
const value = (name, fallback) => {
  const i = args.indexOf(name);
  return i >= 0 ? args[i + 1] : fallback;
};

const pack = value('--pack');
if (!pack || !fs.existsSync(pack)) {
  console.error('--pack <file.mspk>: a particle pack is needed');
  process.exit(1);
}
const effects = value('--effects', 'banded,overlay').split(',');
const stores = value('--stores', 'off,on').split(',');
const views = value('--views', 'close,whole').split(',');
const runs = Number(value('--runs', '2'));
const builds = value('--builds', path.join(root, 'apps/viewer/build')).split(',');
const images = value('--images');
const out = value('--out');
let camera = value('--camera')?.split(',').map(Number);

for (const build of builds) {
  if (!fs.existsSync(path.join(build, 'molstar.js'))) {
    console.error(`no viewer build in ${build}`);
    process.exit(1);
  }
}

const page = `<!doctype html><meta charset="utf-8"><link rel="stylesheet" href="molstar.css">
<style>html,body{margin:0;height:100%}#app{position:absolute;inset:0}</style>
<div id="app"></div><script src="molstar.js"></script>`;
const mime = { '.js': 'text/javascript', '.css': 'text/css' };

/** serves `/<build>/`: the page and the build's files, and `/pack` */
function serve() {
  const server = http.createServer((req, res) => {
    const { pathname } = new URL(req.url, 'http://localhost');
    if (pathname === '/pack') return void fs.createReadStream(pack).pipe(res);
    const [, build, ...rest] = decodeURIComponent(pathname).split('/');
    const dir = path.resolve(builds[Number(build)] ?? '.');
    const name = rest.join('/');
    if (!name) return void res.writeHead(200, { 'content-type': 'text/html' }).end(page);
    const file = path.join(dir, name);
    if (!file.startsWith(dir + path.sep) || !fs.existsSync(file)) return void res.writeHead(404).end();
    res.writeHead(200, { 'content-type': mime[path.extname(file)] ?? 'application/octet-stream' });
    fs.createReadStream(file).pipe(res);
  });
  return new Promise((resolve) => server.listen(0, '127.0.0.1', () => resolve(server)));
}

/** in the page: the pack opened, the effect set, each view timed */
async function measure({ effect, store, fade, tolerance, views, camera }) {
  const wait = (ms) => new Promise((r) => setTimeout(r, ms));
  const median = (a) => a.sort((x, y) => x - y)[a.length >> 1];
  const { plugin } = await window.molstar.Viewer.create('app', {
    layoutShowControls: false,
    graphicsBackend: 'webgpu',
  });
  const { canvas3d } = plugin;
  const queue = canvas3d.graphics.device?.queue;
  if (!queue) throw new Error('no WebGPU');

  const data = await plugin.builders.data.download({ url: '/pack', isBinary: true });
  await plugin.dataFormats.list.find((f) => f.name === 'particle_pack').provider.parse(plugin, data, {});
  const state = plugin.state.data;
  const list = [...state.cells.values()].find((c) => c.obj?.type?.name === 'Particle List');
  const action = state.actions.fromCell(list, plugin).find((a) => a.definition.display.name === 'Visual Effect (test)');
  if (!action) throw new Error('the viewer has no "Visual Effect (test)" action');
  const defaults = action.createDefaultParams(list.obj, plugin);
  const one = effect !== 'banded' && effect !== 'overlay';
  const effectParams = one
    ? { name: 'one', params: { type: effect } }
    : { name: effect, params: action.definition.params(list.obj, plugin).effect.map(effect).defaultValue };
  const params = {
    ...defaults,
    effect: effectParams,
    pageStore: store === 'on' ? 'on' : 'auto',
    lodFadeBy: fade,
    lodTolerance: tolerance,
  };
  const start = performance.now();
  await plugin.runTask(state.applyAction(action, params, list.transform.ref));
  const build = performance.now() - start;
  await wait(1000);

  const { center, radius } = canvas3d.boundingSphereVisible;
  camera ??= [...center, radius];
  const [x, y, z, r] = camera;
  const rows = [];
  for (const view of views) {
    const at = z + (view === 'whole' ? 2.5 : 0.3) * r;
    const place = (dx) => canvas3d.camera.setState({ target: [x, y, z], position: [x + dx, y, at], up: [0, 1, 0] }, 0);
    place(0);
    await wait(1000);
    const made = await Promise.race([canvas3d.whenLevelsMade(), wait(15000).then(() => false)]);
    await wait(3000);
    await window.__image(view);

    plugin.animationLoop.stop();
    canvas3d.pause();
    await queue.onSubmittedWorkDone();
    let drawn = 0;
    let asked = 0;
    const sub = canvas3d.didDraw.subscribe(() => drawn++);
    // it tells its last frame at once
    drawn = 0;
    const tick = () => {
      place(asked++ % 2 ? 0.01 : -0.01);
      canvas3d.tick(performance.now(), { isSynchronous: true });
    };

    const alone = [];
    const cpu = [];
    for (let n = 0; n < 60; ++n) {
      const t = performance.now();
      tick();
      const ticked = performance.now();
      await queue.onSubmittedWorkDone();
      if (n < 20) continue;
      alone.push(performance.now() - t);
      cpu.push(ticked - t);
    }

    const { calls } = canvas3d.graphics.stats;
    for (const k of Object.keys(calls)) calls[k] = 0;
    tick();
    const draws = calls.drawInstanced + calls.drawInstancedBase + calls.multiDrawInstancedBase;
    const { indirect, replayed } = calls;

    const Frames = 120;
    const pending = [];
    let t0 = 0;
    for (let n = 0; n < Frames + 20; ++n) {
      if (n === 20) t0 = performance.now();
      tick();
      pending.push(queue.onSubmittedWorkDone());
      if (pending.length > 2) await pending.shift();
    }
    await Promise.all(pending);
    const ms = (performance.now() - t0) / Frames;
    sub.unsubscribe();
    rows.push({ view, ms, alone: median(alone), cpu: median(cpu), draws, indirect, replayed, made, asked, drawn });
    // it resumes the canvas too: resumed here as well, two loops run and `stop` ends one
    plugin.animationLoop.start();
  }
  const { width, height } = canvas3d.graphics.getDrawingBufferSize();
  return { camera, build, rows, size: [width, height] };
}

const server = await serve();
const browser = await chromium.launch({
  channel: 'chrome',
  headless: false,
  args: [
    '--enable-unsafe-webgpu',
    '--disable-background-timer-throttling',
    '--disable-renderer-backgrounding',
    '--disable-backgrounding-occluded-windows',
  ],
});
const results = [];
let failed = false;
const f = (v) => v.toFixed(1).padStart(6);
try {
  if (images) fs.mkdirSync(images, { recursive: true });
  for (const effect of effects) {
    for (let run = 0; run < runs; ++run) {
      for (const store of stores) {
        for (let b = 0; b < builds.length; ++b) {
          const id = `${effect} store ${store}${builds.length > 1 ? ` build ${b}` : ''} run ${run}`;
          const tab = await browser.newPage({ viewport: { width: 1200, height: 800 } });
          try {
            await tab.exposeFunction('__image', async (view) => {
              if (images) await tab.screenshot({ path: path.join(images, `${id} ${view}.png`.replaceAll(' ', '-')) });
            });
            await tab.goto(`http://127.0.0.1:${server.address().port}/${b}/`, { waitUntil: 'load' });
            const r = await tab.evaluate(measure, {
              effect,
              store,
              views,
              camera,
              fade: value('--fade', 'fragment'),
              tolerance: Number(value('--tolerance', '8')),
            });
            if (!results.length)
              console.log(`camera ${r.camera.map((v) => v.toFixed(1)).join(',')}, canvas ${r.size.join('x')}`);
            camera ??= r.camera;
            for (const row of r.rows) {
              const wrong = [];
              if (row.asked !== row.drawn) wrong.push(`${row.drawn} frames drawn for ${row.asked} asked: NOT VALID`);
              if (!row.made) wrong.push('levels not made');
              if (row.asked !== row.drawn) failed = true;
              console.log(
                `${id} ${row.view.padEnd(5)} ${f(row.ms)} ms  alone ${f(row.alone)}  cpu ${f(row.cpu)}  draws ${row.draws} (${row.indirect} indirect), ${row.replayed} replayed${wrong.length ? `  [${wrong.join('; ')}]` : ''}`,
              );
              results.push({ effect, run, store, build: builds[b], buildMs: r.build, camera, size: r.size, ...row });
            }
          } catch (e) {
            failed = true;
            console.log(`${id} failed: ${String(e).slice(0, 300)}`);
          } finally {
            await tab.close();
          }
        }
      }
    }
  }
} finally {
  await browser.close();
  server.close();
}
if (out) fs.writeFileSync(out, `${JSON.stringify(results, null, 2)}\n`);
process.exit(failed ? 1 : 0);
