/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// Frame times of a particle pack in the built viewer (Playwright, the installed Chrome with a window, WebGPU), through
// the viewer's "Automatic Detail" action. Build the viewer first (`pnpm run build` in apps/viewer); run on an
// otherwise idle machine: the card's memory other programs hold counts too.
//
// usage: node scripts/frame-times.mjs --pack <file.mspk> [--effects detail,spacefill,ball-and-stick,cartoon,gaussian-surface]
//                                     [--stores off,on] [--views close,whole] [--runs 2] [--builds <dir>,<dir>]
//                                     [--camera <x,y,z,radius>] [--fade fragment|instance] [--tolerance 4]
//                                     [--ortho] [--colors element:0.5,residue-name:2]
//                                     [--caps off,on] [--images <dir>] [--out <file.json>]
//
//   --stores         off, on the particle page store
//   --effects        detail: the action's layers by distance (default); a type: it alone at every distance
//   --ortho          an orthographic view
//   --colors         levels of color of every layer in the action's place, each until a size on screen (Å a pixel)
//                    `element:0.5:next`: its carbons' color (next, particle, element: the default)
//   --caps           off, on: the caps where the near plane cuts a surface (`solidInterior`)
//   --builds         the viewer's build folders to compare, both of one kind (minified or not); apps/viewer/build
//   --camera         the center and radius the views are of, printed by a run without it: give it to compare runs
//   --images <dir>   the canvas of each view: compare the pictures before the times
//
// A row is the time a frame of finished frames, three in flight (`ms`, their mean; then the median and the longest time
// between two: a mean far over the median is a stall, often another program's), the medians of a frame alone from its
// start to its end on the GPU (`alone`) and of its part on the CPU (`cpu`), and the draw calls (`indirect` ones and
// `replayed` bundles').
// How it is measured, each for a way of timing that gave wrong figures:
// - finished frames (`onSubmittedWorkDone`), not started ones: a canvas not held to the display's rate starts more
// - ticked here alone: the canvas paused and the plugin's animation loop stopped, or that loop draws a frame more in
//   between; the frames drawn are counted against those asked for, and a row where they differ is marked
// - one canvas size (printed): the viewer's panels open, a smaller canvas took half the time
// - one camera for all, by the first page's bounds: the bounds differ by path and build
// - the levels of detail made and some seconds passed before the first frame counted
// - a fresh page a case, the builds and stores in turn a run, not one after all of the other; every other run has the
//   builds the other way round: the second page a browser opens is 5 to 15 % slower where the CPU sets the time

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
const effects = value('--effects', 'detail').split(',');
const stores = value('--stores', 'off,on').split(',');
const capsOf = value('--caps', 'off').split(',');
const views = value('--views', 'close,whole').split(',');
const runs = Number(value('--runs', '2'));
const builds = value('--builds', path.join(root, 'apps/viewer/build')).split(',');
const colors = (value('--colors') ?? '')
  .split(',')
  .filter(Boolean)
  .map((c) => ({
    coloring: c.split(':')[0],
    until: Number(c.split(':')[1]),
    carbonColor: c.split(':')[2] ?? 'element',
  }));
const ortho = args.includes('--ortho');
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
async function measure({ effect, store, caps, fade, tolerance, ortho, colors, views, camera }) {
  const wait = (ms) => new Promise((r) => setTimeout(r, ms));
  const median = (a) => a.sort((x, y) => x - y)[a.length >> 1];
  const { plugin } = await window.molstar.Viewer.create('app', {
    layoutShowControls: false,
    graphicsBackend: 'webgpu',
  });
  const { canvas3d } = plugin;
  const queue = canvas3d.graphics.device?.queue;
  if (!queue) throw new Error('no WebGPU');
  // the canvas as the viewer sets it where it opens a pack (`apps/viewer/src/particle-packs.ts`: its visuals not made here)
  canvas3d.setProps((props) => {
    props.cameraClipping.far = false;
    props.hiZ.occluderOpticalDepth = 12;
    const { occlusion } = props.postprocessing;
    if (occlusion.name !== 'on') throw new Error('occlusion is off by default: set it as the viewer does');
    occlusion.params.multiScale = { name: 'on', params: { baseDistance: 4, spacing: 3, reach: 3 } };
  });

  const data = await plugin.builders.data.download({ url: '/pack', isBinary: true });
  await plugin.dataFormats.list.find((f) => f.name === 'particle_pack').provider.parse(plugin, data, {});
  const state = plugin.state.data;
  const list = [...state.cells.values()].find((c) => c.obj?.type?.name === 'Particle List');
  const action = state.actions.fromCell(list, plugin).find((a) => a.definition.display.name === 'Automatic Detail');
  if (!action) throw new Error('the viewer has no "Automatic Detail" action');
  const params = {
    ...action.createDefaultParams(list.obj, plugin),
    pageStore: store === 'on' ? 'on' : 'auto',
    ...(tolerance === undefined ? {} : { lodTolerance: tolerance }),
  };
  const start = performance.now();
  await plugin.runTask(state.applyAction(action, params, list.transform.ref));
  // one type alone: the first layer made it at every distance, the others removed
  const isOne = effect !== 'detail';
  const update = plugin.build();
  const layers = [...state.cells.values()].filter(
    (c) => c.transform.transformer.definition.name === 'particles-representation-3d' && c.transform.tags?.length,
  );
  layers.forEach((cell, i) => {
    if (isOne && i > 0) return void update.delete(cell.transform.ref);
    const { type, ...rest } = cell.transform.params;
    const structure = { ...type.params.structure, solidInterior: caps === 'on' };
    if (isOne) Object.assign(structure, { type: effect, fallbackLod: [0, 0, 0], fallbackSize: 1, colorLevels: [] });
    if (colors.length > 0) structure.colorLevels = colors;
    const own = { ...type.params, structure, lodFadeBy: fade, ...(isOne ? { lod: [0, 0, 0] } : {}) };
    update.to(cell.transform.ref).update({ ...rest, type: { ...type, params: own } });
  });
  await update.commit();
  const build = performance.now() - start;
  await wait(1000);

  if (ortho) canvas3d.setProps({ camera: { ...canvas3d.props.camera, mode: 'orthographic' } });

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
    const ends = [];
    let t0 = 0;
    for (let n = 0; n < Frames + 20; ++n) {
      if (n === 20) t0 = performance.now();
      tick();
      pending.push(queue.onSubmittedWorkDone().then(() => ends.push(performance.now())));
      if (pending.length > 2) await pending.shift();
    }
    await Promise.all(pending);
    const ms = (performance.now() - t0) / Frames;
    const between = ends.slice(20).map((t, i) => t - ends[19 + i]);
    const longest = Math.max(...between);
    sub.unsubscribe();
    const medians = { median: median(between), alone: median(alone), cpu: median(cpu) };
    rows.push({ view, ms, ...medians, longest, draws, indirect, replayed, made, asked, drawn });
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
      for (const [store, caps] of stores.flatMap((s) => capsOf.map((c) => [s, c]))) {
        const order = builds.map((_, b) => b);
        for (const b of run % 2 ? order.reverse() : order) {
          const id = `${effect} store ${store}${capsOf.length > 1 ? ` caps ${caps}` : ''}${builds.length > 1 ? ` build ${b}` : ''} run ${run}`;
          const tab = await browser.newPage({ viewport: { width: 1200, height: 800 } });
          try {
            await tab.exposeFunction('__image', async (view) => {
              if (images) await tab.screenshot({ path: path.join(images, `${id} ${view}.png`.replaceAll(' ', '-')) });
            });
            await tab.goto(`http://127.0.0.1:${server.address().port}/${b}/`, { waitUntil: 'load' });
            const r = await tab.evaluate(measure, {
              effect,
              store,
              colors,
              caps,
              views,
              camera,
              fade: value('--fade', 'fragment'),
              tolerance: value('--tolerance') === undefined ? undefined : Number(value('--tolerance')),
              ortho,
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
                `${id} ${row.view.padEnd(5)} ${f(row.ms)} ms (${f(row.median)}, longest${f(row.longest)})  alone ${f(row.alone)}  cpu ${f(row.cpu)}  draws ${row.draws} (${row.indirect} indirect), ${row.replayed} replayed${wrong.length ? `  [${wrong.join('; ')}]` : ''}`,
              );
              results.push({
                effect,
                run,
                store,
                caps,
                build: builds[b],
                buildMs: r.build,
                camera,
                size: r.size,
                ...row,
              });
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
