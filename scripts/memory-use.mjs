/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// Memory of a particle pack in the built viewer (Playwright, the installed Chrome with a window, WebGPU), through the
// viewer's "Automatic Detail" action. Build the viewer first (`pnpm run build` in apps/viewer).
//
// usage: node scripts/memory-use.mjs --pack <file.mspk> [--effects detail,spacefill,cartoon,...] [--stores off,on]
//                                    [--camera <x,y,z,distance>] [--close <x,y,z,distance>] [--tour]
//                                    [--build <dir>] [--least 5] [--sizes <label>] [--out <file.json>]
//
//   --effects  detail: the action's layers by distance (default); a type: it alone at every distance
//   --stores   off, on the particle page store; a list the viewer draws from it either way (tiled ones as spheres), or
//              not at all, is told and left out
//   --camera   the whole view's point and distance (default: by the scene's sphere, another on the store than off it)
//   --close    a second reading with the camera at a distance from a point, after the whole view's
//   --tour     a last reading of the whole view after the camera went in to its point and out again: what a session
//              holds, as rooms grow to what views need and are kept (on against off the store: with one --camera)
//   --least    the MB from which a kind of buffer is listed
//   --sizes    the size of each buffer of the kinds whose label contains it
//   --out      the readings as JSON, written after each
//
// Every GPU buffer made is counted from the page's start by its label (its numbers left out), every texture by its
// format, as asked for: what a driver pads or keeps is not in it. `now` is what is held at rest, the levels made and
// what that took let go, `peak` the most at one time since the start. The page's arrays are the heap's backing store
// after a collection (- where Chrome does not tell it). The particles are the list's own: of one with templates its top
// list's, not their copies'. The renderables' values are not walked: a read makes those that are made where read
// (`aSegment`, 16 bytes an instance).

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
const close = value('--close')?.split(',').map(Number);
const camera = value('--camera')?.split(',').map(Number);
const tour = args.includes('--tour');
const build = path.resolve(value('--build', path.join(root, 'apps/viewer/build')));
const least = Number(value('--least', '5'));
const sizesOf = value('--sizes');
const out = value('--out');

const html = `<!doctype html><meta charset="utf-8"><link rel="stylesheet" href="molstar.css">
<style>html,body{margin:0;height:100%}#app{position:absolute;inset:0}</style><div id="app"></div>
<script src="molstar.js"></script>`;
const server = http.createServer((request, response) => {
  const name = new URL(request.url, 'http://localhost').pathname;
  if (name === '/pack') return void fs.createReadStream(pack).pipe(response);
  if (name === '/') return void response.writeHead(200, { 'content-type': 'text/html' }).end(html);
  const file = path.join(build, name);
  if (!file.startsWith(build) || !fs.existsSync(file)) return void response.writeHead(404).end();
  response.writeHead(200, { 'content-type': name.endsWith('css') ? 'text/css' : 'text/javascript' });
  fs.createReadStream(file).pipe(response);
});
await new Promise((resolve) => server.listen(0, '127.0.0.1', resolve));

/** In the page before its scripts: counts what the device makes and destroys */
function countResources() {
  const kinds = new Map();
  const all = { now: 0, peak: 0 };
  window.__memory = { kinds, all };
  const track = (resource, label, bytes) => {
    let kind = kinds.get(label);
    if (!kind) kinds.set(label, (kind = { count: 0, now: 0, peak: 0, sizes: {} }));
    const add = (n, b) => {
      kind.count += n;
      kind.sizes[bytes] = (kind.sizes[bytes] ?? 0) + n;
      kind.now += b;
      kind.peak = Math.max(kind.peak, kind.now);
      all.now += b;
      all.peak = Math.max(all.peak, all.now);
    };
    add(1, bytes);
    const { destroy } = resource;
    let isHeld = true;
    resource.destroy = function () {
      if (isHeld) add(-1, -bytes);
      isHeld = false;
      return destroy.call(this);
    };
    return resource;
  };
  const { createBuffer, createTexture } = GPUDevice.prototype;
  GPUDevice.prototype.createBuffer = function (d) {
    return track(createBuffer.call(this, d), (d.label || 'unnamed').replace(/\d+/g, '#'), d.size);
  };
  GPUDevice.prototype.createTexture = function (d) {
    const [w, h = 1, n = 1] = Array.isArray(d.size) ? d.size : [d.size.width, d.size.height, d.size.depthOrArrayLayers];
    const f = d.format;
    const texel = /rgba32/.test(f) ? 16 : /rgba16|rg32/.test(f) ? 8 : /^r8/.test(f) ? 1 : /^(r16|rg8)/.test(f) ? 2 : 4;
    let texels = 0;
    for (let i = 0; i < (d.mipLevelCount ?? 1); ++i)
      texels += Math.max(1, w >> i) * Math.max(1, h >> i) * (d.dimension === '3d' ? Math.max(1, n >> i) : n);
    return track(createTexture.call(this, d), `texture ${f}`, texels * texel * (d.sampleCount ?? 1));
  };
}

const MB = 1048576;
const rows = [];
const browser = await chromium.launch({
  channel: 'chrome',
  headless: false,
  args: ['--enable-unsafe-webgpu', '--disable-renderer-backgrounding', '--disable-backgrounding-occluded-windows'],
});
for (const effect of effects) {
  for (const store of stores) {
    const page = await browser.newPage({ viewport: { width: 1200, height: 1000 } });
    page.on('pageerror', (e) => console.error('page error:', e.message));
    await page.addInitScript(countResources);
    await page.goto(`http://127.0.0.1:${server.address().port}/`);
    const { particles } = await page.evaluate(
      async ({ effect, store }) => {
        const viewer = await window.molstar.Viewer.create('app', {
          layoutShowControls: false,
          graphicsBackend: 'webgpu',
        });
        const { plugin } = viewer;
        window.__plugin = plugin;
        // the canvas as the viewer sets it where it opens a pack (`apps/viewer/src/particle-packs.ts`: its visuals not made here)
        plugin.canvas3d.setProps((props) => {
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
        const actions = state.actions.fromCell(list, plugin);
        const pageStore = store === 'on' ? 'on' : 'auto';
        // a type alone made as a representation of its own, not of the action's layers: the peak would be theirs
        const name = effect === 'detail' ? 'Automatic Detail' : '3D Representation';
        const action = actions.find((a) => a.definition.display.name === name);
        const params = { ...action.createDefaultParams(list.obj, plugin), pageStore };
        if (effect !== 'detail') {
          delete params.pageStore;
          const structure = { type: effect, solidInterior: false };
          params.type = { name: 'target', params: { structure, pageStore, lodFadeBy: 'fragment' } };
        }
        await plugin.runTask(state.applyAction(action, params, list.transform.ref));
        const canvas = plugin.canvas3d;
        if (!canvas.graphics.device) throw new Error('not WebGPU');
        for (let i = 0; i < 60 && !(canvas.boundingSphereVisible.radius > 0); ++i)
          await new Promise((r) => setTimeout(r, 500));
        return { particles: list.obj.data.count };
      },
      { effect, store },
    );
    const session = await page.context().newCDPSession(page);
    /** whether it was read: drawn on the store, or off it, as asked for */
    const read = async (view, camera) => {
      const made = await page.evaluate(async (camera) => {
        const canvas = window.__plugin.canvas3d;
        const { center, radius } = canvas.boundingSphereVisible;
        const [x, y, z, d] = camera ?? [...center, 2.5 * radius];
        canvas.camera.setState({ target: [x, y, z], position: [x, y, z + d], up: [0, 1, 0] }, 0);
        const wait = (ms) => new Promise((r) => setTimeout(r, ms));
        await wait(1500);
        const made = await Promise.race([canvas.whenLevelsMade(), wait(20000).then(() => false)]);
        // past the time the scratch buffers of the last ones made are kept (`ScratchIdleMs`, 3 s)
        await wait(4500);
        return made;
      }, camera);
      await session.send('HeapProfiler.collectGarbage');
      const heap = await session.send('Runtime.getHeapUsage');
      const { all, kinds } = await page.evaluate(() => ({
        all: { ...window.__memory.all },
        kinds: [...window.__memory.kinds].map(([label, k]) => ({ label, ...k })),
      }));
      // the viewer takes the store for some lists by itself (tiled ones as spheres, templates), for others never
      const drawnFrom = kinds.some((k) => k.now > 0 && k.label.startsWith('paged cull')) ? 'on' : 'off';
      if (drawnFrom !== store) {
        console.log(`\n${effect}, store ${store}: left out, the viewer draws it ${drawnFrom} the store`);
        return false;
      }
      const row = {
        effect,
        store,
        view,
        particles,
        made,
        all,
        arrays: heap.backingStorageSize,
        heap: heap.usedSize,
        kinds,
      };
      rows.push(row);
      if (out) fs.writeFileSync(out, JSON.stringify(rows, null, 2));
      const mb = (bytes) => (bytes === undefined ? '-' : (bytes / MB).toFixed(0)).padStart(6);
      console.log(
        `\n${effect}, store ${store}, ${view}, ${particles} particles${made ? '' : ', levels still being made'}`,
      );
      console.log(`GPU now ${mb(all.now)} peak ${mb(all.peak)} | arrays ${mb(row.arrays)} heap ${mb(row.heap)} (MB)`);
      for (const k of kinds.sort((a, b) => b.now - a.now)) {
        if (Math.max(k.now, k.peak) >= least * MB)
          console.log(`${mb(k.now)} peak ${mb(k.peak)} x${k.count} ${k.label}`);
        if (sizesOf && k.label.includes(sizesOf)) {
          const held = Object.entries(k.sizes).flatMap(([bytes, n]) => new Array(n).fill(Number(bytes) / MB));
          console.log(
            `       of ${held
              .sort((a, b) => b - a)
              .map((b) => b.toFixed(1))
              .join(', ')}`,
          );
        }
      }
      return true;
    };
    const isAsAsked = await read('whole', camera);
    if (isAsAsked && close) await read('close', close);
    if (isAsAsked && tour) {
      await page.evaluate(async (camera) => {
        const canvas = window.__plugin.canvas3d;
        const { center, radius } = canvas.boundingSphereVisible;
        const [x, y, z, whole] = camera ?? [...center, 2.5 * radius];
        const ways = [0.7, 0.5, 0.35, 0.25, 0.17, 0.12, 0.08, 0.05, 0.03, 0.02, 0.01];
        for (const share of [...ways, ...ways.reverse()]) {
          canvas.camera.setState({ target: [x, y, z], position: [x, y, z + share * whole], up: [0, 1, 0] }, 0);
          await new Promise((r) => setTimeout(r, 1200));
        }
      }, camera);
      await read('whole after a tour', camera);
    }
    await page.close();
  }
}
await browser.close();
server.close();
