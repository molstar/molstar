/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Makes viewer/scene.molsx, the scene that the guide says is made by hand: in the viewer (viewer/), in an installed
// Chrome, by the commands that its buttons run, a step at a time, then saved from it.
// node scripts/scene.mjs   (once `npx tsc -b` was run)

import { cp, readFile, rm, writeFile } from 'node:fs/promises';
import path from 'node:path';
import { fileURLToPath, pathToFileURL } from 'node:url';
import { pack } from '@molstar/app-cli';
import { chromium } from 'playwright';
import { Structure, structureFile } from './files.mjs';

const viewer = fileURLToPath(new URL('../viewer', import.meta.url));

const Title = 'A tunnel made of two';
/** Of the one molecule, the other, and what is a mirror image. */
const [One, Other, Mirror] = ['#1f8a63', '#dfa32a', '#c9376e'];
const chains = (type, params) => [
  { label: 'One molecule', target: 'chain A', type, color: One, params },
  { label: 'The other', target: 'chain B', type, color: Other, params },
];
const mirrored = 'resn DLE+DVA';

const Steps = [
  {
    title: 'Two molecules, end to end',
    text:
      'Gramicidin is an antibiotic that a soil bacterium makes. One molecule of it is a chain of 15 amino acids, wound ' +
      'into a coil. Two of them, end to end, reach through the membrane of a cell.',
    shown: chains('cartoon'),
    from: [0, 0, 1],
    up: [0, 1, 0],
    distance: 48,
  },
  {
    title: 'A hole right through',
    text:
      'Seen from its end, the coil is a tunnel. Potassium and sodium ions go through it in single file, with water ' +
      'between them. With such holes in its membrane, a bacterium cannot keep its ions where it needs them.',
    shown: chains('spacefill'),
    from: [0, 1, 0],
    up: [0, 0, 1],
    distance: 54,
  },
  {
    title: 'Every second one is a mirror image',
    text:
      'A cell’s own proteins are made of left-handed amino acids. Here six of the 15 are right-handed, in pink: from the ' +
      'fourth on, every second one. So all the side chains can point outward, and the middle stays free.',
    shown: [
      ...chains('cartoon', { alpha: 0.35 }),
      { label: 'Its side chains', target: 'chain A and not name N+C+O', type: 'ball-and-stick', color: One },
      { label: 'The other’s', target: 'chain B and not name N+C+O', type: 'ball-and-stick', color: Other },
      { label: 'Right-handed ones', target: `${mirrored} and not name N+C+O`, type: 'ball-and-stick', color: Mirror },
    ],
    from: [0.35, 0.25, 0.9],
    up: [0, 1, 0],
    distance: 48,
  },
  {
    title: 'Six bonds in the middle',
    text:
      'The two are not joined into one molecule. Six hydrogen bonds hold them together where they meet. When these let ' +
      'go, the two drift apart in the membrane, and the tunnel is gone.',
    shown: [
      ...chains('cartoon', { alpha: 0.25 }),
      {
        label: 'Its first five',
        target: 'chain A and resi 1-5 and name N+CA+C+O+CN+O1',
        type: 'ball-and-stick',
        color: One,
      },
      {
        label: 'The other’s',
        target: 'chain B and resi 1-5 and name N+CA+C+O+CN+O1',
        type: 'ball-and-stick',
        color: Other,
      },
    ],
    bonds: [
      [1, 'N', 5, 'O'],
      [1, 'O', 5, 'N'],
      [3, 'N', 3, 'O'],
      [3, 'O', 3, 'N'],
      [5, 'N', 1, 'O'],
      [5, 'O', 1, 'N'],
    ],
    from: [0.2, 0.15, 1],
    up: [0, 1, 0],
    distance: 26,
  },
];

/** In the viewer's page. */
async function make({ Structure, Title, Steps }) {
  const { plugin } = globalThis.viewer;
  const run = async (id, args = {}) => {
    const r = await plugin.commands.run(id, args);
    if (!r.ok) throw new Error(`${id}: ${r.message} ${r.hint ?? ''}`);
    return r.value;
  };
  await run('data.load-url', { url: Structure, format: 'mmcif' });
  const { target } = await run('camera.snapshot');
  const drawn = new Set();
  for (const { title, text, shown, bonds = [], from, up, distance } of Steps) {
    for (const { ref } of await run('component.list')) await run('component.remove', { ref });
    for (const ref of drawn) await run('measurement.remove', { ref });
    drawn.clear();
    for (const { label, target, type, color, params } of shown) {
      await run('representation.set', { target, type, params, label });
      await run('representation.color', { target, color, types: [type] });
    }
    for (const [a, name, b, other] of bonds) {
      const at = (chain, residue, atom) => ({ chain, residue, atom });
      const { ref } = await run('measurement.add-distance', { a: at('A', a, name), b: at('B', b, other) });
      // (the lines alone: numbers this small are not read, least of all on a phone)
      await run('measurement.set-options', { ref, values: { customText: ' ', linesColor: 0x7d8f86, linesSize: 0.1 } });
      drawn.add(ref);
    }
    const length = Math.hypot(...from);
    const position = target.map((x, i) => x + (from[i] / length) * distance);
    await run('camera.set', { camera: { target, position, up }, durationMs: 0 });
    await new Promise((r) => setTimeout(r, 400));
    await run('snapshot.add', { title, description: text });
  }
  await run('snapshot.apply', { key: plugin.models.snapshots.steps.value[0].key });
  // (the camera moves there: saved once it is)
  await new Promise((r) => setTimeout(r, 1500));
  const { bytes } = await run('session.save', { form: 'archive', title: Title });
  return [...bytes];
}

// (in the package, whose Mol* it is packed with)
const out = fileURLToPath(new URL('../build/scene', import.meta.url));
const browser = await chromium.launch({ channel: 'chrome' });
try {
  const from = path.join(out, 'viewer');
  await cp(viewer, from, { recursive: true, filter: (file) => !file.endsWith('.molsx') });
  // (nothing is saved yet)
  const script = path.join(from, 'viewer.js');
  await writeFile(script, (await readFile(script, 'utf8')).replace(/^ *loads: .*\n/m, ''));
  await pack({ app: from, out: path.join(out, 'site') });
  const page = await browser.newPage({ viewport: { width: 1280, height: 800 } });
  page.on('pageerror', (e) => console.error(e.message));
  const { bytes } = await structureFile();
  await page.route(Structure, (route) =>
    route.fulfill({ body: Buffer.from(bytes), headers: { 'access-control-allow-origin': '*' } }),
  );
  await page.goto(pathToFileURL(path.join(out, 'site/index.html')).href);
  await page.waitForFunction(() => globalThis.viewer);
  const session = await page.evaluate(make, { Structure, Title, Steps });
  await writeFile(path.join(viewer, 'scene.molsx'), new Uint8Array(session));
  console.log(`scene.molsx: ${Steps.length} steps, ${session.length} bytes`);
  if (process.argv[2]) {
    for (const [i] of Steps.entries()) {
      await page.evaluate((i) => {
        const { commands, models } = globalThis.viewer.plugin;
        return commands.run('snapshot.apply', { key: models.snapshots.steps.value[i].key });
      }, i);
      await page.waitForTimeout(1500);
      await page.screenshot({ path: path.join(process.argv[2], `step-${i + 1}.png`) });
    }
  }
} finally {
  await browser.close();
  await rm(out, { recursive: true, force: true });
}
