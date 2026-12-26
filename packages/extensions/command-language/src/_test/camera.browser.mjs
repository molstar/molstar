/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The camera of a page's script on a real canvas (_spec §12, The camera): headless Chrome, with frames and with none
// (as a hidden tab). A stand-in canvas has no resets of its own, so it cannot show what these do. By hand:
// `pnpm --filter @molstar/command-language-extension test:browser` (`--channel chrome` for an installed one).

import { readFile } from 'node:fs/promises';
import { fileURLToPath } from 'node:url';
import { build } from 'esbuild';
import { chromium } from 'playwright';

const Data = new URL('../../../../../data/examples/', import.meta.url);
const channelAt = process.argv.indexOf('--channel');

const bundle = await build({
  stdin: { contents: `export * from './struct/mount.js'`, resolveDir: fileURLToPath(new URL('..', import.meta.url)) },
  bundle: true,
  splitting: true,
  format: 'esm',
  outdir: '/out',
  write: false,
  conditions: ['molstar-src'],
  loader: { '.wasm': 'file' },
  define: { 'process.env.NODE_ENV': '"production"' },
  logLevel: 'error',
});
const files = new Map(bundle.outputFiles.map((f) => [f.path, Buffer.from(f.contents)]));

const browser = await chromium.launch({
  ...(channelAt < 0 ? {} : { channel: process.argv[channelAt + 1] }),
  args: ['--use-angle=metal', '--enable-gpu', '--ignore-gpu-blocklist'],
});

async function open(hasFrames) {
  const page = await browser.newPage({ viewport: { width: 700, height: 500 } });
  page.on('pageerror', (e) => console.log('  page error:', e.message));
  await page.route('**/*', async (route) => {
    const { pathname, protocol } = new URL(route.request().url());
    if (protocol === 'data:' || protocol === 'blob:') return route.continue();
    if (pathname === '/') {
      const noFrames = hasFrames ? '' : '<script>window.requestAnimationFrame = () => 0</script>';
      return route.fulfill({ contentType: 'text/html', body: `<!doctype html>${noFrames}<body></body>` });
    }
    const built = files.get(pathname);
    if (built) return route.fulfill({ body: built, contentType: pathname.endsWith('.js') ? 'text/javascript' : '' });
    return readFile(new URL(pathname.split('/').pop(), Data)).then(
      (body) => route.fulfill({ body }),
      () => route.fulfill({ status: 404 }),
    );
  });
  await page.goto('http://localhost/');
  return page;
}

/** In the page: each case's name with what it came to, where that is not what it should be. */
async function cases() {
  const { mount, pymol, run } = await import('/out/stdin.js');
  const [a, b] = await Promise.all(
    ['1cbs_full.bcif', '2ocj.bcif'].map(async (f) => new Uint8Array(await (await fetch(`/${f}`)).arrayBuffer())),
  );
  const place = (id, name, args) => ({
    name,
    about: 'Puts the camera',
    ...args,
    run: async ({ at }, plugin) => {
      const target = at ? { target: at } : { camera: { position: [90, 10, 20], target: [5, 6, 7], up: [0, 1, 0] } };
      await plugin.commands.run(id, { ...target, ...(name === 'glide' ? { durationMs: 800 } : {}) });
    },
  });
  const words = [
    place('camera.set', 'goto'),
    place('camera.set', 'glide'),
    place('camera.frame', 'fr', { args: { at: 'selection' } }),
  ];
  const script = (text, m = a, given = { words }) =>
    pymol(text, {
      ...given,
      files: Object.entries({ 'a.bcif': a, 'b.bcif': b, 'm.bcif': m }).map(([name, data]) => ({ name, data })),
    });
  /** For `run`: the page's words are there. */
  const line = (text) => script(text, a, {});
  const wait = (ms) => new Promise((r) => setTimeout(r, ms));
  const open = async (text, m) => {
    const at = document.body.appendChild(document.createElement('div'));
    at.style.cssText = 'width:600px;height:400px';
    const view = mount(at, script(text, m));
    const said = await view.ready;
    const { engine } = (await view.plugin).host;
    for (let i = 0; !engine.canvas3d && i < 100; i++) await wait(20);
    const { canvas3d } = engine;
    if (!canvas3d) throw new Error('no canvas');
    const camera = () => {
      const { position, target, up } = canvas3d.camera.state;
      return [...position, ...target, ...up].map((x) => Math.round(x * 10) / 10 + 0);
    };
    const update = async (next, file) => {
      const r = await view.update(script(next, file));
      if (!r.ok) throw new Error(JSON.stringify(r.issues));
    };
    const person = (position, target = [1, 2, 3]) => {
      const now = canvas3d.camera.getSnapshot();
      canvas3d.camera.setState(
        { position: Object.assign(now.position, position), target: Object.assign(now.target, target) },
        0,
      );
    };
    const close = async () => {
      await view.dispose();
      at.remove();
    };
    if (!said.ok) throw new Error(JSON.stringify(said.issues));
    return { view, camera, update, person, close };
  };
  const fresh = async (text, m) => {
    const v = await open(text, m);
    const at = v.camera();
    await wait(150);
    const later = v.camera();
    await v.close();
    if (`${at}` !== `${later}`) throw new Error(`moved on by itself: ${at} to ${later}`);
    return at;
  };
  const wrong = [];
  const near = (x, y) => x.every((n, i) => Math.abs(n - y[i]) <= 0.2);
  const same = (name, got, should) => {
    if (!near(got, should)) wrong.push(`${name}: ${got} for ${should}`);
  };
  const test = async (name, work) => {
    try {
      await work();
    } catch (e) {
      wrong.push(`${name}: ${e.message}`);
    }
  };
  /** The update is where a fresh mount is, then and after the canvas had its frames. */
  const updated = (name, before, after, files = []) =>
    test(name, async () => {
      const should = await fresh(after, files[1]);
      const v = await open(before, files[0]);
      await v.update(after, files[1]);
      same(name, v.camera(), should);
      await wait(150);
      same(`${name}, later`, v.camera(), should);
      await v.close();
    });
  const Load = 'load a.bcif';
  await updated('1 anew', `bg_color white\n${Load}\nturn y, 30`, `bg_color black\n${Load}\nturn y, 60`);
  for (const [name, text] of [
    ['2 a surface between', `${Load}\nzoom resi 5\nas surface\nturn y, 60`],
    ['2 a load between', `${Load}\nzoom resi 5\nload b.bcif\nturn y, 60`],
  ])
    await test(name, async () => {
      const zoomed = await fresh(`${Load}\nzoom resi 5`);
      same(name, (await fresh(text)).slice(3, 6), zoomed.slice(3, 6));
    });
  await test('3 run', async () => {
    const v = await open(Load);
    await run(v.view, pymol('zoom resi 5'));
    same('3 run', v.camera(), await fresh(`${Load}\nzoom resi 5`));
    await v.close();
  });
  await test('3 two loads', async () => {
    const [flat, turned] = [await fresh(`${Load}\nload b.bcif`), await fresh(`${Load}\nload b.bcif\nturn y, 60`)];
    same('3 two loads', turned.slice(3, 6), flat.slice(3, 6));
    if (near(flat, turned)) wrong.push('3 two loads: not turned');
  });
  await test('4 undo', async () => {
    const [before, after] = [`${Load}\nzoom resi 5`, `${Load}\nzoom resi 5\nturn y, 30`];
    const should = await fresh(after);
    const v = await open(before);
    const plugin = await v.view.plugin;
    await plugin.commands.run('representation.color', { target: 'ligand', color: 'lime' }, { origin: 'person' });
    await v.update(after);
    for (const id of ['history.undo', 'history.redo', 'history.undo']) {
      await plugin.commands.run(id, {}, { origin: 'person' });
      await v.update(after);
      await wait(100);
      same(`4 ${id}`, v.camera(), should);
    }
    await v.close();
  });
  const Hide = `${Load}\nzoom\nhide everything, polymer`;
  await updated('5 hidden since', `${Hide}\nturn y, 30`, `${Hide}\nturn y, 60`);
  const Gone = `${Load}\nload b.bcif\nzoom a\ndelete a`;
  await updated('5 gone since', `${Gone}\nturn y, 30`, `${Gone}\nturn y, 60`);
  await test('6 a load after a turn', async () => {
    const last = `${Load}\nload b.bcif\nturn y, 30`;
    const should = await fresh(last);
    const v = await open(Load);
    v.person([50, 60, 70]);
    await v.update(`${Load}\nload b.bcif`);
    v.person([50, 60, 70]);
    await v.update(last);
    same('6 a load after a turn', v.camera(), should);
    await v.close();
  });
  await test('7 a turn meanwhile', async () => {
    const v = await open(`${Load}\nzoom resi 5`);
    for (let i = 0; i < 24; i++) {
      const done = v.update(`bg_color ${i % 2 ? 'white' : 'black'}\n${Load}\nzoom resi 5`);
      await wait(i * 8);
      v.person([50 + i, 60, 70]);
      const mine = v.camera();
      await done;
      await wait(30);
      same(`7 after ${i * 8} ms`, v.camera(), mine);
    }
    await v.close();
  });
  await updated('8 another file', 'load m.bcif\nturn y, 30', 'load m.bcif\nturn y, 30', [a, b]);
  const Turned = `${Load}\nzoom resi 5\nturn y, 30`;
  /** `work` leaves the camera where a person has it, then and after the canvas had its frames. */
  const leaves = (name, first, work) =>
    test(name, async () => {
      const v = await open(first);
      v.person([50, 60, 70]);
      await wait(50);
      const mine = v.camera();
      await work(v);
      same(name, v.camera(), mine);
      await wait(150);
      same(`${name}, later`, v.camera(), mine);
      await v.close();
    });
  const fails = async (r) => {
    const { ok, issues } = await r;
    if (ok || !/9999|no\.bcif/.test(issues[0].message)) throw new Error(`failed otherwise: ${issues[0]?.message}`);
  };
  for (const more of ['load b.bcif\nzoom resi 9999', 'load no.bcif', 'as surface\nzoom resi 9999'])
    await leaves(`9 a text that fails: ${more.split('\n')[0]}`, Turned, (v) =>
      fails(v.view.update(script(`${Turned}\n${more}`))),
    );
  await leaves('9 one that fails, from its start', Turned, (v) =>
    fails(v.view.update(script(`bg_color black\n${Load}\nload b.bcif\nzoom resi 9999`))),
  );
  for (const text of ['hide everything\nzoom resi 9999', 'load b.bcif\ncolor red, resi 9999\nzoom resi 9999'])
    await leaves(`9 a run that fails: ${text.split('\n')[0]}`, Turned, (v) => fails(run(v.view, line(text))));
  for (const text of ['load b.bcif', 'load b.bcif\nzoom'])
    for (let ms = 0; ms < 40; ms += 5)
      await leaves(`9 ${text.replace('\n', ', ')} canceled after ${ms} ms`, Turned, async (v) => {
        const stop = new AbortController();
        const done = run(v.view, line(text), { signal: stop.signal });
        await wait(ms);
        stop.abort();
        // (one that was through before is no case)
        const { ok, issues } = await done;
        if (ok) v.person([50, 60, 70]);
        else if (!/Aborted|Stopped|cancel/i.test(issues[0].message)) throw new Error(issues[0].message);
      });
  for (const word of ['goto', 'glide', 'fr resi 5'])
    await test(`10 ${word}`, async () => {
      const at = await fresh(`${Load}\n${word}\ncolor red`);
      if (near(at, await fresh(Load))) throw new Error('not moved');
      const v = await open(`${Load}\n${word}\ncolor red`);
      for (const color of ['blue', 'green', 'yellow', 'red']) {
        await v.update(`${Load}\n${word}\ncolor ${color}`);
        await wait(50);
        same(`10 ${word}, ${color}`, v.camera(), at);
      }
      v.person([50, 60, 70]);
      const mine = v.camera();
      for (const color of ['blue', 'green']) {
        await v.update(`${Load}\n${word}\ncolor ${color}`);
        same(`10 ${word}, ${color}, turned`, v.camera(), mine);
      }
      await v.close();
    });
  const Site = (n) => `${Load}\nselect site, resi ${n}\nfr site`;
  await updated('11 other atoms', Site(5), Site(100));
  for (const text of ['as surface', 'hide everything, polymer', 'load b.bcif', 'goto']) {
    if (text === 'goto') {
      await test('12 a run says it', async () => {
        const v = await open(Load);
        await run(v.view, line(text));
        await wait(100);
        same('12 a run says it', v.camera(), await fresh(`${Load}\n${text}`));
        await v.close();
      });
      continue;
    }
    await test(`12 ${text}`, async () => {
      const v = await open(Load);
      // away from the molecule
      v.person([500, 600, 700], [400, 500, 600]);
      await wait(50);
      const mine = v.camera();
      const r = await run(v.view, line(text));
      if (!r.ok) throw new Error(r.issues[0].message);
      same(`12 ${text}`, v.camera(), mine);
      await wait(150);
      same(`12 ${text}, later`, v.camera(), mine);
      await v.close();
    });
  }
  await test('12 the first load frames', async () => {
    const v = await open('bg_color white');
    const r = await run(v.view, line(Load));
    if (!r.ok) throw new Error(r.issues[0].message);
    same('12 the first load frames', v.camera(), await fresh(Load));
    await wait(150);
    same('12 the first load frames, later', v.camera(), await fresh(Load));
    await v.close();
  });
  return wrong;
}

let failed = false;
for (const hasFrames of [true, false]) {
  const page = await open(hasFrames);
  const wrong = await page.evaluate(cases);
  failed ||= wrong.length > 0;
  console.log(
    `${hasFrames ? 'with frames' : 'with no frames'}: ${wrong.length ? `\n  ${wrong.join('\n  ')}` : 'holds'}`,
  );
  await page.close();
}
await browser.close();
process.exitCode = failed ? 1 : 0;
