/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import assert from 'node:assert/strict';
import { access, mkdir, mkdtemp, readFile, readdir, rm, symlink } from 'node:fs/promises';
import { createRequire } from 'node:module';
import { tmpdir } from 'node:os';
import { dirname, extname, join, resolve } from 'node:path';
import { fileURLToPath } from 'node:url';

const here = dirname(fileURLToPath(import.meta.url));
const root = resolve(here, '../..');
const Site = 'https://page.test/';

const Types = {
  '.html': 'text/html',
  '.js': 'text/javascript',
  '.css': 'text/css',
  '.json': 'application/json',
  '.mvsj': 'application/json',
};

/** The entries' files; 1h9t (a protein on its DNA) is not among the example files: 1tup, one too, stands in. */
const Entries = { '1cbs': 'data/examples/1cbs_full.bcif', '1h9t': 'data/examples/1tup.bcif' };

const file = (address, packed) => {
  const { host, pathname } = new URL(address);
  if (host === 'cdn.jsdelivr.net') {
    const path = pathname.match(/^\/npm\/molstar@[^/]+\/(build\/.+)$/)?.[1];
    return path && join(packed, path);
  }
  if (host === 'raw.githubusercontent.com') {
    const path = pathname.match(/^\/molstar\/molstar\/master\/(.+)$/)?.[1];
    return path && join(root, path);
  }
  if (host === 'www.ebi.ac.uk') {
    const id = pathname.match(/^\/pdbe\/entry-files\/(?:download\/)?(\w+)\.bcif$/)?.[1];
    return id && Entries[id] && join(root, Entries[id]);
  }
};

const page = (name) => readFile(join(here, `${name}.html`), 'utf8');
const fill = (html, values) =>
  Object.entries(values).reduce((s, [name, value]) => s.replaceAll(`{{${name}}}`, () => value), html);

/** Two snapshots, each with a text, as a story has. */
async function story() {
  const root1 = JSON.parse(await readFile(join(root, 'data/examples/mvs/1cbs.mvsj'), 'utf8')).root;
  const snapshot = (key, description) => ({
    root: root1,
    metadata: { key, title: key, description, description_format: 'markdown', linger_duration_ms: 1000 },
  });
  return {
    kind: 'multiple',
    metadata: { version: '1', timestamp: '2026-01-01T00:00:00Z' },
    snapshots: [snapshot('one', '# The first text'), snapshot('two', '# The second text')],
  };
}

const viewerDrew = () =>
  (globalThis.molstar?.Viewer.instances ?? []).length > 0 &&
  molstar.Viewer.instances.every((v) => (v.plugin.canvas3d?.reprCount.value ?? 0) > 0);
const storyDrew = () =>
  document.querySelector('mvs-stories-viewer canvas') &&
  document.body.innerText.includes('The first text') &&
  (mvsStories.getContext().state.currentStoryData.value ?? null) !== null;

/** 5.x's names in its globals; each still there. */
const namesOf = (global) => {
  const names = [];
  const walk = (o, depth, before) => {
    for (const k of Object.keys(o)) {
      names.push(before + k);
      if (depth && o[k] && typeof o[k] === 'object') walk(o[k], depth - 1, `${before}${k}.`);
    }
  };
  walk(globalThis[global], 2, '');
  const { Viewer } = globalThis[global];
  if (Viewer) {
    names.push(...Object.getOwnPropertyNames(Viewer).map((k) => `Viewer.${k}`));
    names.push(...Object.getOwnPropertyNames(Viewer.prototype).map((k) => `Viewer#${k}`));
  }
  return names.sort();
};

const Head = (path) =>
  `<!DOCTYPE html><script src="https://cdn.jsdelivr.net/npm/molstar@latest/build/${path}.js"></script>
<link rel="stylesheet" href="https://cdn.jsdelivr.net/npm/molstar@latest/build/${path}.css">`;
const viewerPage = (
  options,
) => `${Head('viewer/molstar')}<div id="app" style="position:relative;height:400px"></div><script>
molstar.Viewer.create('app', ${options}).then((v) => v.loadMvsFromUrl('https://raw.githubusercontent.com/molstar/molstar/master/examples/mvs/1cbs.mvsj', 'mvsj'));
</script>`;

async function cases() {
  const mvsj = await readFile(join(root, 'data/examples/mvs/1cbs.mvsj'), 'utf8');
  const text = JSON.stringify(await story());
  const spec = (state) => ({ version: 'latest', format: 'mvsj', state: JSON.stringify(state) });
  const stories = {
    'js-path': 'https://cdn.jsdelivr.net/npm/molstar@5.14.0/build/mvs-stories/mvs-stories.js',
    'css-path': 'https://cdn.jsdelivr.net/npm/molstar@5.14.0/build/mvs-stories/mvs-stories.css',
    'extra-links': '',
    title: 'Untitled Story',
  };
  const docs = (await readdir(here)).filter((f) => /^mol-view-spec-docs-\d+\.html$/.test(f)).sort();
  return [
    { name: 'mol-view-spec, viewer', html: fill(await page('mol-view-spec-viewer'), spec(mvsj)), drew: viewerDrew },
    { name: 'mol-view-spec, stories', html: fill(await page('mol-view-spec-stories'), spec(text)), drew: storyDrew },
    ...(await Promise.all(
      docs.map(async (f) => ({ name: f, html: await page(f.replace('.html', '')), drew: viewerDrew })),
    )),
    {
      name: 'mol-view-stories, the story in the page',
      html: fill(await page('mol-view-stories'), {
        ...stories,
        loader: `var mvsData = ${text};\n\n        mvsStories.loadFromData(mvsData, { format: 'mvsj' });`,
      }),
      drew: storyDrew,
    },
    {
      name: 'mol-view-stories, the story beside it',
      html: fill(await page('mol-view-stories'), {
        ...stories,
        loader: `mvsStories.loadFromURL('./story.mvsj', { format: 'mvsj' });`,
      }),
      files: { 'story.mvsj': text },
      drew: storyDrew,
    },
    {
      name: "5.x's names of an extension and an option",
      html: viewerPage(`{ layoutShowControls: false, extensions: ['mvs', 'mp4-export'], preferWebgl1: true }`),
      drew: () =>
        (molstar.Viewer.instances[0]?.plugin.canvas3d?.reprCount.value ?? 0) > 0 &&
        // (a canvas gives the context it has, and null for another)
        !!document.querySelector('#app canvas').getContext('webgl'),
    },
    {
      name: 'an extension and an option that do not exist',
      html: viewerPage(`{ layoutShowControls: false, extensions: ['mvs', 'cellpack'], layoutShowToolbar: true }`),
      drew: viewerDrew,
      warns: [/no extension 'cellpack'/, /'layoutShowToolbar'/],
    },
  ];
}

const Readme = join(root, 'distributions/molstar/README.md');
/** The scene of `#app` is drawn, and nothing of it is missing. */
const sceneDrew = async () => {
  const at = document.getElementById('app');
  const said = (await at?.molstar?.describe()) ?? '';
  return !!at?.querySelector('canvas') && said.includes('1CBS') && !/failed|problem/i.test(said);
};
const threw = (text) => (told) => told.some((m) => m.includes(text));

/** `molstar`'s own files as a page gets them: the readme's pages, both scripts, no server to ask. */
async function viewCases() {
  const [first, script] = [...(await readFile(Readme, 'utf8')).matchAll(/```html\n([\s\S]*?)```/g)].map((m) => m[1]);
  const at = 'https://cdn.jsdelivr.net/npm/molstar@6.0.0/build';
  const view = `<script src="${at}/view/molstar-view.global.js"></script>`;
  const classic = `<script src="${at}/viewer/molstar.js"></script>`;
  const box =
    '<!DOCTYPE html><div id="app" style="height:400px"></div><div id="old" style="position:relative;height:300px"></div>';
  const both = `<script>
    const scene = molstar.mount('app', molstar.structure('1cbs'));
    molstar.Viewer.create('old', { layoutShowControls: false }).then((v) => v.loadPdb('1cbs'));
  </script>`;
  const bothDrew = async () =>
    (molstar.Viewer.instances?.[0]?.plugin.canvas3d?.reprCount.value ?? 0) > 0 &&
    /^(?![^]*failed)[^]*1CBS/i.test(await document.getElementById('app').molstar?.describe());
  const data = await readFile(join(root, 'data/examples/1cbs_updated.cif'), 'utf8').catch(() =>
    readFile(join(root, 'data/examples/1crn.cif'), 'utf8'),
  );
  return [
    { name: "molstar's readme, the first page", html: first, drew: sceneDrew },
    { name: "molstar's readme, the plain script", html: script, drew: sceneDrew },
    { name: 'the new script, then the classic viewer’s', html: `${box}${view}${classic}${both}`, drew: bothDrew },
    { name: 'the classic viewer’s script, then the new', html: `${box}${classic}${view}${both}`, drew: bothDrew },
    {
      name: "5.x's Viewer asked of the new script",
      html: `${box}${view}<script>molstar.Viewer.create('app')</script>`,
      drew: () => true,
      fails: threw('build/viewer/molstar.js'),
    },
    {
      name: 'an element with the id molstar, both scripts',
      html: `<!DOCTYPE html><div id="molstar" style="height:400px"></div>${view}${classic}<script>
        const view = molstar.mount('molstar', molstar.structure('1cbs', molstar.focus('ligand')));
        view.ready.then(({ ok, issues }) => {
          window.isSaid = ok && !!molstar.Viewer.create;
          document.title = JSON.stringify(issues);
        });
      </script>`,
      drew: () => window.isSaid === true && !!document.getElementById('molstar').querySelector('canvas'),
    },
    {
      name: 'a feature and a panel, by the module',
      html: `${box}<script type="module">
        import * as molstar from '${at}/view/molstar-view.js';
        const { Tools, Measurement } = await molstar.features();
        const mount = molstar.createMount([molstar.Parts, molstar.MolViewSpec], { features: [Tools, Measurement] });
        const view = mount('app', molstar.structure('1cbs'));
        const plugin = await view.plugin;
        if (!plugin) document.title = JSON.stringify(await view.ready);
        const { createStructUi } = await molstar.panels();
        window.isMade = plugin.commands.registered('measurement.add') && !!createStructUi(plugin);
      </script>`,
      drew: () => window.isMade === true,
    },
    {
      name: 'a view’s sequence, and letters alone',
      html: `${box}<div id="letters"></div><div id="own"></div><script type="module">
        import * as molstar from '${at}/view/molstar-view.js';
        import { mountSequence } from '${at}/view/molstar-seq.js';
        const view = molstar.mount('app', molstar.structure('1cbs'));
        const both = [molstar.mountSequence('letters', view), mountSequence('own', 'MPNFSGNWKIIRSENFEELLK')];
        const said = await Promise.all(both.map((s) => s.ready));
        document.title = JSON.stringify(said);
        window.isSaid = said.every((s) => s.ok);
      </script>`,
      drew: () =>
        window.isSaid &&
        ['letters', 'own'].every((id) => document.getElementById(id).querySelector('canvas')?.height > 20),
    },
    {
      name: 'no server to be reached: said, and the file itself drawn',
      html: `${box}${view}<script>
        const view = molstar.mount('app', molstar.structure('9zzz'));
        view.ready.then(async ({ issues }) => {
          const said = issues.some((i) => /could not reach/.test(i.message) && /data, format/.test(i.hint));
          const { ok } = await view.update(molstar.structure({ data: ${JSON.stringify(data).replaceAll('</', '<\\/')}, format: 'mmcif' }));
          window.isSaid = said && ok;
          if (!window.isSaid) document.title = JSON.stringify(issues);
        });
      </script>`,
      blocked: /9zzz/,
      drew: () => window.isSaid === true,
      fails: (told) => told.length > 0 && told.every((m) => /ERR_FAILED|Failed to load/.test(m)),
    },
  ];
}

/** `molstar` and 5.x's `molstar/lib/…` by name, as Node reads the packed `package.json`; what is wrong. */
async function checkNames(packed) {
  const dir = await mkdtemp(join(tmpdir(), 'molstar-names-'));
  try {
    await mkdir(join(dir, 'node_modules'));
    await symlink(packed, join(dir, 'node_modules/molstar'), 'dir');
    const from = createRequire(join(dir, 'page.js'));
    const problems = [];
    await access(from.resolve('molstar')).catch(() => problems.push('molstar: its entry is not in the package'));
    for (const name of ['molstar/lib/mol-plugin/context', 'molstar/lib/mol-plugin-ui/index.js']) {
      let said = 'nothing';
      try {
        from(name);
      } catch (e) {
        said = e.message;
      }
      if (!said.includes('migrating-from-v5')) problems.push(`${name}: ${said}`);
    }
    console.log(`${problems.length ? 'FAILED' : 'ok'}  molstar and molstar/lib/… by name`);
    return problems;
  } finally {
    await rm(dir, { recursive: true, force: true });
  }
}

/** The 5.x pages, and `molstar`'s own, against `packed`, an unpacked `molstar`. */
export async function checkPages(browser, packed) {
  const problems = await checkNames(packed);
  for (const { name, html, files = {}, drew, warns = [], blocked, fails } of [
    ...(await cases()),
    ...(await viewCases()),
  ]) {
    const context = await browser.newContext();
    const tab = await context.newPage();
    const errors = [];
    const said = [];
    tab.on('pageerror', (e) => errors.push(e.message));
    tab.on('console', (m) => {
      if (m.type() === 'error') errors.push(`console: ${m.text()}`);
      if (m.type() === 'warning') said.push(m.text());
    });
    await tab.route(/^https?:/, async (route) => {
      const address = route.request().url();
      if (blocked?.test(address)) return route.abort();
      if (address === Site) return route.fulfill({ contentType: 'text/html', body: html });
      if (address === `${Site}favicon.ico`) return route.fulfill({ status: 204 });
      const own = address.startsWith(Site) ? files[address.slice(Site.length)] : undefined;
      const headers = { 'access-control-allow-origin': '*' };
      if (own !== undefined) return route.fulfill({ body: own, headers });
      const path = file(address, packed);
      const isThere =
        path &&
        (await access(path).then(
          () => true,
          () => false,
        )); // prettier-ignore
      if (!isThere) {
        errors.push(`asked for ${address}`);
        return route.fulfill({ status: 404, body: '' });
      }
      return route.fulfill({ body: await readFile(path), contentType: Types[extname(path)], headers });
    });
    await tab.goto(Site);
    const isDrawn = await tab.waitForFunction(drew, undefined, { timeout: 45000 }).then(
      () => true,
      () => false,
    );
    if (fails) {
      const isTold = fails(errors);
      errors.length = 0;
      if (!isTold) errors.push('its error was not told');
    }
    if (!isDrawn) errors.push(`no picture (${await tab.title()})`);
    for (const w of warns) if (!said.some((s) => w.test(s))) errors.push(`not warned of ${w}`);
    console.log(`${errors.length ? 'FAILED' : 'ok'}  ${name}`);
    if (errors.length) problems.push(`${name}: ${[...new Set(errors)].join('; ')}`);
    await context.close();
  }

  const recorded = JSON.parse(await readFile(join(here, 'names-5.14.0.json'), 'utf8'));
  for (const [global, path] of [
    ['molstar', 'viewer/molstar'],
    ['mvsStories', 'mvs-stories/mvs-stories'],
  ]) {
    const tab = await browser.newPage();
    await tab.addScriptTag({ path: join(packed, `build/${path}.js`) });
    const now = new Set(await tab.evaluate(namesOf, global));
    const gone = recorded[global].filter((n) => !now.has(n));
    if (gone.length) problems.push(`${global} lost ${gone.join(', ')}`);
    console.log(`${gone.length ? 'FAILED' : 'ok'}  ${global}: ${recorded[global].length} names of 5.14.0`);
    await tab.close();
  }
  assert.deepEqual(problems, [], problems.join('\n'));
}

export { namesOf };
