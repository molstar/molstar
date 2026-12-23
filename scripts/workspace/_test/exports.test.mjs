import assert from 'node:assert/strict';
import { mkdtemp, mkdir, writeFile, rm, realpath } from 'node:fs/promises';
import { tmpdir } from 'node:os';
import path from 'node:path';
import { spawnSync } from 'node:child_process';
import { test } from 'vitest';
import { pathToFileURL } from 'node:url';
import {
  compactExports,
  expandExports,
  publishedExports,
  resolveExport,
  exportFiles,
  sourceOutputs,
  tsxBehindTsWildcard,
  tsxExportMessage,
} from '../exports.mjs';

const moduleEntry = (name, ext = 'ts') => ({
  'molstar-src': `./src/${name}.${ext}`,
  types: `./lib/${name}.d.ts`,
  import: `./lib/${name}.js`,
});

test('compaction preserves nested exports, aliases, mixed TS/TSX, Sass and private exclusions', () => {
  const original = {
    '.': moduleEntry('index'),
    './index': moduleEntry('index'),
    './deep/one': moduleEntry('deep/one'),
    './view': moduleEntry('view', 'tsx'),
    './task': moduleEntry('task/index'),
    './task/index': moduleEntry('task/index'),
    './ambient': { types: './src/ambient.d.ts' },
  };
  for (const skin of ['light', 'dark']) {
    original[`./skin/${skin}.scss`] = {
      'molstar-src': `./src/skin/${skin}.scss`,
      sass: `./src/skin/${skin}.scss`,
      default: `./lib/skin/${skin}.scss`,
    };
    original[`./skin/${skin}.css`] = `./lib/skin/${skin}.css`;
  }
  const sources = [
    'index.ts',
    'deep/one.ts',
    'view.tsx',
    'task/index.ts',
    'ambient.d.ts',
    'deep/_test/private.test.ts',
    'skin/light.scss',
    'skin/dark.scss',
  ];
  const files = sources
    .map((file) => `src/${file}`)
    .concat(
      ['index', 'deep/one', 'view', 'task/index'].flatMap((name) => [`lib/${name}.js`, `lib/${name}.d.ts`]),
      ['light', 'dark'].map((name) => `lib/skin/${name}.css`),
    );
  const compact = compactExports(original, sources);
  assert(compact['./*']);
  assert(compact['./*.scss']);
  assert(compact['./*.css']);
  assert.deepEqual(expandExports(compact, files), original);
  assert.equal(resolveExport(compact, './deep/_test/private.test'), null);
  assert.equal(resolveExport(compact, './ambient.d'), null);
  assert.deepEqual(compactExports(compact, sources), compact);
});

test('wildcard resolution matches Node for exact overrides, nested patterns and null exclusions', async () => {
  const dir = await realpath(await mkdtemp(path.join(tmpdir(), 'molstar-export-patterns-')));
  try {
    const exports = {
      './*': moduleEntry('*'),
      './ui/*': moduleEntry('ui/*', 'tsx'),
      './ui/special': moduleEntry('special'),
      './*.scss': { sass: './src/*.scss', default: './lib/*.scss' },
      './private/*': null,
      './ui/_test/*': null,
    };
    await mkdir(path.join(dir, 'node_modules/fixture'), { recursive: true });
    await writeFile(
      path.join(dir, 'node_modules/fixture/package.json'),
      JSON.stringify({ name: 'fixture', type: 'module', exports }),
    );
    const keys = [
      './deep/nested',
      './ui/view',
      './ui/special',
      './skin/light.scss',
      './private/hidden',
      './ui/_test/view',
    ];
    for (const condition of ['import', 'molstar-src', 'types', 'sass']) {
      const script = `const keys = ${JSON.stringify(keys)}; console.log(JSON.stringify(keys.map(key => { try { return import.meta.resolve('fixture/' + key.slice(2)); } catch (error) { return error.code; } })));`;
      const result = spawnSync(process.execPath, [`--conditions=${condition}`, '--input-type=module', '-e', script], {
        cwd: dir,
        encoding: 'utf8',
      });
      assert.equal(result.status, 0, result.stderr);
      const expected = keys.map((key) => {
        const entry = resolveExport(exports, key);
        if (entry === null) return 'ERR_PACKAGE_PATH_NOT_EXPORTED';
        const target = entry[condition] ?? entry.import ?? entry.default;
        return new URL(target, pathToFileURL(path.join(dir, 'node_modules/fixture/'))).href;
      });
      assert.deepEqual(JSON.parse(result.stdout), expected);
    }
  } finally {
    await rm(dir, { recursive: true, force: true });
  }
});

test('expansion rejects empty patterns and targets outside the package', () => {
  assert.throws(() => expandExports({ './*': { import: './lib/*.js' } }, ['src/a.ts']), /no matching files/);
  assert.throws(() => expandExports({ './*': '../*.js' }, ['src/a.ts']), /package-local/);
});

test('an unbuilt lib is read from its sources: a css pattern expands over the scss, and fails with no source', () => {
  const exports = { './*.css': './lib/*.css' };
  const sources = ['src/skin/light.scss', 'src/skin/_vars.scss', 'src/index.ts'];
  const files = [...sources, ...sourceOutputs(sources)];
  assert.deepEqual(Object.keys(expandExports(exports, files)), ['./skin/light.css']);
  assert.deepEqual(sourceOutputs(['src/index.ts', 'src/view.tsx', 'src/a.d.ts']), [
    'lib/index.js',
    'lib/index.d.ts',
    'lib/view.js',
    'lib/view.d.ts',
  ]);
  // a pattern no source makes still fails, as before
  assert.throws(
    () => expandExports(exports, ['src/index.ts', ...sourceOutputs(['src/index.ts'])]),
    /no matching files/,
  );
});

test('the export files: unbuilt reads sources; built misses a non-style output (fails) or a Sass output (passes)', () => {
  const src = ['src/a.ts', 'src/skin/light.scss'];
  const exports = { '.': { import: './lib/a.js' }, './*.css': './lib/*.css' };
  const keys = (files) => Object.keys(expandExports(exports, files));
  assert.deepEqual(keys(exportFiles(src, undefined)), ['.', './skin/light.css']);
  // built, the Sass output missing: read from its source
  assert.ok(exportFiles(src, ['lib/a.js', 'lib/a.d.ts']).includes('lib/skin/light.css'));
  // built, a script output missing: not made up
  const built = exportFiles(src, ['lib/skin/light.css']);
  assert.ok(!built.includes('lib/a.js'));
  assert.ok(exportFiles(src, ['lib/a.js'], true).includes('lib/a.d.ts'));
});

test('a .tsx under a ./* export to .ts sources is found, with the entry it needs; explicit, private and paired ones are not', () => {
  const exports = {
    './*': moduleEntry('*'),
    './ui': moduleEntry('ui', 'tsx'),
    './chunk': null,
    './_test/*': null,
  };
  const found = tsxBehindTsWildcard(exports, [
    'model.ts',
    'ui.tsx',
    'panel.tsx',
    'views/card.tsx',
    'chunk.tsx',
    '_test/view.test.tsx',
    'both.ts',
    'both.tsx',
  ]);
  assert.deepEqual(found, [
    { file: 'src/panel.tsx', key: './panel', entry: moduleEntry('panel', 'tsx') },
    { file: 'src/views/card.tsx', key: './views/card', entry: moduleEntry('views/card', 'tsx') },
  ]);
  assert.match(
    tsxExportMessage('@molstar/x', found[0]),
    /Add to its package\.json exports "\.\/panel": \{"molstar-src":"\.\/src\/panel\.tsx"/,
  );
  // A package whose wildcard reaches .tsx sources has nothing to say.
  assert.deepEqual(tsxBehindTsWildcard({ './*': moduleEntry('*', 'tsx') }, ['view.tsx']), []);
});

test('no public package in the workspace exports a .tsx through a ./* to .ts sources (pnpm check:workspace, without a build)', async () => {
  const { readFileSync, readdirSync, existsSync } = await import('node:fs');
  const root = path.resolve(import.meta.dirname, '../../..');
  const inventory = JSON.parse(readFileSync(path.join(root, 'scripts/workspace/inventory.json'), 'utf8'));
  const list = (dir, prefix = '', out = []) => {
    for (const ent of readdirSync(dir, { withFileTypes: true })) {
      if (ent.name === 'node_modules') continue;
      if (ent.isDirectory()) list(path.join(dir, ent.name), `${prefix}${ent.name}/`, out);
      else out.push(`${prefix}${ent.name}`);
    }
    return out;
  };
  const problems = [];
  // The public packages, as `check.mjs` checks them (a private one is not published).
  for (const pkg of inventory.packages.filter((p) => p.private !== true)) {
    const manifest = path.join(root, pkg.path, 'package.json');
    const src = path.join(root, pkg.path, 'src');
    if (!existsSync(manifest) || !existsSync(src)) continue;
    const { exports } = JSON.parse(readFileSync(manifest, 'utf8'));
    if (!exports || typeof exports !== 'object') continue;
    for (const found of tsxBehindTsWildcard(exports, list(src))) problems.push(tsxExportMessage(pkg.name, found));
  }
  assert.deepEqual(problems, []);
});

test('a pattern for the workspace alone may have no file in the package; any other may not', () => {
  const helpers = { '.': moduleEntry('index'), './testing/*': { 'molstar-src': './src/testing/*.ts' } };
  const files = ['src/index.ts', 'lib/index.js', 'lib/index.d.ts'];
  assert.throws(() => expandExports(helpers, files), /no matching files/);
  assert.deepEqual(Object.keys(expandExports(publishedExports(helpers, files), files)), ['.']);
  // packed after all: offered, and checked, as any other
  const packed = [...files, 'src/testing/axe.ts'];
  assert.deepEqual(Object.keys(expandExports(publishedExports(helpers, packed), packed)), ['.', './testing/axe']);
  // a pattern for users that lacks its files is still an error
  const broken = { './parts/*': moduleEntry('parts/*') };
  assert.throws(() => expandExports(publishedExports(broken, files), files), /no matching files/);
});
