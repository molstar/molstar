/**
 * Copyright (c) 2026-2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { globSync, readFileSync } from 'node:fs';
import { basename } from 'node:path';
import { defaultClientConditions, defaultServerConditions } from 'vite';
import { defineConfig } from 'vitest/config';
import { memoryBounds } from './scripts/test-memory/bounds.mjs';

const include = ['**/*.test.{ts,tsx,mjs}'];
// as `exclude`: these folders at any depth, these at the root
const skipDirs = new Set(['node_modules', 'lib', 'build']);
const skipRoots = new Set(['.pnpm-store', '.claude', '.git', 'smoke']);
const exclude = ['**/node_modules/**', '**/lib/**', '**/build/**', '.pnpm-store/**', '.claude/**', 'smoke/**'];

// The test lanes (AGENTS.md, Tests), by Vitest tag: a test is quick unless it carries `{ tags: ['medium'] }` or
// `{ tags: ['heavy'] }` (a `describe` tags its tests), or its file `// @module-tag medium`. `vitest run` is the quick
// lane, `--mode medium` and `--mode heavy` the others, `--mode pr` quick and medium (what a PR's checks run), `--mode
// all` every lane. Tags inherit: a heavy test inside a medium `describe` is heavy. `--mode webgpu` is the `pr` lanes of the
// files that can hold headless WebGPU tests (below), with Dawn required, `--mode webgpu-heavy` their heavy lane.
const Lanes = {
  quick: ['!medium', '!heavy'],
  medium: ['medium', '!heavy'],
  heavy: ['heavy'],
  pr: ['!heavy'],
  webgpu: ['!heavy'],
  'webgpu-heavy': ['heavy'],
  all: undefined,
} satisfies Record<string, string[] | undefined>;
type Lane = keyof typeof Lanes;

const getTags = (l: Lane) => [
  { name: 'medium', description: 'larger fixtures, the native GL suite, sweeps: `pnpm test:medium`, its own CI job' },
  {
    name: 'heavy',
    description: 'wall-clock and scaling bounds, full-size fuzz, CLIs, Chrome: `pnpm test:heavy`, nightly or on demand',
    // (a test's own time wins over it, its `describe`'s and the command line's do not) full size on a software renderer
    timeout: l === 'webgpu-heavy' ? 600_000 : 120_000,
  },
];

// Every test file, read once: its module tag, whether it names the medium tag, whether it mocks modules. A
// lane only imports the files that can hold its tests (a filtered-out file is still imported, and imports are about
// half the run): the quick lane skips the files tagged medium or heavy as a whole, the medium lane takes the files that
// name the tag in an array (`tags: ['medium']`: medium tags sit in the test's own file, never in a helper; a test file
// imported by another runs its medium tests in its own file only, as `points.test.ts` in `renderer.test.ts`). The heavy
// lane imports every file: helpers tag its tests (`itWithin`), and it runs nightly.
const Mocks = /\bvi\.(mock|doMock|unmock|resetModules)\(/;
// a DOM environment (jsdom, happy-dom): its files share workers apart from the Node files
// The door to Dawn (the `webgpu` module): `@molstar/engine-headless`'s test helpers, or the module loaded by name. Only
// a file that names one can hold a headless WebGPU test, so `--mode webgpu` (CI's WebGPU job, rendered on the CPU)
// imports those files alone: every other file runs the same with and without Dawn, and already in the other jobs.
const Dawn = /webgpu-(?:module|plugin)(?:\.js)?['"]|\b(?:import|resolve)\(\s*['"]webgpu['"]/;
const DomEnvironment = /^\s*(?:\/\/|\/?\*+)\s*@vitest-environment\s+(?:jsdom|happy-dom)\b/m;
const files = globSync(include, {
  exclude: (p: string) => skipDirs.has(basename(p)) || skipRoots.has(p.replaceAll('\\', '/')),
})
  .map((f) => f.replaceAll('\\', '/'))
  .sort()
  .map((path) => {
    const source = readFileSync(path, 'utf8');
    return {
      path,
      module: /^\s*(?:\/\/|\/?\*+)\s*@module-tag\s+(medium|heavy)\b/m.exec(source)?.[1],
      medium: /\[\s*['"]medium['"]/.test(source),
      mocks: Mocks.test(source),
      webgpu: Dawn.test(source),
      dom: DomEnvironment.test(source),
    };
  });

// Files share their worker's module registry (`isolate: false`): each file importing the libraries again was most of
// the run (Mol*'s quick files, M4, 2026-10-20: 672 CPU-s isolated, 423 shared). Two rules keep a file's result independent of the files before it in its worker:
// no `export *` inside an import cycle (`scripts/workspace/export-star-cycles.mjs`, in `pnpm lint`), and module state a
// file changes it restores (`vitest.setup.ts` restores spies, stubbed globals and environment variables and real timers
// after every file). A file that mocks or resets modules runs isolated, found by reading it; so do the files below,
// which need a registry of their own (shuffled runs find more: `vitest run --sequence.shuffle.files --maxWorkers=3`).
const Isolated = new Set([
  // counts the document's listeners from none: an element another file made with no root keeps them on
  'packages/ui/core/src/dom/_test/page-leftovers.test.tsx',
  // asserts which languages are registered: another file's import registers them too
  'packages/struct/query-language/src/_test/compile.test.ts',
  // compares every registered transformer with one composition's: another file's imports register theirs too
  'packages/struct/plugin/src/session/_test/kinds.test.ts',
  // lists every registered provider: another file's registrations are listed too
  'cli/state-docs/src/_test/state-docs.test.ts',
  // compare the registered programs with those the sweep names: an extension's tests register its own
  'tests/src/shader-variants/_test/webgl-shader-variants.test.ts',
  'tests/src/shader-variants/_test/webgpu-shader-variants.test.ts',
  // spies on `Vec3.orthogonalize` before `curve-segment.ts` loads and keeps it in a constant
  'packages/graphics/src/repr/structure/visual/util/polymer/_test/cartoon-geometry.test.ts',
]);
const isolated = (f: (typeof files)[number]) => f.mocks || Isolated.has(f.path);

// The heavy lane's tight wall-clock bounds run alone (principles README, {#heavy-lane-alone}): the lane runs two workers,
// and a bound of a few milliseconds met the other worker's burst. These files run in a project of their own after every
// other project, one file at a time and so one worker, with the machine to themselves; no bound is raised and no
// `tries` added. Only the heavy lane: the other lanes run these files' tests unbounded, with the rest.
const Alone = new Set([
  // the three that failed under the lane's own load and passed alone (Seq*'s TODO, M5): the 1,000,000-range lookup's
  // ratio, the pairs pyramid's longest slice, the field theme's 1.1x ratio
  'packages/seq/core/src/data/_test/intervals.test.ts',
  'packages/seq/core/src/data/_test/region-reads.test.ts',
  'packages/seq/core/src/render/_test/themes.test.ts',
  // every other file of Seq* with a bound of at most 50 ms, or a per-frame or per-hover bound under it (the
  // manifest's rule)
  'packages/seq/core/src/resolve/_test/molecules.test.ts',
  'packages/seq/core/src/resolve/_test/addressing.test.ts',
  'packages/seq/core/src/resolve/_test/resolve-time.test.ts',
  'packages/seq/core/src/resolve/_test/assemblies.test.ts',
  'packages/seq/core/src/runtimes/_test/bigwig.test.ts',
  'packages/seq/core/src/story/_test/story-time.test.ts',
  'packages/seq/core/src/render/_test/navigator-drag-time.test.ts',
  'packages/seq/core/src/render/_test/navigator-time.test.ts',
  'packages/seq/core/src/render/_test/small-layers-time.test.ts',
  'packages/seq/core/src/render/_test/genome-time.test.ts',
  'packages/seq/core/src/render/_test/molecules-time.test.ts',
  'packages/seq/core/src/render/_test/text-time.test.ts',
  'packages/seq/core/src/render/_test/bridge-time.test.ts',
  'packages/seq/core/src/render/_test/rings-time.test.ts',
  'packages/seq/core/src/render/_test/axis-perf.test.ts',
  'packages/seq/core/src/render/_test/rows-time.test.ts',
  'packages/seq/core/src/render/_test/region-time.test.ts',
  'packages/seq/core/src/render/_test/frame-time.test.ts',
  'packages/seq/core/src/render/_test/pairs-grids-time.test.ts',
  'packages/seq/core/src/lang/_test/patches.test.ts',
  'packages/seq/core/src/lang/_test/merge.test.ts',
  'packages/seq/core/src/view/_test/genome-blocks.test.ts',
  'packages/seq/core/src/structure/_test/hover-time.test.ts',
  'packages/seq/ext-rondo/src/_test/time.test.ts',
  'packages/seq/storybook/src/_stories/features/editing/_test/editing.test.ts',
  'packages/seq/storybook/src/_stories/features/selection/_test/selection.test.ts',
  'packages/seq/storybook/src/_stories/features/text/_test/text-viewer-time.test.ts',
  'packages/seq/storybook/src/_stories/examples/_test/bookmark-perf.test.ts',
  'packages/seq/storybook/src/_stories/examples/_test/globins-time.test.ts',
  'packages/seq/storybook/src/_stories/examples/_test/link-structure-time.test.ts',
  'packages/seq/storybook/src/_stories/examples/_test/complex-scale.test.ts',
  'packages/seq/storybook/src/_stories/examples/_test/zoom-out.test.ts',
  'packages/seq/examples/src/_test/chromosome.test.ts',
  'packages/seq/examples/src/_test/plasmid.test.ts',
  'packages/seq/examples/src/_test/trna-scale.test.ts',
]);
// `scripts/test-memory/run.mjs` measures the tests' memory: its recorder is the first setup file of every project (its
// `afterAll` then runs after `vitest.setup.ts`'s cleanup)
const recorder = process.env.MOLSTAR_MEMORY_LOG ? [`${import.meta.dirname}/scripts/test-memory/record.mjs`] : [];
// how long a wait waits by default (`vitest.waits.ts`): in every project
const isolatedSetupFiles = [...recorder, `${import.meta.dirname}/vitest.waits.ts`];
const setupFiles = [...isolatedSetupFiles, `${import.meta.dirname}/vitest.setup.ts`];
// `--exclude` on the command line (the particles' tests left out of a run): a project's own `exclude`
// replaces the root's, so the patterns given are read here and added to each project's
const cliExclude = process.argv.flatMap((a, i, all) =>
  a === '--exclude' && all[i + 1] && !all[i + 1].startsWith('--')
    ? [all[i + 1]]
    : a.startsWith('--exclude=')
      ? [a.slice('--exclude='.length)]
      : [],
);

// The run's memory (slice-8 MEMORY, `scripts/test-memory/run.mjs`; the numbers in the slice's `measurements/`). A
// worker keeps every module its files import (`isolate: false`): what it holds after a collection grows to 300–430 MB
// over a run and stays there (no file keeps more than its imports), but V8 collects lazily under its default heap limit
// (a quarter of the machine), so a worker's heap ran to 900 MB and its RSS to 1.7 GB, and nine workers with the main
// process to 7.3 GB: two runs at once swapped a 16 GB machine. So a worker's heap is bounded, which paces the collector
// (its share of that memory, 1 to 2 GB: a worker that reaches it dies, and the files left to it are not run, nor named;
// the one worker of a small machine loads every module, and needs the most), and a worker's RSS peaks at 0.9–1.3 GB;
// the workers are as many as the cores allow and as a share of the memory affords at that peak each (five on 16 GB: the
// quick lane's tree at 5.3 GB, two runs fit; Struct*'s files 26 s, 22 s at nine). `--maxWorkers` overrides it. No
// recycle: Vitest's (`vmMemoryLimit`) is the VM pools' only, and the workers do not creep (about 1 MB a file). The
// heavy lane keeps its two workers and V8's limit (its full-size fixtures); `--mode all`, which runs them, keeps V8's
// limit and the default workers (`scripts/test-memory/bounds.mjs`).

function lane(mode: string): Lane {
  if (mode === 'test') return 'quick';
  if (mode in Lanes) return mode as Lane;
  throw new Error(`Unknown test lane '${mode}': use one of ${Object.keys(Lanes).join(', ')} (vitest --mode <lane>).`);
}

function inLane(l: Lane, f: (typeof files)[number]) {
  if (l === 'quick') return !f.module;
  if (l === 'medium') return f.module === 'medium' || f.medium;
  if (l === 'pr') return f.module !== 'heavy';
  if (l === 'webgpu') return f.module !== 'heavy' && f.webgpu;
  // every one of them, as the heavy lane: helpers tag its tests
  if (l === 'webgpu-heavy') return f.webgpu;
  return true;
}

// One Vitest run for the whole workspace, ESM throughout. Workspace packages resolve to their sources through the
// `molstar-src` export condition (the same one the build and the type checker use), so a new package needs no mapping
// here. DOM tests opt in per file with `// @vitest-environment jsdom`.
export default defineConfig(({ mode }) => {
  const l = lane(mode);
  const selected = files.filter((f) => inLane(l, f));
  const project = (name: string, list: typeof selected, isolate: boolean, groupOrder = 0) => ({
    extends: true as const,
    test: {
      name,
      include: list.map((f) => f.path),
      exclude: [...new Set([...exclude, ...cliExclude])],
      isolate,
      setupFiles: isolate ? isolatedSetupFiles : setupFiles,
      sequence: { groupOrder },
      ...(groupOrder > 0 ? { fileParallelism: false } : {}),
    },
  });
  const alone = l === 'heavy' ? selected.filter((f) => Alone.has(f.path)) : [];
  const molstar = selected.filter((f) => !alone.includes(f));
  return {
    resolve: { conditions: ['molstar-src', ...defaultClientConditions] },
    ssr: { resolve: { conditions: ['molstar-src', ...defaultServerConditions] } },
    test: {
      // Preact (the adapter tests) ships ESM and CommonJS builds; inlined, all of it comes from one.
      server: { deps: { inline: ['preact'] } },
      // A hang's detector, not a speed bound (the lanes' times are budgets, the heavy lane's `itWithin` the bounds): sized
      // for a busy machine (CI's is slower than a laptop, so a wait is a generous budget). At load 85 a test composing the app with its lazy chunks, or a
      // file's first viewer and load (a cold start), passed 30 s, and each passed alone.
      testTimeout: 120_000,
      hookTimeout: 120_000,
      environmentOptions: { jsdom: { url: 'http://localhost/' } },
      tags: getTags(l),
      tagsFilter: Lanes[l],
      // a filtered run of the medium or heavy lane may hold none of their tests; the quick lane always has some
      passWithNoTests: l === 'medium' || l === 'heavy',
      // The heavy lane's wall-clock bounds compete for the CPU with the files beside them: on the default pool (one
      // worker a core) a full run passed 1 of 3, one file at a time 3 of 6 (30 s), two workers 5 of 6 (18-20 s).
      ...(l === 'heavy' || l === 'webgpu-heavy' ? { maxWorkers: 2 } : {}),
      // quick, medium, pr and webgpu bounded by memory as well as cores (above)
      ...memoryBounds(l === 'webgpu-heavy' ? 'heavy' : l),
      // `--mode webgpu` (and `webgpu-heavy`) is for the WebGPU tests: without Dawn or an adapter they fail instead of
      // skipping (`webgpu-module.ts`)
      ...(l === 'webgpu' || l === 'webgpu-heavy' ? { env: { MOLSTAR_REQUIRE_WEBGPU: '1' } } : {}),
      // The shared files in two projects by environment, Node and jsdom: Vitest keeps a worker (and its module registry
      // and environment) for the next file only if that file's environment is the same, so a project of mixed files
      // ordered by duration threw the worker away at each switch and imported the libraries again in a new one.
      projects: [
        project(
          'unit',
          molstar.filter((f) => !isolated(f) && !f.dom),
          false,
        ),
        ...[
          project(
            'unit-dom',
            molstar.filter((f) => !isolated(f) && f.dom),
            false,
          ),
          project('unit-isolated', molstar.filter(isolated), true),
          // after the other projects (`groupOrder` 0), one file at a time
          project('heavy-alone', alone, true, 1),
        ].filter((p) => p.test.include.length > 0),
      ],
    },
  };
});
