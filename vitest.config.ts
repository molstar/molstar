/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { globSync, readFileSync } from 'node:fs';
import { basename } from 'node:path';
import { defaultClientConditions, defaultServerConditions } from 'vite';
import { defineConfig } from 'vitest/config';

const include = ['**/*.test.{ts,tsx,mjs}'];
// as `exclude`: these folders at any depth, these at the root
const skipDirs = new Set(['node_modules', 'lib', 'build']);
const skipRoots = new Set(['.pnpm-store', '.claude', '.git', 'smoke']);
const exclude = ['**/node_modules/**', '**/lib/**', '**/build/**', '.pnpm-store/**', '.claude/**', 'smoke/**'];

// The test lanes (AGENTS.md, Tests), by Vitest tag: a test is quick unless it carries `{ tags: ['medium'] }` or
// `{ tags: ['heavy'] }` (a `describe` tags its tests), or its file `// @module-tag medium`. `vitest run` is the quick
// lane, `--mode medium` and `--mode heavy` the others, `--mode pr` quick and medium (what a PR's checks run), `--mode
// all` every lane. Tags inherit: a heavy test inside a medium `describe` is heavy.
const Lanes = {
  quick: ['!medium', '!heavy'],
  medium: ['medium', '!heavy'],
  heavy: ['heavy'],
  pr: ['!heavy'],
  all: undefined,
} satisfies Record<string, string[] | undefined>;
type Lane = keyof typeof Lanes;

const tags = [
  { name: 'medium', description: 'larger fixtures, the native GL suite, sweeps: `pnpm test:medium`, its own CI job' },
  {
    name: 'heavy',
    description: 'wall-clock and scaling bounds, full-size fuzz, CLIs, Chrome: `pnpm test:heavy`, nightly or on demand',
    timeout: 120_000,
  },
];

// Every test file, read once: its module tag, whether it names the medium tag, whether it mocks modules. A
// lane only imports the files that can hold its tests (a filtered-out file is still imported, and imports are about
// half the run): the quick lane skips the files tagged medium or heavy as a whole, the medium lane takes the files that
// name the tag in an array (`tags: ['medium']`: medium tags sit in the test's own file, never in a helper; a test file
// imported by another runs its medium tests in its own file only, as `points.test.ts` in `renderer.test.ts`). The heavy
// lane imports every file: helpers tag its tests (`itWithin`, Seq*'s smoke stories), and it runs nightly.
const Mocks = /\bvi\.(mock|doMock|unmock|resetModules)\(/;
// a DOM environment (jsdom, happy-dom): its files share workers apart from the Node files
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
      dom: DomEnvironment.test(source),
    };
  });

// Files share their worker's module registry (`isolate: false`): each file importing the libraries again was most of
// the run (Mol*'s quick files, M4, 2026-10-20: 672 CPU-s isolated, 423 shared; Seq* found the same,
// packages/sequences/AGENTS.md). Two rules keep a file's result independent of the files before it in its worker:
// no `export *` inside an import cycle (`scripts/workspace/export-star-cycles.mjs`, in `pnpm lint`), and module state a
// file changes it restores (`vitest.setup.ts` restores spies, stubbed globals and environment variables and real timers
// after every file). A file that mocks or resets modules runs isolated, found by reading it; so do the files below,
// which need a registry of their own (shuffled runs find more: `vitest run --sequence.shuffle.files --maxWorkers=3`).
const Isolated = new Set([
  // fake frame timers must not inherit a pending tick from another file's discarded clock
  'packages/prism/ui/src/views/canvas/_test/hover-label-frames.test.tsx',
  // asserts which languages are registered: another file's import registers them too
  'packages/query-language/src/_test/compile.test.ts',
  // lists every registered provider: another file's registrations are listed too
  'cli/state-docs/src/_test/state-docs.test.ts',
  // spies on `Vec3.orthogonalize` before `curve-segment.ts` loads and keeps it in a constant
  'packages/graphics/src/repr/structure/visual/util/polymer/_test/cartoon-geometry.test.ts',
  // registers a stand-in encoder in Mediabunny's registry, which has no unregister
  'packages/ai/src/narration/_test/mediabunny-containers.test.ts',
  // asserts a viewer reads only its spec's languages: other files register languages page-wide (the seed of every
  // viewer), which has no unregister
  'packages/prism/viewer/src/api/_test/language-param.test.ts',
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
const setupFiles = [`${import.meta.dirname}/vitest.setup.ts`];
// `--exclude` on the command line (the particles' and Prism's tests left out of a run): a project's own `exclude`
// replaces the root's, so the patterns given are read here and added to each project's
const cliExclude = process.argv.flatMap((a, i, all) =>
  a === '--exclude' && all[i + 1] && !all[i + 1].startsWith('--')
    ? [all[i + 1]]
    : a.startsWith('--exclude=')
      ? [a.slice('--exclude='.length)]
      : [],
);

// Seq* (`packages/sequences`, its AGENTS.md, Tests) runs here in two projects of its own, under the same rules. Never
// matched: the browser folders, the heap guards (`*.heap.ts`, not `*.test.*`) and the benches; its opt-in tiers
// (`test:perf`, `test:browser`, `test:heap`, `bench`) are the packages' own scripts (`sequences/vitest.shared.ts`, the shared
// `test-harness/src/vitest.ts`).
const seq = 'packages/sequences/';
const seqBrowser = /^packages\/sequences\/[^/]+\/(_test\/(.*\/)?(canvas|dom|react)\/|bench\/)/;

function lane(mode: string): Lane {
  if (mode === 'test') return 'quick';
  if (mode in Lanes) return mode as Lane;
  throw new Error(`Unknown test lane '${mode}': use one of ${Object.keys(Lanes).join(', ')} (vitest --mode <lane>).`);
}

function inLane(l: Lane, f: (typeof files)[number]) {
  if (l === 'quick') return !f.module;
  if (l === 'medium') return f.module === 'medium' || f.medium;
  if (l === 'pr') return f.module !== 'heavy';
  return true;
}

// One Vitest run for the whole workspace, ESM throughout. Workspace packages resolve to their sources through the
// `molstar-src` export condition (the same one the build and the type checker use), so a new package needs no mapping
// here. DOM tests opt in per file with `// @vitest-environment jsdom`.
export default defineConfig(({ mode }) => {
  const l = lane(mode);
  const selected = files.filter((f) => inLane(l, f) && !seqBrowser.test(f.path));
  const project = (name: string, list: typeof selected, isolate: boolean, groupOrder = 0) => ({
    extends: true as const,
    test: {
      name,
      include: list.map((f) => f.path),
      exclude: [...new Set([...exclude, ...cliExclude])],
      isolate,
      ...(isolate ? {} : { setupFiles }),
      sequence: { groupOrder },
      ...(groupOrder > 0 ? { fileParallelism: false } : {}),
    },
  });
  const alone = l === 'heavy' ? selected.filter((f) => Alone.has(f.path)) : [];
  const molstar = selected.filter((f) => !f.path.startsWith(seq) && !alone.includes(f));
  const seqFiles = selected.filter((f) => f.path.startsWith(seq) && !alone.includes(f));
  return {
    resolve: { conditions: ['molstar-src', ...defaultClientConditions] },
    ssr: { resolve: { conditions: ['molstar-src', ...defaultServerConditions] } },
    test: {
      // Preact (the adapter tests) ships ESM and CommonJS builds; inlined, all of it comes from one.
      server: { deps: { inline: ['preact'] } },
      // A hang's detector, not a speed bound (the lanes' times are budgets, the heavy lane's `itWithin` the bounds): sized
      // for a busy machine (testing rules §ci-enforces). At load 85 a test composing the app with its lazy chunks, or a
      // file's first viewer and load (a cold start), passed 30 s, and each passed alone.
      testTimeout: 120_000,
      hookTimeout: 120_000,
      environmentOptions: { jsdom: { url: 'http://localhost/' } },
      tags,
      tagsFilter: Lanes[l],
      // a filtered run of the medium or heavy lane may hold none of their tests; the quick lane always has some
      passWithNoTests: l === 'medium' || l === 'heavy',
      // The heavy lane's wall-clock bounds compete for the CPU with the files beside them: on the default pool (one
      // worker a core) a full run passed 1 of 3, one file at a time 3 of 6 (30 s), two workers 5 of 6 (18-20 s).
      ...(l === 'heavy' ? { maxWorkers: 2 } : {}),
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
          project(
            'sequences',
            seqFiles.filter((f) => !isolated(f) && !f.dom),
            false,
          ),
          project(
            'sequences-dom',
            seqFiles.filter((f) => !isolated(f) && f.dom),
            false,
          ),
          project('sequences-isolated', seqFiles.filter(isolated), true),
          // after the other projects (`groupOrder` 0), one file at a time
          project('heavy-alone', alone, true, 1),
        ].filter((p) => p.test.include.length > 0),
      ],
    },
  };
});
