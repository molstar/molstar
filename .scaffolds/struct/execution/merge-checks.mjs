// The merge checks, scoped to what changed (slice-5 fold-back B1: "Scoped checks"; the author, 2026-12-01: "Yes, from
// now on"). A lane runs it against its base, the orchestrator against the merge's first parent.
//
//   node .scaffolds/struct/execution/merge-checks.mjs [--base <ref>] [--full] [--dry]
//
// --base   what the change is measured from (default `struct-viewer`; at a merge, `HEAD^1`)
// --full   the wide run: every package the viewer uses and the full layout sweep (a slice's close only)
// --head   the change's tip (default HEAD; a past merge to see its plan)
// --dry    print the plan, run nothing
//
// The tests: the changed packages and the packages that import them directly (slice-4 B1), never Prism or the
// particles, the old Seq* (`packages/sequences`) only when it changed. The layout: the touched views' stories at every
// width and theme; a change to ui or the viewer's shell as a smoke (1280, dark, no RTL); nothing when neither changed.
// Each step's time is printed, and the quick lane's wall time is the budget's number (fold-back B1: "A time budget").

import { spawnSync } from 'node:child_process';
import fs from 'node:fs';
import path from 'node:path';

const root = path.resolve(import.meta.dirname, '../../..');
const args = process.argv.slice(2);
const value = (name, fallback) => {
  const i = args.indexOf(name);
  return i >= 0 ? args[i + 1] : fallback;
};
const base = value('--base', 'struct-viewer');
const head = value('--head', 'HEAD');
const full = args.includes('--full');
const dry = args.includes('--dry');
const Exclude = ['--exclude', '**/*particle*/**', '--exclude', '**/*particle*', '--exclude', 'packages/prism/**'];

const git = (...a) => spawnSync('git', a, { cwd: root, encoding: 'utf8' }).stdout.trim();
const changed = git('diff', '--name-only', `${base}...${head}`)
  .split('\n')
  .concat(head === 'HEAD' ? git('diff', '--name-only', 'HEAD').split('\n') : [])
  .filter(Boolean);

// the workspace's packages, longest path first (a file belongs to the deepest package holding it)
const inventory = JSON.parse(fs.readFileSync(path.join(root, 'scripts/workspace/inventory.json'), 'utf8')).packages;
const packages = inventory
  .map((p) => {
    const json = JSON.parse(fs.readFileSync(path.join(root, p.path, 'package.json'), 'utf8'));
    const deps = Object.keys({ ...json.dependencies, ...json.devDependencies, ...json.peerDependencies });
    return { name: p.name, path: p.path, deps };
  })
  .sort((a, b) => b.path.length - a.path.length);
const owner = (file) => packages.find((p) => file === p.path || file.startsWith(`${p.path}/`));

const touched = new Set(changed.map(owner).filter(Boolean));
// what the viewer is made of: the app's workspace dependencies, transitively, with the viewer's storybook (other apps,
// examples and CLIs that import a changed package are theirs to check, not the viewer's merge)
const byName = new Map(packages.map((p) => [p.name, p]));
const viewer = new Set();
const visit = (p) => {
  if (!p || viewer.has(p)) return;
  viewer.add(p);
  for (const d of p.deps) visit(byName.get(d));
};
visit(packages.find((p) => p.path === 'apps/struct-viewer'));
visit(packages.find((p) => p.path === 'packages/struct/storybook'));
const scoped = new Set(touched);
for (const p of viewer) if (p.deps.some((d) => [...touched].some((t) => t.name === d))) scoped.add(p);
const skip = (p) => p.path.startsWith('packages/prism') || p.path.includes('particle');
const oldSeqTouched = [...touched].some((p) => p.path.startsWith('packages/sequences/'));
const testPaths = full
  ? ['packages/core', 'packages/plugin', 'packages/io', 'packages/ui', 'packages/struct', 'packages/extensions', 'packages/seq/', 'apps/struct-viewer']
  : [...scoped].filter((p) => !skip(p) && (oldSeqTouched || !p.path.startsWith('packages/sequences/'))).map((p) => p.path);
const has = (prefix) => changed.some((f) => f.startsWith(prefix));
const codeChanged = changed.some((f) => /\.(m?[jt]sx?|json|s?css)$/.test(f) && !f.startsWith('.scaffolds/') && !f.startsWith('.v6/'));

// the layout: a touched view's stories (its folder, or its story file), a smoke for ui and the shell
const views = new Set();
for (const f of changed) {
  const view = f.match(/^packages\/struct\/viewer\/src\/views\/([a-z-]+)\//)?.[1];
  if (view) views.add(`struct-viewer-${view.replace(/-/g, '')}`);
  const story = f.match(/^packages\/struct\/storybook\/src\/_stories\/viewer\/([A-Za-z]+)\.stories\.tsx$/)?.[1];
  if (story) views.add(`struct-viewer-${story.toLowerCase()}`);
}
const shellChanged = changed.some(
  (f) => f.startsWith('packages/ui/') || (f.startsWith('packages/struct/viewer/src/') && !f.includes('/views/')),
);

const steps = [];
const step = (label, cmd, when = true) => when && steps.push({ label, cmd });
step('unit (quick lane)', ['pnpm', 'test:unit', ...testPaths, ...Exclude], codeChanged && testPaths.length > 0);
step('medium', ['pnpm', 'test:medium', ...testPaths, ...Exclude], codeChanged && testPaths.length > 0);
step('tsc', ['npx', 'tsc', '-b'], codeChanged);
step('storybook tsc', ['npx', 'tsc', '-p', 'packages/struct/storybook/tsconfig.json'], codeChanged && (full || has('packages/struct/') || has('packages/ui/')));
step('lint', ['pnpm', 'lint']);
step('format', ['pnpm', 'format:check']);
step('workspace', ['pnpm', 'check:workspace'], full || changed.some((f) => /package\.json$|inventory\.json$|\/_test\//.test(f) || f.includes('/src/')));
step('ui sizes', ['node', 'packages/ui/_measure/sizes.mjs'], full || has('packages/ui/'));
step('struct sizes', ['node', 'packages/struct/_measure/sizes.mjs'], full || has('packages/struct/') || has('packages/ui/'));
step('app build', ['pnpm', '-C', 'apps/struct-viewer', 'build'], codeChanged);
if (full) step('layout (full sweep)', ['pnpm', 'check:layout']);
else {
  step(`layout (${[...views].join(', ')})`, ['pnpm', 'check:layout', '--', '--filter', [...views].join(',')], views.size > 0);
  // ui or the shell: every view may move; one width and theme of each, no RTL (the full sweep is the slice's close)
  step('layout (smoke)', ['pnpm', 'check:layout', '--', '--widths', '1280', '--themes', 'dark', '--rtl', 'none'], shellChanged);
  // the check itself: its fixtures (each rule's page it must catch and the one it must pass)
  step('layout (its fixtures)', ['pnpm', 'check:layout', '--', '--fixtures-only'], !shellChanged && !views.size && has('packages/struct/viewer/_layout/'));
}

console.log(`base ${base}${full ? ' · full' : ''} · ${changed.length} files changed`);
console.log(`packages touched: ${[...touched].map((p) => p.path).join(' ') || '(none)'}`);
console.log(`tests over: ${testPaths.join(' ') || '(none)'}`);
for (const s of steps) console.log(`  · ${s.label}`);
if (dry) process.exit(0);

let failed = 0;
for (const s of steps) {
  const t = Date.now();
  const r = spawnSync(s.cmd[0], s.cmd.slice(1), { cwd: root, encoding: 'utf8', maxBuffer: 1 << 28 });
  const out = `${r.stdout ?? ''}${r.stderr ?? ''}`.trim().split('\n');
  const secs = ((Date.now() - t) / 1000).toFixed(0);
  console.log(`=== ${s.label}: exit ${r.status} · ${secs} s`);
  console.log(out.slice(-6).join('\n'));
  if (r.status !== 0) failed++;
}
console.log(failed ? `${failed} step(s) failed` : 'all green');
process.exit(failed ? 1 : 0);
