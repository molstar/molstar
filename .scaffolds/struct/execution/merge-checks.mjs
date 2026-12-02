// The merge checks, scoped to what changed (slice-5 fold-back B1: "Scoped checks"; the author, 2026-12-01: "Yes, from
// now on"). A lane runs it against its base, the orchestrator against the merge's first parent.
//
//   node .scaffolds/struct/execution/merge-checks.mjs [--base <ref>] [--full] [--dry]
//
// --base   what the change is measured from (default `struct-viewer`; at a merge, `HEAD^1`)
// --full   the wide run: every package the viewer uses (a slice's close only)
// --head   the change's tip (default HEAD; a past merge to see its plan)
// --dry    print the plan, run nothing
//
// The tests: the changed packages and the packages that import them directly (slice-4 B1), never Prism or the
// particles (Prism and the old Seq* removed, slice-7). No layout check (removed, slice-6: new UI is
// reviewed by the look as it is added).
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
const Exclude = ['--exclude', '**/*particle*/**', '--exclude', '**/*particle*'];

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
    return { name: p.name, path: p.path, deps, pinnedBy: p.pinnedBy ?? [] };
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
// a touched package's `pinnedBy` (inventory.json) joins the scope: the stories that pin its output (card digests, hover
// contracts) are not among the viewer's dependents (slice-6: FIX-1's track height moved a digest the scoped run missed)
for (const t of touched) for (const n of t.pinnedBy) if (byName.has(n)) scoped.add(byName.get(n));
const skip = (p) => p.path.includes('particle');
const testPaths = full
  ? ['packages/core', 'packages/plugin', 'packages/io', 'packages/ui', 'packages/struct', 'packages/extensions', 'packages/seq/', 'apps/struct-viewer']
  : [...scoped].filter((p) => !skip(p)).map((p) => p.path);
const has = (prefix) => changed.some((f) => f.startsWith(prefix));
const codeChanged = changed.some((f) => /\.(m?[jt]sx?|json|s?css|html)$/.test(f) && !f.startsWith('.scaffolds/') && !f.startsWith('.v6/'));


const steps = [];
const step = (label, cmd, when = true) => when && steps.push({ label, cmd });
// the quick lane through the memory script (slice-8 MEMORY): its guard fails when a worker keeps more than `MaxHeapMB`
// after a file (what the workers kept at most: 433 MB, the whole lane at five workers, 2026-12-02)
const MaxHeapMB = 640;
step(
  'unit (quick lane)',
  ['node', 'scripts/test-memory/run.mjs', '--top', '5', '--max-heap', String(MaxHeapMB), '--', ...testPaths, ...Exclude],
  codeChanged && testPaths.length > 0,
);
step('medium', ['pnpm', 'test:medium', ...testPaths, ...Exclude], codeChanged && testPaths.length > 0);
step('tsc', ['npx', 'tsc', '-b'], codeChanged);
step('storybook tsc', ['npx', 'tsc', '-p', 'packages/struct/storybook/tsconfig.json'], codeChanged && (full || has('packages/struct/') || has('packages/ui/')));
step('ui storybook tsc', ['pnpm', '-C', 'packages/ui', 'run', 'typecheck:storybook'], codeChanged && (full || has('packages/ui/')));
step('lint', ['pnpm', 'lint']);
step('format', ['pnpm', 'format:check']);
step('workspace', ['pnpm', 'check:workspace'], full || changed.some((f) => /package\.json$|inventory\.json$|\/_test\//.test(f) || f.includes('/src/')));
step('ui sizes', ['node', 'packages/ui/_measure/sizes.mjs'], full || has('packages/ui/'));
step('struct sizes', ['node', 'packages/struct/_measure/sizes.mjs'], full || has('packages/struct/') || has('packages/ui/'));
step('app build', ['pnpm', '-C', 'apps/struct-viewer', 'build'], codeChanged);

console.log(`base ${base}${full ? ' · full' : ''} · ${changed.length} files changed`);
console.log(`packages touched: ${[...touched].map((p) => p.path).join(' ') || '(none)'}`);
console.log(`tests over: ${testPaths.join(' ') || '(none)'}`);
for (const s of steps) console.log(`  · ${s.label}`);
if (dry) process.exit(0);

let failed = 0;
for (const s of steps) {
  const t = Date.now();
  const r = spawnSync(s.cmd[0], s.cmd.slice(1), { cwd: root, encoding: 'utf8', maxBuffer: 1 << 28 });
  // the quick lane's script ends its stdout on the memory and Vitest's summary (its failed files, Test Files, Tests);
  // Vitest's stderr, appended, would push them out of the tail
  const unit = s.label.startsWith('unit');
  const out = (unit ? (r.stdout ?? '') : `${r.stdout ?? ''}${r.stderr ?? ''}`).trim().split('\n');
  const secs = ((Date.now() - t) / 1000).toFixed(0);
  console.log(`=== ${s.label}: exit ${r.status} · ${secs} s`);
  // the quick lane's wall time against the budget (slice-6, TESTS): a breach is a line, not a failure; the merge decides
  if (s.label.startsWith('unit')) {
    const budget = 40; // the author, 2026-12-01: "Accept 40 s for now" (TESTS-2 reached 37–41 s; 30 needs cheaper fixtures)
    console.log(`quick lane wall ${secs} s of a ${budget} s budget${Number(secs) > budget ? ' · OVER BUDGET' : ''}`);
  }
  console.log(out.slice(unit ? -10 : -6).join('\n'));
  if (r.status !== 0) failed++;
}
console.log(failed ? `${failed} step(s) failed` : 'all green');
process.exit(failed ? 1 : 0);
