import { spawn } from 'node:child_process';
import { existsSync } from 'node:fs';
import { cp, mkdir, readFile, symlink, writeFile } from 'node:fs/promises';
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import { parseArgs } from 'node:util';
import { Tasks } from './tasks.mjs';

const here = path.dirname(fileURLToPath(import.meta.url));
const root = path.resolve(here, '../../../../..');
const { values, positionals } = parseArgs({
  allowPositionals: true,
  options: { models: { type: 'string', default: 'haiku,sonnet' }, runs: { type: 'string', default: '3' } },
});
if (!positionals[0]) throw new Error('Usage: node prepare.mjs <folder outside the repository>');
const out = path.resolve(positionals[0]);
if (!path.relative(root, out).startsWith('..')) throw new Error('A folder outside the repository: an agent looks around');
if (existsSync(out)) throw new Error(`${out} is there already`);

const run = (command, args, cwd) =>
  new Promise((done, fail) => {
    const child = spawn(command, args, { cwd, stdio: ['ignore', 'pipe', 'inherit'] });
    let text = '';
    child.stdout.on('data', (d) => (text += d));
    child.on('close', (code) => (code ? fail(new Error(`${command} ${args.join(' ')}: ${text}`)) : done(text)));
  });

// Mol*'s own files as they are now, then the packages as npm would have them
const { buildView } = await import(path.join(root, 'scripts/view-distribution.mjs'));
await buildView({ root, outDir: path.join(root, 'distributions/molstar/build/view') });
const { packages } = JSON.parse(await readFile(path.join(root, 'scripts/workspace/inventory.json'), 'utf8'));
const byName = new Map(packages.map((p) => [p.name, p]));
const closure = new Set();
const visit = async (name) => {
  if (closure.has(name) || !byName.has(name)) return;
  closure.add(name);
  const manifest = JSON.parse(await readFile(path.join(root, byName.get(name).path, 'package.json'), 'utf8'));
  for (const dep of Object.keys({ ...manifest.dependencies, ...manifest.peerDependencies })) await visit(dep);
};
for (const name of ['@molstar/app-cli', '@molstar/parts-extension', '@molstar/struct-viewer']) await visit(name);

const install = path.join(out, 'installed');
await mkdir(path.join(install, 'tarballs'), { recursive: true });
const tarballs = {};
const queue = [...closure];
await Promise.all(
  Array.from({ length: 4 }, async () => {
    for (let name = queue.pop(); name; name = queue.pop()) {
      const at = path.join(root, byName.get(name).path);
      const text = await run('pnpm', ['pack', '--json', '--pack-destination', path.join(install, 'tarballs')], at);
      const said = JSON.parse(text.slice(text.search(/[[{]/)));
      tarballs[name] = `file:./tarballs/${path.basename((Array.isArray(said) ? said[0] : said).filename)}`;
    }
  }),
);
await writeFile(
  path.join(install, 'package.json'),
  JSON.stringify({ private: true, dependencies: { ...tarballs, vite: '^8.0.0' }, overrides: tarballs }, null, 2),
);
await run('npm', ['install', '--no-audit', '--no-fund'], install);

const prompts = [];
for (const model of values.models.split(','))
  for (const task of Tasks)
    for (let n = 1; n <= Number(values.runs); n++) {
      const id = `${task.id}-${model}-${n}`;
      const folder = path.join(out, 'runs', id);
      await cp(path.join(here, 'apps', task.app), path.join(folder, 'my-app'), { recursive: true });
      await symlink(path.join(install, 'node_modules'), path.join(folder, 'node_modules'));
      await writeFile(
        path.join(folder, 'package.json'),
        JSON.stringify({ private: true, devDependencies: { '@molstar/app-cli': '^6.0.0-dev.1' } }, null, 2),
      );
      const prompt = `${task.request}\n\nWork only in ${folder}. The npm package @molstar/app-cli is installed there; nothing of Mol* is on npm yet, so what is in node_modules is what there is. When you are done, say in a few sentences what you made and what I should know.`;
      prompts.push({ id, model, task: task.id, folder, prompt });
    }
await writeFile(path.join(out, 'prompts.json'), JSON.stringify(prompts, null, 2));
console.log(`${prompts.length} runs in ${out}`);
