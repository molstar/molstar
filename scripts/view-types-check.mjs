/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What holds the types beside `molstar`'s files to be true (`view-types.mjs`): they compile alone, have the names the
// files have, agree with the packages' own where they were cut short, and catch a slip in the README's pages as it says.

import { spawnSync } from 'node:child_process';
import fs from 'node:fs/promises';
import path from 'node:path';

/** What TypeScript says of `tsconfig` in `dir`; nothing: ''. */
function tsc(root, dir, tsconfig) {
  const bin = path.join(root, 'node_modules/typescript/lib/tsc.js');
  const { stdout, stderr, status } = spawnSync(process.execPath, [bin, '-p', path.join(dir, tsconfig)], {
    cwd: dir,
    encoding: 'utf8',
  });
  if (status && !stdout) throw new Error(`molstar's types: tsc did not run: ${stderr}`);
  return stdout.trim();
}

/** Of the cut types, that what the packages really have is one. (The parts are not here: a mark of theirs is unique.) */
const Agreement = (lib) => `
import type { StructPlugin, StructFeature } from '@molstar/struct-plugin';
import type { SceneSpec } from '@molstar/struct-plugin/mvs';
import type { ComponentExpressionT } from '@molstar/mvs-builder/tree/mvs/param-types';
import * as real from '${lib}/index.js';
import * as page from './molstar-view.js';
import * as seq from './molstar-seq.js';

type PagePlugin = NonNullable<Awaited<page.View['plugin']>>;
export const plugin: PagePlugin = {} as StructPlugin;
export const feature: typeof page.Sequence = {} as StructFeature;
// (without its "is": what that tells has a mark of its own too)
export const spec: Omit<typeof page.MolViewSpec, 'is'> = {} as typeof real.MolViewSpec;
export const features: typeof page.features = real.features;
export const panels: typeof page.panels = real.panels;
export const letters: ReturnType<typeof seq.mountSequence> = {} as ReturnType<typeof real.mountSequence>;
// the values of a MolViewSpec node, both ways: they are said again here
type Chosen = Exclude<Parameters<ReturnType<ReturnType<ReturnType<ReturnType<typeof page.createMVSBuilder>['download']>['parse']>['modelStructure']>['component']>[0], undefined>['selector'];
type ChosenReally = Exclude<Parameters<ReturnType<ReturnType<ReturnType<ReturnType<typeof real.createMVSBuilder>['download']>['parse']>['modelStructure']>['component']>[0], undefined>['selector'];
export const there: Chosen = {} as ChosenReally;
export const back: ChosenReally = {} as Chosen;
export const isAny: 0 extends 1 & Chosen ? never : true = true;
export const fields: Chosen = {} as ComponentExpressionT;
// a field that may be left out and is no longer there would pass all of these: by their names
type Keys<T> = T extends unknown ? keyof T : never;
type Given<F extends (...args: any) => any, N extends number> = Keys<NonNullable<Parameters<F>[N]>>;
type Run<P extends { commands: { run: (...args: any) => any } }> = P['commands']['run'];
export const settled: Given<StructPlugin['settle'], 0> = {} as Given<PagePlugin['settle'], 0>;
export const options: Given<Run<StructPlugin>, 2> = {} as Given<Run<PagePlugin>, 2>;
export const result: Keys<Awaited<ReturnType<Run<StructPlugin>>>> = {} as Keys<Awaited<ReturnType<Run<PagePlugin>>>>;
type Ui<T extends (...args: any) => any> = Awaited<ReturnType<T>>['createStructUi'];
type RealUi = Ui<typeof real.panels>;
type PageUi = Ui<typeof page.panels>;
export const themed: Given<RealUi, 1> = {} as Given<PageUi, 1>;
export const control: Given<ReturnType<RealUi>['control'], 2> = {} as Given<ReturnType<PageUi>['control'], 2>;
`;

/** Lines of a page that are right, and a slip in some: a right one refused is worse than a slip let through. */
const Lines = `
import {
  createMount, definePart, features, focus, label, mount, MolScriptBuilder as MS, Parts, rotate, show, structure, superpose,
  transform, translate,
} from './molstar-view.js';

// a value a part of one's own takes, and none
const box = definePart({ name: 'box', make: async ({ run }, radius) => { await run('focus.set', { target: 'ligand', radius }); } });
const plain = definePart({ name: 'plain', make: async ({ run }) => { await run('camera.reset'); } });
structure('1cbs', box(4), plain());
structure('1cbr', superpose((r) => label(r.text, 'polymer')));
structure('1cbr', superpose('1cbs', (r) => label(r.text, 'polymer')));

// held in a const first
const by = [40, 0, 0];
const axis = [0, 0, 1];
structure('1cbs', translate(by), rotate(axis, 90), transform({ translation: by }), focus('ligand', { radius: 0, from: axis }));
/** @type {import('./molstar-view.js').ShowOptions} */
const thin = { size_factor: 0.5 };
show('sticks', 'ligand', thin);
const options = /** @type {const} */ ({ entry: '1cbs', type: 'model' });
structure(options, show('ball-and-stick', 'ligand'));

// what mount gives, by its name
/** @type {import('./molstar-view.js').View} */
let view = mount('app', structure('1cbs'));
view.update(structure('4hhb'));

const { DefaultStructPluginSpec, Tools } = await features();
createMount([Parts], { features: DefaultStructPluginSpec().features });
createMount([Parts], { features: [Tools] });

// a target is a text or a place
const plugin = await view.plugin;
view.on('click', (e) => e.at && plugin.commands.run('focus.set', { target: e.at }));
plugin.commands.run('representation.color', { target: { around: 'ligand', radius: 5 }, color: 'red' });
plugin.commands.run('selection.set', { target: [MS.struct.generator.atomGroups(), 'ligand'] });

structure({ data: 'ATOM …', format: 'pdb' });
structure({ data: new Blob([]) });
// @ts-expect-error a text says no format
structure({ data: 'ATOM …' });
// @ts-expect-error a structure is in no other
structure('1cbs', structure('1cbr'));
`;

const blocks = (text, language) =>
  [...text.matchAll(new RegExp(`\`\`\`${language}\\n([^]*?)\`\`\``, 'g'))].map((m) => m[1]);

/** The README's pages and its `tsconfig`, as somebody would copy them: each with a slip that has to be caught. */
function pagesOf(readme) {
  const html = blocks(readme, 'html');
  const script = (test) =>
    html.map((h) => /<script(?: type="module")?>([^]*?)<\/script>/.exec(h)?.[1]).find((s) => s && test(s));
  const module = script((s) => s.includes('molstar-view.js'));
  const global = script((s) => s.includes('molstar.mount('));
  const config = blocks(readme, 'json').find((c) => c.includes('"paths"'));
  if (!module || !global || !config) throw new Error("molstar's README has no page, or no tsconfig, to check");
  return {
    config: JSON.parse(config),
    pages: [
      { name: 'a module', script: module, slip: ["show('cartoon'", "show('cartoons'"], says: '"cartoons"' },
      { name: 'an option', script: module, slip: ['await view.ready', 'await view.redy'], says: "'redy'" },
      { name: 'a script', script: global, slip: ['molstar.structure(', 'molstar.structur('], says: "'structure'?" },
    ],
  };
}

/** @param {{ root: string, viewDir: string, types: Map<string, { text: string, values: string[] }>, reference: string, names: Record<string, string[]> }} given */
export async function checkViewTypes({ root, viewDir, types, reference, names }) {
  const wrong = [];
  const dir = path.join(root, 'distributions/molstar');

  // the same names
  for (const [file, runtime] of Object.entries(names)) {
    const typed = types.get(file).values;
    const only = (a, b) => a.filter((n) => !b.includes(n)).join(', ');
    if (only(runtime, typed)) wrong.push(`${file} lacks ${only(runtime, typed)}`);
    if (only(typed, runtime)) wrong.push(`${file} has what the module has not: ${only(typed, runtime)}`);
  }

  // not over a size somebody reads whole
  const budgets = JSON.parse(await fs.readFile(path.join(dir, 'budgets.json'), 'utf8')).types;
  for (const [file, { text }] of [...types, ['molstar-view.md', { text: reference }]]) {
    const kB = Math.round(Buffer.byteLength(text) / 1000);
    if (!(kB <= budgets[file]))
      wrong.push(`${file} is ${kB} kB, over its budget (budgets.json, types: ${budgets[file]})`);
  }

  // (in a folder of the package, whose imports are its own)
  const at = path.join(dir, 'build/.types');
  await fs.rm(at, { recursive: true, force: true });
  await fs.mkdir(at, { recursive: true });
  const write = (file, text) =>
    fs.writeFile(path.join(at, file), typeof text === 'string' ? text : JSON.stringify(text));
  try {
    for (const file of types.keys()) await fs.copyFile(path.join(viewDir, file), path.join(at, file));
    const strict = {
      noEmit: true,
      strict: true,
      lib: ['ES2022', 'DOM'],
      target: 'es2022',
      module: 'esnext',
      moduleResolution: 'bundler',
    };
    for (const file of types.keys()) {
      await write('alone.json', { compilerOptions: { ...strict, skipLibCheck: false, types: [] }, files: [file] });
      const said = tsc(root, at, 'alone.json');
      if (said) wrong.push(`${file} does not compile alone:\n${said}`);
    }

    await write('agree.ts', Agreement(path.relative(at, path.join(dir, 'lib'))));
    await write('agree.json', {
      compilerOptions: { ...strict, skipLibCheck: true, types: ['webxr'] },
      files: ['agree.ts'],
    });
    const said = tsc(root, at, 'agree.json');
    if (said) wrong.push(`they do not agree with the packages':\n${said}`);

    const { config, pages } = pagesOf(await fs.readFile(path.join(dir, 'README.md'), 'utf8'));
    await write('tsconfig.json', config);
    for (const { name, script, slip, says } of pages) {
      await write('page.js', script);
      const clean = tsc(root, at, 'tsconfig.json');
      if (clean) wrong.push(`the README's page (${name}) is not clean:\n${clean}`);
      if (!script.includes(slip[0])) wrong.push(`the README's page (${name}) has no ${slip[0]}: its slip is not tried`);
      await write('page.js', script.replace(...slip));
      if (!tsc(root, at, 'tsconfig.json').includes(says))
        wrong.push(`the README's check does not see ${slip[1]} in ${name}`);
    }
    await write('page.js', Lines);
    const refused = tsc(root, at, 'tsconfig.json');
    if (refused) wrong.push(`lines of a page that are right are refused, or a slip is let through:\n${refused}`);
  } finally {
    await fs.rm(at, { recursive: true, force: true });
  }
  if (wrong.length) throw new Error(`molstar's types (scripts/view-types.mjs):\n- ${wrong.join('\n- ')}`);
}
