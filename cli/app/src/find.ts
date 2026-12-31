/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What the installed Mol* has for a need (`molstar-app find`), so that it is not written again: read from what is
// installed (the map of needs and the reference of `molstar`, the types of the libraries), so it is of that version.

import { readdir, readFile } from 'node:fs/promises';
import { createRequire } from 'node:module';
import { dirname, join } from 'node:path';
import { type AreaEntry, askedInWords } from '@molstar/core/util/areas-in-words';
import { ExitCode, Failure } from './failure.js';

const Libraries = ['core', 'model', 'io', 'graphics'];

/** The rows of a README's map, a need each. */
export function needsOf(readme: string): AreaEntry[] {
  const [, map = ''] = readme.split(/^## (?:What to use for what|You need this, use that)$/m);
  const rows = map
    .split('\n## ')[0]
    .split('\n')
    .filter((l) => l.startsWith('| '))
    .map((l) => l.split(/ +\| +/).map((cell) => cell.replace(/^\| | *\|$/g, '')));
  // (its head and the line under that)
  return rows.slice(2).map(([need, use, where, instead]) => ({
    name: need,
    about: `use ${use}${where && where !== 'here' ? ` (${where})` : ''}`,
    ...(instead ? { more: [`No need to write: ${instead}`] } : {}),
  }));
}

/** The parts, the words of a place and the commands of the reference. */
export function referenceOf(text: string): AreaEntry[] {
  const entries: AreaEntry[] = [];
  let feature = '';
  for (const section of text.split(/^(?=##+ )/m)) {
    const title = /^##+ (.*)/.exec(section)?.[1] ?? '';
    const part = /^`(.+)`$/.exec(title)?.[1];
    if (part) {
      const [, about = '', signature = ''] = /\n\n([^\n`#-][^\n]*)(?:\n\n```ts\n([^]*?)\n```)?/.exec(section) ?? [];
      entries.push({ name: part, about, words: wordsIn(part), more: signature.split('\n').filter(Boolean) });
      continue;
    }
    feature = /^With the feature `(\w+)`/.exec(title)?.[1] ?? '';
    for (const [, name, takes, about] of section.matchAll(/^- `([a-z][\w.-]*)`(?: `(\{.*?\})`)?: (.*)$/gm))
      entries.push({
        name,
        ...(takes ? { takes } : {}),
        about: feature ? `${about} (with the feature ${feature})` : about,
        words: wordsIn(name),
      });
  }
  return entries;
}

/** `globalAlign`: global, align. */
const wordsIn = (name: string) =>
  (name.match(/[A-Z]?[a-z]+|[A-Z]+(?![a-z])|\d+/g) ?? []).filter((w) => w.length > 1).map((w) => w.toLowerCase());

/** What a module's types export, with what is said of it. */
export function exportsOf(types: string, module: string): AreaEntry[] {
  const seen = new Set<string>();
  return [
    ...types.matchAll(
      /(?:\/\*\*((?:(?!\*\/)[^])*)\*\/\s*)?^export (?:declare )?(?:abstract )?(?:function|const|class|namespace) (\w+)([^\n]*)/gm,
    ),
  ].flatMap(([, doc = '', name, rest]) => {
    if (seen.has(name)) return [];
    seen.add(name);
    const said = /@author|Copyright/.test(doc)
      ? ''
      : doc
          .replace(/^\s*\* ?/gm, ' ')
          .replace(/\s+/g, ' ')
          .trim();
    const about = said.split(/(?<=\.) (?=[A-Z@])/)[0].replace(/\.$/, '');
    return [
      {
        name,
        about: `${about ? `${about}. ` : ''}import { ${name} } from '${module}'`,
        words: [...wordsIn(name), ...module.split('/').slice(2).flatMap(wordsIn)],
        more: [...(said ? [said] : []), `${name}${rest}`],
      },
    ];
  });
}

async function libraryEntries(name: string, root: string): Promise<AreaEntry[]> {
  const { exports } = JSON.parse(await readFile(join(root, 'package.json'), 'utf8'));
  const closed = Object.keys(exports)
    .filter((k) => exports[k] === null)
    .map((k) => k.slice(2).replace(/\*$/, ''));
  const files = (await readdir(join(root, 'lib'), { recursive: true }).catch(() => []))
    .map((f) => f.replaceAll('\\', '/'))
    .filter(
      (f) => f.endsWith('.d.ts') && !/(?:^|\/)(?:_|impl\/|internal\/)/.test(f) && !closed.some((c) => f.startsWith(c)),
    )
    .sort();
  const read = async (file: string) =>
    exportsOf(await readFile(join(root, 'lib', file), 'utf8'), `@molstar/${name}/${file.replace(/\.d\.ts$/, '')}`);
  // (what says what it is comes first)
  const all = (await Promise.all(files.map(read))).flat();
  const isSaid = (e: AreaEntry) => !e.about?.startsWith('import ');
  return [...all.filter(isSaid), ...all.filter((e) => !isSaid(e))];
}

/** What there is for `need`, in text: in a page, then in the libraries. */
export async function find(need: string): Promise<string> {
  const own = createRequire(import.meta.url);
  const molstar = dirname(own.resolve('molstar/package.json'));
  // (the libraries that the plugin has, wherever a package manager put them)
  const folderOf = (from: string, name: string) => {
    for (let at = from; ; at = dirname(at)) {
      const folder = join(at, 'node_modules', '@molstar', name);
      try {
        return dirname(createRequire(join(at, 'x.js')).resolve(join(folder, 'package.json')));
      } catch {
        if (at === dirname(at)) throw new Failure(`@molstar/${name} is not installed`, ExitCode.Io);
      }
    }
  };
  const text = (path: string) =>
    readFile(join(molstar, path), 'utf8').catch(() => {
      throw new Failure(`${join(molstar, path)} is not there`, ExitCode.Io, ['Install `molstar` again.']);
    });
  const here = dirname(own.resolve('../package.json'));
  const plugin = folderOf(here, 'struct-plugin');
  const sequences = join(folderOf(folderOf(plugin, 'seq-viewer'), 'seq-core'), 'README.md');
  const [readme, sequence, reference, ...libraries] = await Promise.all([
    text('README.md'),
    readFile(sequences, 'utf8').catch(() => ''),
    text('build/view/molstar-view.md'),
    ...Libraries.map((name) => libraryEntries(name, folderOf(plugin, name))),
  ]);
  const inPage = askedInWords(need, [
    { name: 'needs', about: 'what to use for what', entries: needsOf(readme) },
    { name: 'sequences', about: 'what a SeqViewSpec says, of `@molstar/seq-core/lang`', entries: needsOf(sequence) },
    {
      name: 'reference',
      about: "parts, words and commands: commands.run('<id>', args)",
      entries: referenceOf(reference),
    },
  ]);
  const said = askedInWords(need, [
    { name: 'libraries', about: 'functions to import; pack bundles them', entries: libraries.flat() },
  ]);
  // (word by word, a thousand functions have each of them somewhere)
  const isNone = /^Nothing here is called|nor is it all in one line/.test(said.split('\n')[0]);
  const inLibraries = isNone ? 'Nothing has all of these words: try fewer, or another word for it' : said;
  return `In a page, with 'molstar'\n${inPage}\n\nIn the libraries, for a script of your own\n${inLibraries}\n\nAll of the first: ${join(molstar, 'build/view/molstar-view.md')}\n`;
}
