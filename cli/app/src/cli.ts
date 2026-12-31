/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `molstar-app`: small steps, each of use by itself on an app it did not make, and `pack`, which is all of them.

import { basename, dirname, join, resolve } from 'node:path';
import { parseArgs } from 'node:util';
import { type DataLayout, inlinePage, zipFiles } from '@molstar/app-builder-extension';
import { check, type CheckReport, type OpenedFrom } from './check.js';
import { dataStep, isAddress } from './data.js';
import {
  type Files,
  filesUnder,
  isFolder,
  isPrivate,
  readIf,
  realOf,
  sizeWord,
  writeInto,
  writeOne,
  writePage,
} from './disk.js';
import { ExitCode, Failure, messageOf } from './failure.js';
import { find } from './find.js';
import { ModuleFile, molstarFiles, ScriptFiles } from './molstar-files.js';
import { pack, type PackReport } from './pack.js';
import type { Pressed } from './press.js';
import { record } from './record.js';
import { StoryFile, storyFiles } from './story-files.js';
import { newStep } from './template.js';

export const Usage = `Usage: molstar-app <step> …

Makes a web page that uses Mol* stand alone: Mol*, its data and its scripts with it, no network needed.

  molstar-app new my-app                    a page to go on from: change it, then
  molstar-app pack my-app -o my-app.zip     all of it, to send or to put on the web
  molstar-app check my-app                  opens it with no network and says what is missing
  molstar-app find hydrogen bonds           what Mol* has for that: look here before you write it

Steps:
  new <folder>              readable source, a sample to replace by what you want
      --template <app|story>  app (default): places in a structure, a list beside the picture, by scripts of your own.
                            story: a page around a MolViewSpec story, told in steps
      --scene <file>        a story of your own (.mvsj, .mvsx), or a scene saved from the viewer (.molsx, .molsj)
  pack <app> -o <out>       <app>: a folder with an index.html (one that a build made, too), a page, or a story alone
                            (.mvsj, .mvsx) or a scene saved from the viewer (.molsx, .molsj), which gets a page.
                            <out>: a folder, a .zip, or one .html
      --layout <file|modules>  file (default): opens by a double click and from any server.
                            modules: from a server only, a quicker first picture
      --data <what>         something more to pack, repeatable: an entry (1tup, AF-P04637-F1), an address, a file of the app
      --record              runs it once with its network, presses its buttons, and packs what it read
      --allow-network       leave outside what cannot be read, instead of failing
      --full                all of Mol* in one file; else it is without the sequence viewer, particles and WebGPU where
                            nothing in the app names them (a third less)
      --no-source           leave the app's own source out of the package
      --molstar <folder>    another version's build/view
  check <page or folder>    in an installed Chrome, Chromium or Edge
      --from <disk|server>  default both
      --press <words>       presses what has these words on it (or a CSS selector) and says what that did; repeatable,
                            in order. '#near=8' gives a slider or a field a value.
                            All its words are looked for first, then a part of them
      --width <px>          in a window so wide: 390 is a phone
      --still <file>        the first picture alone (.png, .jpg, .webp), to show while Mol* loads
      --screenshot <file>   a .png of it, and one after each press
      --browser <path>      the browser to use
      --timeout <seconds>   how long it has to draw (default 30)
  find <words>              the parts, commands and library functions of the installed Mol* for a need; of one name
                            (focus.set, globalAlign), what it takes

The parts of pack, for an app with a layout or a build of its own:
  runtime <folder>          Mol*'s files, there (--layout, --full, --molstar); --story: those of <mvs-story>
  data <folder> <what>…     entries, addresses and files, with the table the page reads them by (--layout); of a story,
                            what it names too. --record <page>: what that page reads as it runs
  inline <page> -o <out>    the page with its scripts, styles and pictures in one .html
  zip <folder> -o <out>     a .zip of it

Every step: --json (what it did, for a program), -h.
Exit codes: 0 done; 1 the page is not whole; 2 usage; 3 no browser; 4 a file or an address could not be read or
written; 5 an internal error.
`;

/** What one step takes, out of the whole. */
export function helpOf(step: string | undefined): string {
  const lines = Usage.split('\n');
  const first = step ? lines.findIndex((l) => l.startsWith(`  ${step} <`)) : -1;
  if (first < 0) return Usage;
  const more = lines.slice(first + 1).findIndex((l) => !l.startsWith('   '));
  const own = lines.slice(first, first + 1 + more).map((l) => l.replace(/^ {2}/, ''));
  return `Usage: molstar-app ${own.join('\n')}\n\nAlso --json (what it did, for a program). molstar-app --help lists every step.\n`;
}

export interface CliIo {
  readonly out: (text: string) => void;
  readonly err: (text: string) => void;
}

const stdio: CliIo = { out: (t) => process.stdout.write(t), err: (t) => process.stderr.write(t) };

const Options = {
  output: { type: 'string', short: 'o' },
  layout: { type: 'string' },
  data: { type: 'string', multiple: true },
  'allow-network': { type: 'boolean' },
  'no-source': { type: 'boolean' },
  full: { type: 'boolean' },
  molstar: { type: 'string' },
  condition: { type: 'string', multiple: true },
  record: { type: 'boolean' },
  story: { type: 'boolean' },
  template: { type: 'string' },
  scene: { type: 'string' },
  from: { type: 'string' },
  screenshot: { type: 'string' },
  press: { type: 'string', multiple: true },
  still: { type: 'string' },
  width: { type: 'string' },
  browser: { type: 'string' },
  timeout: { type: 'string' },
  json: { type: 'boolean' },
  help: { type: 'boolean', short: 'h' },
} as const;

type Values = ReturnType<typeof parse>['values'];
const parse = (argv: readonly string[]) => parseArgs({ args: [...argv], options: Options, allowPositionals: true });

/** What each step takes. */
const Takes: Readonly<Record<string, readonly (keyof Values)[]>> = {
  new: ['template', 'scene'],
  pack: ['output', 'layout', 'data', 'record', 'browser', 'allow-network', 'no-source', 'full', 'molstar', 'condition'],
  check: ['from', 'press', 'width', 'still', 'screenshot', 'browser', 'timeout'],
  runtime: ['layout', 'full', 'molstar', 'story'],
  data: ['layout', 'record', 'browser', 'allow-network'],
  inline: ['output'],
  zip: ['output'],
  find: [],
};

interface Said {
  readonly text: string;
  readonly json: unknown;
  readonly code?: number;
}

const usage = (message: string, ...next: string[]) => new Failure(message, ExitCode.Usage, next);

function layoutOf(v: string | undefined): DataLayout {
  if (v === undefined || v === 'file') return 'file';
  if (v === 'modules') return v;
  throw usage(`--layout is file or modules, not '${v}'`);
}

function outputOf(values: Values, extension?: RegExp): string {
  if (!values.output) throw usage('Say where to: -o <out>');
  if (extension && !extension.test(values.output))
    throw usage(`-o is a ${extension.source.replace(/[\\$?]/g, '')} here`);
  return values.output;
}

const folderOf = async (page: string) => ((await isFolder(page)) ? page : dirname(page));

function one(positionals: readonly string[], what: string): string {
  if (positionals.length !== 1) throw usage(positionals.length ? `One ${what} at a time` : `Name the ${what}`);
  return positionals[0];
}

const Steps: Readonly<Record<string, (positionals: readonly string[], values: Values) => Promise<Said>>> = {
  async new(positionals, values) {
    const folder = one(positionals, 'folder');
    const { scene, template = scene ? 'story' : 'app' } = values;
    if (template !== 'app' && template !== 'story') throw usage(`--template is app or story, not '${template}'`);
    if (scene && template !== 'story') throw usage('--scene makes a page of its own kind: leave --template out');
    const files = [...(await newStep(folder, template, scene)).keys()].sort();
    const first = {
      app: 'places.js has what it says and shows: change that first. app.js is how it works, style.css how it looks.',
      story: scene
        ? `index.html has the words around it, style.css how it looks${files.includes('app.js') ? ', app.js the buttons' : ''}.`
        : 'story.mvsj has the steps, their words and scenes; index.html the words around them, style.css how it looks.',
    }[template];
    return {
      text: `${folder}: ${files.join(', ')}\n${first}\nIt is a version to go on from. Then:\n  molstar-app pack ${folder} -o ${folder}-packed\n  molstar-app check ${folder}-packed\n`,
      json: { folder, template, files },
    };
  },

  async pack(positionals, values) {
    const report = await pack({
      app: one(positionals, 'app'),
      out: outputOf(values),
      layout: layoutOf(values.layout),
      data: values.data ?? [],
      source: !values['no-source'],
      allowNetwork: values['allow-network'],
      ...(values.record ? { record: true } : {}),
      ...(values.browser ? { browser: values.browser } : {}),
      ...(values.full ? { full: true } : {}),
      ...(values.molstar ? { molstar: values.molstar } : {}),
      ...(values.condition ? { conditions: values.condition } : {}),
    });
    return { text: packWords(report), json: report };
  },

  async check(positionals, values) {
    const { from, timeout } = values;
    if (from !== undefined && from !== 'disk' && from !== 'server')
      throw usage(`--from is disk or server, not '${from}'`);
    const seconds = timeout === undefined ? 30 : Number(timeout);
    if (!(seconds > 0)) throw usage(`--timeout is a number of seconds, not '${timeout}'`);
    const width = values.width === undefined ? undefined : Number(values.width);
    if (width !== undefined && !(width >= 100)) throw usage(`--width is a number of px, not '${values.width}'`);
    const report = await check({
      page: one(positionals, 'page'),
      timeout: seconds * 1000,
      ...(from ? { from: from as OpenedFrom } : {}),
      ...(values.browser ? { browser: values.browser } : {}),
      ...(values.screenshot ? { screenshot: values.screenshot } : {}),
      ...(values.press ? { press: values.press } : {}),
      ...(values.still ? { still: values.still } : {}),
      ...(width ? { width } : {}),
    });
    return { text: checkWords(report), json: report, code: report.ok ? ExitCode.Ok : ExitCode.Page };
  },

  async find(positionals) {
    if (!positionals.length) throw usage('Say what you need: molstar-app find hydrogen bonds');
    const text = await find(positionals.join(' '));
    return { text, json: { text } };
  },

  async runtime(positionals, values) {
    const folder = one(positionals, 'folder');
    const layout = layoutOf(values.layout);
    // (as the page beside the folder names it)
    const from = basename(resolve(folder));
    const asked = values.full ? 'full' : 'light';
    const {
      files,
      size,
      version = 'as given',
    } = values.story
      ? await storyFiles(layout, values.molstar, asked)
      : await molstarFiles(layout, values.molstar, asked);
    // (over an older one of its own, never over what somebody has there)
    const has = async (name: string) => !!(await readIf(join(resolve(folder), name)));
    const ours = values.story
      ? [...Object.values(StoryFile.file), StoryFile.modules]
      : [ModuleFile, ...Object.values(ScriptFiles)];
    if (!(await Promise.all(ours.map(has))).includes(true))
      for (const name of files.keys())
        if (await has(name))
          throw usage(
            `${folder} has a ${name} already: nothing is written`,
            'Give it a folder of its own: my-app/molstar.',
          );
    await writeInto(resolve(folder), files);
    const lines = values.story
      ? [
          `<script ${layout === 'file' ? 'defer' : 'type="module"'} src="${from}/${layout === 'file' ? StoryFile.file[size] : StoryFile.modules}"></script>`,
          '<mvs-story src="story.mvsj"></mvs-story>',
        ]
      : layout === 'file'
        ? [`<script src="${from}/${ScriptFiles[size]}"></script>`, 'const { mount, structure, show } = molstar;']
        : [`import { mount, structure, show } from './${from}/${ModuleFile}';`];
    return {
      text: `Mol* ${version} is in ${folder} (${files.size} files). ${layout === 'file' && size === 'light' ? `${LightWords}.\n` : ''}In a page beside that folder:\n  ${lines.join('\n  ')}\n`,
      json: { version, folder, files: [...files.keys()], lines },
    };
  },

  async data(positionals, values) {
    const isRecord = !!values.record;
    const [folder, ...given] = positionals;
    if (isRecord && given.length !== 1)
      throw usage('data <folder> --record <page>: one page, which runs from a server');
    const seen = isRecord
      ? await record({ page: given[0], ...(values.browser ? { browser: values.browser } : {}) })
      : undefined;
    const page = isRecord ? await folderOf(given[0]) : '';
    const named = seen ? seen.read.map((r) => (isAddress(r) ? r : join(page, r))) : given;
    if (seen && !named.length)
      return { text: `${given[0]} read no data as it ran\n`, json: { folder, files: [], ...seen } };
    if (!folder || !named.length)
      throw usage('Name the folder, then what goes in it: molstar-app data my-app/data 1tup');
    const { files, missed, issues, line } = await dataStep({
      folder,
      named,
      layout: layoutOf(values.layout),
      ...(values['allow-network'] ? { allowNetwork: true } : {}),
    });
    const ran = seen
      ? `Run once, ${seen.pressed.length} buttons pressed.\n${seen.live.map((l) => `  NOT IN IT: ${l}, asked of a server\n`).join('')}${seen.errors.map((e) => `  as it ran: ${e}\n`).join('')}`
      : '';
    const left = [...missed.map((m) => `NOT IN IT: ${m.why}`), ...issues].map((l) => `  ${l}\n`).join('');
    const list = files.map((f) => ({ address: f.address, size: f.bytes.length }));
    return {
      text: `${ran}In ${folder}:\n${list.map((f) => `  ${f.address} (${sizeWord(f.size)})`).join('\n')}\n${left}In the page, before its own scripts and that of Mol*:\n  ${line}\n`,
      json: { folder, files: list, missed, issues, line, ...(seen ? { ran: seen } : {}) },
    };
  },

  async inline(positionals, values) {
    const page = resolve(one(positionals, 'page'));
    const out = outputOf(values, /\.html?$/);
    const html = await readIf(page);
    if ((await realOf(out)) === (await realOf(page))) throw usage('-o is the page itself: give it another name');
    if (!html) throw usage(`${page} is not there`);
    const { html: text, left } = await inlinePage(new TextDecoder().decode(html), (path) =>
      readIf(join(dirname(page), path)),
    );
    await writePage(out, text);
    const why = { outside: 'on the network', missing: 'not there', module: 'a module: a page of one file has none' };
    return {
      text: `${out} (${sizeWord(Buffer.byteLength(text))})\n${left.map((l) => `  not in it: ${l.address} (${why[l.why]})\n`).join('')}`,
      json: { out, left },
      code: left.length ? ExitCode.Page : ExitCode.Ok,
    };
  },

  async zip(positionals, values) {
    const folder = await realOf(one(positionals, 'folder'));
    const out = outputOf(values, /\.zip$/);
    if (!(await isFolder(folder))) throw usage(`${folder} is no folder`);
    const own = join(await realOf(dirname(out)), basename(out));
    const files: Files = await filesUnder(folder, (n, path) => isPrivate(n) || path === own);
    const bytes = await zipFiles(files);
    await writeOne(out, bytes);
    return {
      text: `${out} (${sizeWord(bytes.length)}, ${files.size} files)\n`,
      json: { out, size: bytes.length, files: [...files.keys()] },
    };
  },
};

/** What the light file is, for whoever misses something. */
const LightWords = 'The light file: no sequence viewer, particles or WebGPU (--full has them)';

const MolstarWords = {
  'ready-made': 'the ready-made file, read in place of its CDN address (nothing to change in the app)',
  bundled: 'only what the app imports of its packages',
  none: "none beside what the app's own scripts have",
};

export function packWords(r: PackReport): string {
  const visitor =
    r.layout === 'modules' && r.molstar === 'ready-made'
      ? `for a visitor to load, compressed, and more only as it is needed`
      : 'for a visitor to load, compressed';
  const lines = [
    `${r.out} (${sizeWord(r.size)}; ${sizeWord(r.gzipped)} ${visitor})`,
    ...(r.story ? ['  <mvs-story>: its own file, with the Mol* it draws with'] : []),
    ...(r.story && r.molstar === 'none' ? [] : [`  Mol*: ${MolstarWords[r.molstar]}`]),
    ...(r.molstarSize === 'light' ? [`  ${LightWords}`] : []),
  ];
  for (const d of r.data)
    lines.push(`  data: ${d.name} (${sizeWord(d.size)}${d.from && d.from !== d.name ? `, for ${d.from}` : ''})`);
  if (!r.data.length) lines.push('  data: none found in its code (name it: --data <entry, address or file>)');
  if (r.source.length) {
    const more = r.source.length - 12;
    lines.push(
      `  source/, for who goes on from it: ${r.source.slice(0, 12).join(', ')}${more > 0 ? ` and ${more} more` : ''}`,
    );
  }
  for (const b of r.brought) lines.push(`  brought in: ${b}`);
  for (const l of r.left) lines.push(`  STAYS OUTSIDE: ${l}`);
  for (const n of r.notes) lines.push(`  note: ${n}`);
  const isZip = /\.zip$/i.test(r.out);
  lines.push(
    '',
    r.layout === 'file'
      ? 'It opens by a double click and from any server.'
      : 'It opens from a server only (--layout file for a double click).',
    isZip ? 'Next: unzip it, then `molstar-app check <the folder>`.' : `Next: molstar-app check ${r.out}`,
    `To send it: ${/\.html?$/i.test(r.out) ? 'many mail systems refuse an .html, so zip it first' : isZip ? '"unzip it, then open index.html"' : 'zip it'}. To put it on the web: https://app.netlify.com/drop is quickest, https://docs.github.com/pages stays (https://molstar.org/docs/v6/start/on-the-web/);`,
    `everybody can read what is there, ${r.source.length && !/\.html?$/i.test(r.out) ? 'the data and source/ too (--no-source)' : 'the data too'}.`,
  );
  return `${lines.join('\n')}\n`;
}

const MostChanges = 20;
/** What a press changed, a line each; what is only hidden, or shown again, is told so. */
export function changesOf({ now, gone }: Pick<Pressed, 'now' | 'gone'>): string[] {
  const Hidden = ' (hidden)';
  const hidden = now.filter((l) => l.endsWith(Hidden) && gone.includes(l.slice(0, -Hidden.length)));
  const again = gone.filter((l) => l.endsWith(Hidden) && now.includes(l.slice(0, -Hidden.length)));
  const isTold = (l: string) => [...hidden, ...again].some((h) => l === h || l + Hidden === h);
  return [
    ...hidden.map((l) => `hidden: ${l.slice(0, -Hidden.length)}`),
    ...again.map((l) => `shown again: ${l.slice(0, -Hidden.length)}`),
    ...now.filter((l) => !isTold(l)).map((l) => `+ ${l}`),
    ...gone.filter((l) => !isTold(l)).map((l) => `- ${l}`),
  ];
}

export function checkWords(r: CheckReport): string {
  const lines: string[] = [];
  for (const o of r.opened) {
    lines.push(`${o.ok ? 'OK' : 'NOT WHOLE'}: opened from a ${o.from}, with no network`);
    o.shows.forEach((s, i) =>
      lines.push(
        `  picture ${i + 1}, ${o.drawn[i] ? 'drawn' : 'EMPTY'}:`,
        ...s
          .split('\n')
          .slice(0, 12)
          .map((l) => `    ${l}`),
      ),
    );
    if (!o.shows.length && o.drawn.length)
      lines.push(`  ${o.drawn.filter(Boolean).length} of ${o.drawn.length} canvases drawn`);
    for (const p of o.pressed) {
      const did = changesOf(p);
      const said = did.length
        ? 'the picture shows'
        : p.looksChanged
          ? 'the same is shown, and it looks different (the camera, a color, or the page)'
          : 'NOTHING CHANGED';
      lines.push(`  pressed '${p.control}': ${p.problem ? `COULD NOT, ${p.problem}` : said}`);
      lines.push(...did.slice(0, MostChanges).map((l) => `    ${l}`));
      if (did.length > MostChanges) lines.push(`    and ${did.length - MostChanges} more (--json has all)`);
      if (p.problem === 'there is none' && o.controls.length)
        lines.push(`    there are: ${o.controls.map((c) => `'${c}'`).join(', ')}`);
    }
    for (const a of o.asked) lines.push(`  asked the network for ${a}`);
    for (const m of o.missing) lines.push(`  not beside the page: ${m}`);
    for (const e of o.errors) lines.push(`  error: ${e}`);
  }
  for (const n of r.notes) lines.push(`note: ${n}`);
  if (r.next.length) lines.push('', 'Next:', ...r.next.map((n) => `  ${n}`));
  else if (r.ok && !r.opened.some((o) => o.pressed.length)) {
    const names = r.opened[0]?.controls ?? [];
    lines.push(
      names.length
        ? `Nothing was pressed. There are ${names.map((c) => `'${c}'`).join(', ')}: try them with ${names
            .slice(0, 2)
            .map((c) => `--press '${c.replaceAll("'", "'\\''")}'`)
            .join(' ')} (rows, too, by their words).`
        : "Nothing was pressed: what has words on it, a row of a table too, is tried with --press '<the words>'.",
    );
  }
  return `${lines.join('\n')}\n`;
}

export async function main(argv: readonly string[], io: CliIo = stdio): Promise<number> {
  const isJson = argv.includes('--json');
  try {
    const { values, positionals } = parseIt(argv);
    const [name, ...rest] = positionals;
    if (values.help || name === 'help' || name === undefined) {
      io[name === undefined && !values.help ? 'err' : 'out'](helpOf(name === 'help' ? rest[0] : name));
      return name === undefined && !values.help ? ExitCode.Usage : ExitCode.Ok;
    }
    const step = Object.hasOwn(Steps, name) ? Steps[name] : undefined;
    if (!step) throw usage(`There is no step '${name}': ${Object.keys(Steps).join(', ')}`);
    for (const key of Object.keys(values) as (keyof Values)[])
      if (key !== 'json' && !Takes[name].includes(key))
        throw usage(`${name} takes no --${key}`, `It takes ${Takes[name].map((k) => `--${k}`).join(', ')}.`);
    const { text, json, code = ExitCode.Ok } = await step(rest, values);
    io.out(isJson ? `${JSON.stringify(json, undefined, 2)}\n` : text);
    return code;
  } catch (e) {
    const failure = e instanceof Failure ? e : undefined;
    const code = failure?.code ?? ExitCode.Internal;
    const next = failure?.next ?? [];
    if (isJson) io.out(`${JSON.stringify({ error: messageOf(e), next }, undefined, 2)}\n`);
    else {
      io.err(`molstar-app: ${messageOf(e)}\n${next.map((n) => `  ${n}\n`).join('')}`);
      if (!failure && e instanceof Error) io.err(`${e.stack}\n`);
    }
    return code;
  }
}

function parseIt(argv: readonly string[]) {
  try {
    return parse(argv);
  } catch (e) {
    throw usage(messageOf(e).split('. ')[0], 'molstar-app --help lists the steps and what each takes.');
  }
}
