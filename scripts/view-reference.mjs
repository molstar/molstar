/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The reference beside `molstar`'s files (`build/view/molstar-view.md`; distributions/molstar/_spec/README.md, Reference),
// written from what is there: the parts from their types (`view-types.mjs`), the words of a place from PyMOL's tables,
// the commands from a plugin that has every feature, their arguments from the table that types `run`.

import fs from 'node:fs/promises';
import path from 'node:path';
import { pathToFileURL } from 'node:url';
import { parseSync } from 'vite';

const line = (text) => text.replace(/\s+/g, ' ').trim();
/** A doc comment's text, one line. */
const docOf = (value) => line(value.replace(/^\s*\* ?/gm, ''));

/** Types whose members are said where a call first has them. */
const Told = /\b(?:Mount|View|\w+Options)\b/g;

/** The exported calls and values, with the members of what they are given and give, from the types' text. */
function parts(text) {
  const { program, comments } = parseSync('molstar-view.d.ts', text, { lang: 'dts' });
  const docAt = (at) => {
    const c = comments.findLast((x) => x.end <= at);
    return c?.value.startsWith('*') && !text.slice(c.end, at).trim() ? docOf(c.value) : '';
  };
  const slice = (node) => line(text.slice(node.start, node.end)).replace(/;$/, '');
  const members = new Map();
  const calls = new Map();
  for (const s of program.body) {
    const d = s.declaration ?? s;
    if (d.type === 'TSInterfaceDeclaration')
      members.set(
        d.id.name,
        d.body.body.map((m) => {
          const doc = docAt(m.start);
          return `- \`${slice(m).replace(/^readonly /, '')}\`${doc && `: ${doc}`}`;
        }),
      );
    if (!s.declaration || !/Function|Variable/.test(d.type)) continue;
    const name = d.id?.name ?? d.declarations[0].id.name;
    if (!calls.has(name)) calls.set(name, { doc: '', lines: [] });
    const call = calls.get(name);
    call.doc ||= docAt(s.start);
    // (a type over several lines stays so)
    const said = d.type === 'VariableDeclaration' ? text.slice(d.start, d.end).replace(/;$/, '') : slice(d);
    call.lines.push(said.replace(/^(?:export )?declare (?:function|const) /, ''));
  }
  for (const name of ['mount', 'structure']) if (!calls.has(name)) throw new Error(`molstar-view.md: no ${name}`);
  const told = new Set();
  return [...calls].map(([name, { doc, lines }]) => {
    const out = [`### \`${name}\``, doc, `\`\`\`ts\n${lines.join('\n')}\n\`\`\``];
    const uses = lines.join().match(Told) ?? [];
    for (const type of uses) {
      const list = members.get(type);
      if (!list?.length || told.has(type)) continue;
      told.add(type);
      out.push(`\`${type}\`:\n\n${list.join('\n')}`);
      uses.push(...(list.join().match(Told) ?? []));
    }
    return out.filter(Boolean).join('\n\n');
  });
}

/** What there is, as `describe({ can })` says it (`packages/struct/plugin/src/reporting/can.ts`): one source. */
const canOf = (root) => import(pathToFileURL(path.join(root, 'packages/struct/plugin/lib/reporting/can.js')));

const rowOf = ({ name, about }) => `- \`${name.split(', ').join('`, `')}\`${about ? `: ${about}` : ''}`;

/** PyMOL's words a place is said with. */
async function words(root) {
  return Object.entries(await (await canOf(root)).pymolWords()).map(([title, list]) => {
    if (!list.length) throw new Error(`molstar-view.md: no words for "${title}"`);
    return `### ${title}\n\n${list.map(rowOf).join('\n')}`;
  });
}

/** The types' files of the plugin, parsed. */
async function typesOf(root) {
  const lib = path.join(root, 'packages/struct/plugin/lib');
  const files = (await fs.readdir(lib, { recursive: true })).filter((f) => f.endsWith('.d.ts') && !f.includes('_test'));
  return Promise.all(
    files.map(async (file) => {
      const text = await fs.readFile(path.join(lib, file), 'utf8');
      return { text, ...parseSync(file, text, { lang: 'dts' }) };
    }),
  );
}

/** What a `config` has: its defaults as the plugin has them, a line on each from its type (`…Config` interfaces). */
async function settings(root) {
  const docs = new Map();
  for (const { text, program, comments } of await typesOf(root))
    for (const s of program.body) {
      const d = s.declaration ?? s;
      if (d.type !== 'TSInterfaceDeclaration' || !d.id.name.endsWith('Config')) continue;
      for (const area of d.body.body)
        for (const item of area.typeAnnotation?.typeAnnotation.members ?? []) {
          const c = comments.findLast((x) => x.end <= item.start);
          if (!c?.value.startsWith('*') || text.slice(c.end, item.start).trim()) continue;
          // (what it cites is this repository's)
          const doc = docOf(c.value).replace(/ \((?:[^()]*(?:›|EC-\d|_spec)[^()]*)\)/g, '');
          docs.set(`${area.key.name}.${item.key?.name}`, doc);
        }
    }
  const list = (await canOf(root)).settings();
  if (!list.some(({ name }) => docs.has(name))) throw new Error('molstar-view.md: no line on any setting');
  // (a line on an item begins with its default)
  const isTold = (doc) => /^(?:[\d'`]|true|false|none)/i.test(doc);
  return list
    .map(({ name, about }) => {
      const doc = docs.get(name)?.replace(/\.$/, '');
      return `- \`${name}\`: ${doc ? `${doc}${isTold(doc) ? '' : `; ${about}`}` : about}`;
    })
    .join('\n');
}

/** Each command's arguments, as its row in `StructCommandTable` types them: by name, its type; none: no list of names. */
async function typedArguments(root) {
  const rows = new Map();
  const shapes = new Map();
  for (const { text, program } of await typesOf(root)) {
    const visit = (statements) => {
      for (const s of statements) {
        const d = s.declaration ?? s;
        if (d.type === 'TSModuleDeclaration' && d.body) visit(d.body.body);
        // (two of one name: neither is told)
        const shape = (type) => shapes.set(d.id.name, shapes.has(d.id.name) ? undefined : { type, text });
        if (d.type === 'TSTypeAliasDeclaration') shape(d.typeAnnotation);
        if (d.type !== 'TSInterfaceDeclaration') continue;
        if (d.id.name !== 'StructCommandTable') shape(d);
        else
          for (const m of d.body.body) {
            const args = m.typeAnnotation.typeAnnotation.typeArguments?.params[0];
            if (args) rows.set(m.key.value, { type: args, text });
          }
      }
    };
    visit(program.body);
  }
  const isNever = (m) => m.typeAnnotation?.typeAnnotation.type === 'TSNeverKeyword';
  const merged = (lists) => lists.reduce((a, b) => (a && b ? new Map([...a, ...b]) : undefined), new Map());
  /** Its members, each with its type. */
  const members = ({ type, text }) => {
    switch (type?.type) {
      case 'TSTypeLiteral':
        return new Map(
          type.members
            .filter((m) => m.key && !isNever(m))
            .map((m) => [m.key.name ?? m.key.value, { type: m.typeAnnotation?.typeAnnotation, text }]),
        );
      case 'TSInterfaceDeclaration':
        return merged([
          ...type.extends.map((e) => members(shapes.get(e.expression.name) ?? {})),
          members({ type: { type: 'TSTypeLiteral', members: type.body.body }, text }),
        ]);
      case 'TSParenthesizedType':
        return members({ type: type.typeAnnotation, text });
      case 'TSMappedType':
        return type.constraint?.operator === 'keyof'
          ? members({ type: type.constraint.typeAnnotation, text })
          : undefined;
      case 'TSIntersectionType':
      case 'TSUnionType':
        return merged(type.types.map((t) => members({ type: t, text })));
      case 'TSTypeReference': {
        const of = type.typeName.name;
        const [first] = type.typeArguments?.params ?? [];
        if (of === 'Partial' || of === 'PatchOf') return members({ type: first, text });
        if (of === 'Omit') {
          const left = new Map(members({ type: first, text }));
          const out = type.typeArguments.params[1];
          for (const t of out.types ?? [out]) left.delete(t.literal.value);
          return left;
        }
        if (of === 'Record') return first.type === 'TSNeverKeyword' ? new Map() : undefined;
        return members(shapes.get(of) ?? {});
      }
    }
  };
  const Plain = /^TS(?:Number|String|Boolean)Keyword$/;
  /** A type said whole, when it is of words, numbers and what is made of them; else ''. */
  const said = ({ type, text }) => {
    const each = (types) => {
      const all = types.map((t) => said({ type: t, text }));
      return all.includes('') ? undefined : all;
    };
    if (Plain.test(type?.type) || type?.type === 'TSLiteralType') return text.slice(type.start, type.end);
    if (type?.type === 'TSUnionType') return each(type.types)?.join(' | ') ?? '';
    if (type?.type === 'TSTypeLiteral')
      return each(type.members.map((m) => m.typeAnnotation?.typeAnnotation))
        ? line(text.slice(type.start, type.end))
            .replace(/readonly /g, '')
            .replace(/; }$/, ' }')
        : '';
    if (type?.type === 'TSTypeReference')
      return shapes.get(type.typeName.name) ? said(shapes.get(type.typeName.name)) : '';
    return '';
  };
  return (id) => {
    const row = rows.get(id);
    const list = row && members(row);
    // (an object that is more than words: the names in it)
    const inIt = (m) => {
      const names = m.type && [...(members(m)?.keys() ?? [])];
      return names?.length ? `{ ${names.join(', ')} }` : '';
    };
    return row && { list: list && new Map([...list].map(([name, m]) => [name, said(m) || inIt(m)])) };
  };
}

/** Lists that are said once, under `Values`, by what they are of; the others stand where an argument takes them. */
const Shared = {
  granularity: 'Levels',
  by: 'Levels',
  level: 'Levels',
  format: 'Formats',
  easing: 'Easings',
  source: 'Sources',
  preset: 'Presets',
};
const quoted = (list) => list.map((v) => `'${v}'`).join(' | ');

/**
 * Each command's arguments as it is run: names, `?` after one that may be left out, and what one of a few may be;
 * `argumentWords`: how one is written (`@molstar/core/util/commands-in-words`).
 */
export function argumentsOf(plugin, catalogue, typed, argumentWords) {
  const wrong = [];
  const lists = new Map();
  const texts = new Map();
  /** The first choice of a command with which it takes `name` too: `provider: 'rcsb'`. */
  const choiceFor = (id, args, name) => {
    const { params } = plugin.commands.get(id);
    for (const { name: arg, options = [] } of args)
      for (const { value } of options) {
        const taken = params(plugin.commands.context.value, { [arg]: value });
        if (name in taken) return { with: `${arg}: '${value}'`, options: taken[name].options?.map(([v]) => v) ?? [] };
      }
  };
  for (const { id, arguments: args = [], reason } of catalogue) {
    const row = typed(id);
    const some = [];
    // (a command that is not in the table has no type to agree with: it is told by what it takes)
    if (row?.list) {
      const only = (a, b) => [...a].filter((n) => !b.includes(n));
      const [taken, types] = [args.map((a) => a.name), [...row.list.keys()]];
      const untyped = only(taken, types);
      const refused = only(types, taken).filter((name) => {
        const by = choiceFor(id, args, name);
        if (by) some.push(`${name}?${by.options.length ? `: ${quoted(by.options)}` : ''} (with ${by.with})`);
        return !by;
      });
      if (refused.length) wrong.push(`${id}: its type has ${refused.join(', ')}, which it refuses`);
      if (untyped.length) wrong.push(`${id}: takes ${untyped.join(', ')}, which its type has not`);
    }
    const each = args.map((a) =>
      argumentWords(a, row?.list?.get(a.name) ?? '', (name, options) => {
        const title = Shared[name] ?? name;
        lists.set(title, [...new Set([...(lists.get(title) ?? []), ...options])]);
        return title;
      }),
    );
    if (reason && !args.length && row?.list?.size) wrong.push(`${id}: its arguments were not told: ${reason}`);
    each.push(...some);
    texts.set(id, each.length ? ` \`{ ${each.join(', ')} }\`` : '');
  }
  if (wrong.length) throw new Error(`molstar-view.md: commands and their types do not agree:\n- ${wrong.join('\n- ')}`);
  return { of: (id) => texts.get(id), lists };
}

/** Names after a word of where they are had: `Trajectory`: `pdbqt`, `xyz`. */
const named = (list) => [...new Set(list)].map((v) => `\`${v}\``).join(', ');

/** The formats a command reads: a view's, then those another feature brings (`rows`: which brings what). */
export function formatsOf(inView, every, listed, rows) {
  const more = Map.groupBy(
    every.filter((id) => !inView.includes(id)),
    (id) => rows.find((r) => r.formats?.split(' ').includes(id))?.name ?? 'DefaultStructPluginSpec',
  );
  const others = listed.filter((id) => id !== 'auto' && !every.includes(id));
  return [
    `${named(inView)}, or \`auto\``,
    ...[...more].map(([feature, ids]) => `with \`${feature}\` also ${named(ids)}`),
    ...(others.length ? [`${named(others)} of \`data.load-url\` alone`] : []),
  ].join('; ');
}

/** The levels by what they are of (`kinds`: those that are no atoms'). */
export function levelsOf(levels, kinds) {
  const others = Object.entries(kinds);
  const atoms = levels.filter((l) => !others.some(([, of]) => of.includes(l)));
  return [
    `of atoms ${named(atoms)}`,
    ...others.map(([kind, of]) => `of ${kind === 'particles' ? '' : 'a '}${kind} ${named(of)}`),
  ].join('; ');
}

/** The names a value has, each list once: the commands' own, and what has no list in them. */
async function valuesOf(root, plugin, whole, lists) {
  const can = await canOf(root);
  const { NamedSizes } = await import(pathToFileURL(path.join(root, 'packages/ui/core/lib/picture/size.js')));
  const { Formats } = await import(
    pathToFileURL(path.join(root, 'packages/extensions/parts/lib/struct/scene/source.js'))
  );
  const { BuiltInRows } = await import(
    pathToFileURL(path.join(root, 'packages/struct/plugin/lib/reporting/brought-by.js'))
  );
  const { KindLevels } = await import(
    pathToFileURL(path.join(root, 'packages/struct/plugin/lib/selection/node-parts.js'))
  );
  const formats = (p) => p.models.formats.value.map((f) => f.id);
  const said = {
    Formats: formatsOf(formats(plugin), formats(whole), lists.get('Formats'), BuiltInRows),
    Levels: levelsOf(lists.get('Levels'), KindLevels),
  };
  const all = {
    'Color themes': can.colorThemesOf(plugin),
    '`source` of `structure`': Object.keys(plugin.config.data.entries),
    '`format` of `structure`': Formats,
    '`size` of `export.image`, or `{ width, height }`': ['viewport', ...NamedSizes.map((s) => s.id)],
    "Representations of a command (a part's names are read too)": can.representationsOf(plugin),
    ...Object.fromEntries(lists),
  };
  return Object.entries(all).map(([title, list]) => {
    if (!list.length) throw new Error(`molstar-view.md: no values for "${title}"`);
    return `- ${title}: ${said[title] ?? named(list)}`;
  });
}

async function commands(root) {
  const lib = (file) => import(pathToFileURL(path.join(root, 'packages/struct/plugin/lib', file)));
  const [{ createStructPlugin }, all, { MvsFeatures, ScenePluginSpec }, { BuiltInRows }, { BuiltInKeywords }] =
    await Promise.all(
      ['index.js', 'default.js', 'mvs.js', 'reporting/brought-by.js', 'selection/keywords.js'].map(lib),
    );
  const listed = async (spec) => {
    const plugin = await createStructPlugin(spec);
    const list = plugin.commands.catalogue().sort((a, b) => a.id.localeCompare(b.id));
    return { plugin, list };
  };
  const scene = ScenePluginSpec();
  // (as `distributions/molstar/src/start.ts` makes it)
  const { ModelArchive } = await import(
    pathToFileURL(path.join(root, 'packages/extensions/model-archive/lib/struct-plugin.js'))
  );
  const { list: inView, plugin: view } = await listed({
    ...scene,
    extensions: [...(scene.extensions ?? []), ModelArchive],
    features: [...scene.features, ...MvsFeatures, all.Sequence],
  });
  const has = new Set(inView.map((c) => c.id));
  const { list: every, plugin: whole } = await listed(all.DefaultStructPluginSpec());
  const more = every.filter((c) => !has.has(c.id));
  const { argumentWords, isOneOf } = await import(
    pathToFileURL(path.join(root, 'packages/core/lib/util/commands-in-words.js'))
  );
  const args = argumentsOf(whole, [...inView, ...more], await typedArguments(root), argumentWords);
  const ids = new Set(every.map((c) => c.id));
  // (what each takes, by the command that takes them all)
  const presets = (p) => p.models.presets.catalog.value.map((x) => x.id);
  const [here, allPresets] = [presets(view), presets(whole)];
  const taken = {
    'structure.apply-preset': `; \`preset\`: ${named(here)}; with \`DefaultStructPluginSpec\` also ${named(allPresets.filter((id) => !here.includes(id)))}`,
  };
  const told = (list) => list.filter((c) => !isOneOf(c.id, ids));
  // (what a page has no use for: a viewer's window and its store)
  const Viewers = /^(?:settings|storage)\./;
  const said = ({ id, title }) =>
    `- \`${id}\`${args.of(id)}: ${title}${Viewers.test(id) ? " (a viewer's own)" : ''}${taken[id] ?? ''}`;
  for (const { id } of every.filter((c) => isOneOf(c.id, ids))) {
    const [, of, value] = /^([^.]+\.[^.]+)\.(.+)$/.exec(id);
    if (of.endsWith('preset') ? !allPresets.includes(value) : !args.of(of)?.includes(`'${value}'`))
      throw new Error(`molstar-view.md: ${id} is told by no value of ${of}`);
  }
  const values = await valuesOf(root, view, whole, args.lists);
  const { behaviorsOf } = await canOf(root);
  const inOwn = new Set(view.behaviors.list().map((b) => b.id));
  const behaviors = behaviorsOf(whole).map(
    (b) => `${rowOf(b)}${b.takes ? `; \`${b.takes}\`` : ''}${inOwn.has(b.name) ? '' : ' (not in a view)'}`,
  );
  const own = BuiltInKeywords.map((w) => `- \`${w.name}\`: ${w.description}`);
  await Promise.all([view.dispose(), whole.dispose()]);
  const partOf = (id) =>
    BuiltInRows.find((row) =>
      row.commands?.split(' ').some((c) => (c.endsWith('*') ? id.startsWith(c.slice(0, -1)) : c === id)),
    )?.name ?? 'DefaultStructPluginSpec';
  const byPart = Map.groupBy(more, (c) => partOf(c.id));
  if (!inView.length || !more.length) throw new Error('molstar-view.md: no commands');
  const text = [
    `### In a view\n\n${told(inView).map(said).join('\n')}`,
    ...[...byPart].map(([part, list]) =>
      part === 'DefaultStructPluginSpec'
        ? `### Only in a plugin of your own\n\nWith \`DefaultStructPluginSpec\` of \`@molstar/struct-plugin/default\`.\n\n${told(list).map(said).join('\n')}`
        : `### With the feature \`${part}\`\n\n${told(list).map(said).join('\n')}`,
    ),
  ];
  // (by id, the part to add for it; none: a view has it)
  return {
    text,
    values,
    own,
    behaviors,
    ids: new Map([...inView.map((c) => [c.id]), ...more.map((c) => [c.id, partOf(c.id)])]),
  };
}

/** The reference's text, and the commands it lists; `types`: the text of `molstar-view.d.ts`. */
export async function viewReference({ root, version, types }) {
  const listed = await commands(root);
  const text = `${[
    `# Mol\\* ${version}: what there is

Written from the code of this version. The same parts with every type: \`molstar-view.d.ts\`, beside this file. How to
begin, and what else Mol\\* has: <https://cdn.jsdelivr.net/npm/molstar@${version}/README.md>. A page that runs says the same of
itself: \`await view.describe({ can: true })\`.`,
    `## Parts and calls\n\nImported from \`molstar-view.js\`, or in the script's global \`molstar\`.`,
    ...parts(types),
    `## Words of a place

A place in a part is a text in PyMOL's language (\`chain A and resi 45-60\`), a place in numbers
(\`{ chain: 'A', residue: 45 }\`), or MolQL (\`MolScriptBuilder\`). The words of the text, Mol\\*'s own first:`,
    `### Mol\\*'s own\n\nAlone or with the others: \`ligand\`, \`protein and chain A\`.\n\n${listed.own.join('\n')}`,
    ...(await words(root)),
    `## Commands

\`const plugin = await view.plugin\`, then \`await plugin.commands.run(id, args)\`: \`{ ok, value, message }\`, never a rejection.
A target is a text or a place, as in a part. A feature is added by \`createMount([Parts, MolViewSpec], { features: [Tools] })\`,
\`const { Tools } = await features()\`; one that needs another says which. What is marked a viewer's own keeps a viewer's window: for a page's look there is
\`background()\`, \`look.set\` and \`canvas.set\`, and \`session.save\` keeps the picture.`,
    `### Values\n\nWhat an argument named here takes; a frame or a model is counted from 0.\n\n${listed.values.join('\n')}`,
    ...listed.text,
    `## Settings

What a plugin is made with: \`createMount([Parts, MolViewSpec], { config: { history: { limit: 5 } } })\`, or a spec's \`config\`.\n\n${await settings(root)}`,
    `### Behaviors

What it does on its own, changed while it runs: \`plugin.behaviors.update(id, params)\`, \`setEnabled(id, false)\`.\n\n${listed.behaviors.join('\n')}`,
  ].join('\n\n')}\n`;
  return { text, commands: listed.ids };
}
