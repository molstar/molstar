/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Types of many modules rolled into a few files that import nothing else: what a page with no npm reads, and checks
// itself against. It works on the `.d.ts` files TypeScript wrote, by vite's parser (TypeScript 7 has no compiler API
// for scripts). It fails at what it does not know (a form, a name, two of one name) and leaves nothing out quietly.

import { parseSync } from 'vite';

/** The language's and the page's names a type may use; one that is neither here nor declared is an error. */
const Globals = new Set(
  (
    'Array ReadonlyArray Promise PromiseLike Record Partial Required Readonly Pick Omit Exclude Extract NonNullable ' +
    'ReturnType Parameters InstanceType Awaited Uppercase Lowercase Capitalize Uncapitalize Map ReadonlyMap Set ' +
    'ReadonlySet WeakMap Iterable IterableIterator Iterator AsyncIterable Date Error RegExp Function Symbol ArrayLike ' +
    'ArrayBuffer ArrayBufferLike SharedArrayBuffer DataView Uint8Array Uint8ClampedArray Int8Array Uint16Array ' +
    'Int16Array Uint32Array Int32Array Float32Array Float64Array AbortSignal Blob File URL Response Request ' +
    'HTMLElement Element Document Event MouseEvent PointerEvent KeyboardEvent undefined globalThis'
  ).split(' '),
);

const Declarations = new Set([
  'VariableDeclaration',
  'FunctionDeclaration',
  'TSDeclareFunction',
  'ClassDeclaration',
  'TSInterfaceDeclaration',
  'TSTypeAliasDeclaration',
  'TSEnumDeclaration',
  'TSModuleDeclaration',
]);
/** What a declaration is of: a name can be a type and a value, and a file that needs the one is not given the other. */
const spaceOf = (d) =>
  /Interface|TypeAlias/.test(d.type) ? 'type' : /Variable|Function/.test(d.type) ? 'value' : 'both';
const nameOf = (id) => id.name ?? id.value;
const namesOf = (d) => (d.type === 'VariableDeclaration' ? d.declarations.map((v) => v.id.name) : [d.id.name]);

/** The names a scope binds: types and values apart, `both` a namespace's own. */
const within = (parent, { types = [], values = [], both = [] }) => ({
  parent,
  type: new Set([...types, ...both]),
  value: new Set([...values, ...both]),
});
const isBound = (scope, space, name) => {
  for (let s = scope; s; s = s.parent) if (s[space].has(name)) return true;
  return false;
};

/** The names `infer` gives in a conditional's `extends`. */
function inferred(node, out = []) {
  if (Array.isArray(node)) for (const n of node) inferred(n, out);
  else if (node && typeof node === 'object') {
    if (node.type === 'TSInferType') out.push(node.typeParameter.name.name);
    for (const k in node) if (!(node.type === 'TSConditionalType' && k === 'extendsType')) inferred(node[k], out);
  }
  return out;
}

/**
 * @param {object} given
 * @param {{ file: string, entry?: string, first?: string[], owns?: (id: string) => boolean, about?: string, head?: string }[]} given.outputs
 *   `entry`: a module whose exports are the file's, those of `first` first; `owns`: the declarations (`module#Name`) that
 *   go there, whoever needs them; `about`: said where another file imports it; `head`: its first lines.
 * @param {(file: string) => string | undefined} given.read
 * @param {(from: string, name: string) => string | undefined} given.resolve a module's `.d.ts`
 * @param {(file: string) => string} given.keyOf a module's name in `stops`, `renames` and `owns`
 * @param {(key: string) => string} given.fileOf the file of that name
 * @param {Record<string, { why: string, as: string, uses?: Record<string, string> }>} [given.stops] by `module#Name`,
 *   what is said in its place, `uses` the names in that by theirs; by `module`, the type of the whole module, or, with
 *   `namespace`, a declared namespace of that name in place of `import * as` of a package that is not ours
 * @param {Record<string, string>} [given.renames] by `module#Name`
 * @returns {Map<string, { text: string, exports: string[], values: string[] }>} by file; `values`: the exports a module has
 *   as it runs
 */
export function rollTypes({ outputs, read, resolve, keyOf, fileOf, stops = {}, renames = {} }) {
  const modules = new Map();
  const usedStops = new Set();
  const usedRenames = new Set();

  function load(file, by) {
    const held = modules.get(file);
    if (held) return held;
    const text = read(file);
    if (text === undefined) throw new Error(`types: no ${file}${by ? `, asked for by ${by}` : ''}`);
    const { program, comments, errors } = parseSync(file, text, { lang: 'dts' });
    if (errors.length) throw new Error(`types: ${file} does not parse: ${errors[0].message}`);
    const m = {
      file,
      text,
      comments,
      declared: new Map(),
      imported: new Map(),
      exported: new Map(),
      stars: [],
      adds: [],
      sides: [],
    };
    modules.set(file, m);
    for (const statement of program.body) readStatement(m, statement);
    return m;
  }

  function readStatement(m, statement) {
    const fail = () => {
      const line = m.text.slice(0, statement.start).split('\n').length;
      throw new Error(`types: ${statement.type} is not understood: ${m.file}:${line}`);
    };
    if (statement.type === 'ImportDeclaration') {
      if (!statement.specifiers.length) m.sides.push(statement.source.value);
      for (const s of statement.specifiers) {
        if (s.type === 'ImportDefaultSpecifier') fail();
        const name = s.type === 'ImportNamespaceSpecifier' ? '*' : nameOf(s.imported);
        m.imported.set(s.local.name, [statement.source.value, name]);
      }
      return;
    }
    if (statement.type === 'ExportAllDeclaration') {
      if (statement.exported) m.exported.set(nameOf(statement.exported), [statement.source.value, '*']);
      else m.stars.push(statement.source.value);
      return;
    }
    if (statement.type === 'ExportNamedDeclaration' && !statement.declaration) {
      for (const s of statement.specifiers)
        m.exported.set(
          nameOf(s.exported),
          statement.source ? [statement.source.value, nameOf(s.local)] : nameOf(s.local),
        );
      return;
    }
    const d = statement.type === 'ExportNamedDeclaration' ? statement.declaration : statement;
    if (!Declarations.has(d.type)) fail();
    if (d.type === 'TSModuleDeclaration' && d.id.name === 'global')
      throw new Error(`types: ${m.file} has \`declare global\`, which is not rolled in`);
    if (d.type === 'TSModuleDeclaration' && d.id.type !== 'Identifier') {
      if (d.id.type !== 'Literal') fail();
      m.adds.push(d);
      return;
    }
    for (const name of namesOf(d)) {
      if (!m.declared.has(name)) m.declared.set(name, []);
      m.declared.get(name).push({ d, from: statement.start });
      if (statement !== d) m.exported.set(name, name);
    }
  }

  const target = (from, name) => {
    const file = resolve(from, name);
    if (!file) throw new Error(`types: "${name}", imported by ${from}, cannot be rolled in: add a stop`);
    return file;
  };

  /** What a module exports as `name`: `{ file, name }`, `name` '*' a whole module; none: nothing. */
  function exportOf(file, name, by, seen = new Set()) {
    if (seen.has(file)) return;
    seen.add(file);
    const m = load(file, by);
    const e = m.exported.get(name);
    if (typeof e === 'string') return local(m, e);
    if (e) return e[1] === '*' ? { file: target(file, e[0]), name: '*' } : exported(target(file, e[0]), e[1], file);
    for (const star of m.stars) {
      const found = exportOf(target(file, star), name, file, seen);
      if (found) return found;
    }
  }
  function exported(file, name, by) {
    const found = exportOf(file, name, by);
    if (!found) throw new Error(`types: ${file} exports no ${name}, which ${by} asks for`);
    return found;
  }
  /** What `name` is in a module; none: neither declared nor imported there. */
  function local(m, name) {
    if (m.declared.has(name)) return { file: m.file, name };
    const i = m.imported.get(name);
    if (!i) return;
    const file = target(m.file, i[0]);
    return i[1] === '*' ? { file, name: '*' } : exported(file, i[1], m.file);
  }

  const namespaceOf = (ref) => (ref.name === '*' ? stops[keyOf(ref.file)]?.namespace : undefined);
  const idOf = (ref) => (ref.name === '*' ? keyOf(ref.file) : `${keyOf(ref.file)}#${ref.name}`);
  const taken = new Map(); // by id
  const names = new Map(); // final name -> id
  const queue = []; // whose text is to be made, again when a type is asked for as a value too

  /** Has it taken for `by` (an id or a file), as a type, a value or both, and gives its name in the files. */
  function take(ref, by, space) {
    if (ref.name === '*' && !namespaceOf(ref)) {
      const key = keyOf(ref.file);
      if (!stops[key]) throw new Error(`types: ${by} has a whole module, ${key}: add a stop`);
      usedStops.add(key);
      for (const [name, of] of Object.entries(stops[key].uses ?? {})) takeNamed(name, of, by);
      // (in TypeScript's four spaces a step, as the text it goes into)
      return stops[key].as.replace(/^(?: {2})+/gm, (x) => x + x);
    }
    const id = idOf(ref);
    taken.get(by)?.needs.add(id);
    const held = taken.get(id);
    if (held) {
      if (held.space !== 'both' && held.space !== space) {
        held.space = 'both';
        queue.push(held);
      }
      return held.name;
    }
    const name = renames[id] ?? namespaceOf(ref) ?? ref.name;
    if (renames[id]) usedRenames.add(id);
    if (names.has(name)) throw new Error(`types: two of the name ${name}: ${names.get(name)} and ${id}: add a rename`);
    if (Globals.has(name)) throw new Error(`types: ${id} has a name of the language's: add a rename`);
    names.set(name, id);
    const one = { ref, id, name, by, space, needs: new Set(), text: '' };
    taken.set(id, one);
    queue.push(one);
    return name;
  }
  /** A name a stop's text uses. */
  function takeNamed(name, of, by) {
    const [key, what] = of.split('#');
    const found = exportOf(fileOf(key), what, `the stop of ${by}`);
    if (!found) throw new Error(`types: the stop of ${by} uses ${of}, which is not there`);
    if (take(found, by, 'type') !== name)
      throw new Error(`types: the stop of ${by} uses ${of} as ${name}, not its name`);
  }

  function textOf({ ref, id, name, space }) {
    const stop = stops[id];
    if (stop) {
      usedStops.add(id);
      for (const [n, of] of Object.entries(stop.uses ?? {})) takeNamed(n, of, id);
      return stop.as.trim();
    }
    const m = load(ref.file);
    const wanted = m.declared
      .get(ref.name)
      .filter(({ d }) => space === 'both' || spaceOf(d) === 'both' || spaceOf(d) === space);
    if (!wanted.length) throw new Error(`types: ${id} is no ${space}`);
    return wanted
      .map(({ d, from }) => {
        if (namesOf(d).length > 1) throw new Error(`types: ${id} is declared with others in one statement`);
        const edits = [];
        const edit = (start, end, text) => edits.push([start, end, text]);
        if (name !== ref.name) {
          const { start } = d.type === 'VariableDeclaration' ? d.declarations[0].id : d.id;
          edit(start, start + ref.name.length, name);
        }
        follow(d, m, id, edit);
        let text = m.text.slice(d.start, d.end);
        for (const [start, end, by] of edits.sort((a, b) => b[0] - a[0]))
          text = text.slice(0, start - d.start) + by + text.slice(end - d.start);
        // (two spaces a step, not TypeScript's four)
        return (comment(m, from) + text).replace(/^(?: {4})+/gm, (x) => x.slice(x.length / 2));
      })
      .join('\n');
  }

  /** The doc comment that ends where a statement starts; a file's header is none. */
  function comment(m, at) {
    const c = m.comments.findLast((x) => x.end <= at);
    if (!c || c.type !== 'Block' || !c.value.startsWith('*') || m.text.slice(c.end, at).trim()) return '';
    return /Copyright|@jsxImportSource/.test(c.value) ? '' : `${m.text.slice(c.start, c.end)}\n`;
  }

  /** Has all that a declaration names taken, and its names edited to theirs in the files. */
  function follow(root, m, id, edit) {
    const refer = (node, scope, space) => {
      if (isBound(scope, space, node.name)) return;
      const found = local(m, node.name);
      if (found?.name === '*' && !namespaceOf(found)) throw new Error(`types: ${id} has a whole module, ${node.name}`);
      if (!found) {
        if (Globals.has(node.name)) return;
        throw new Error(`types: ${node.name}, in ${id}, is declared nowhere`);
      }
      const name = take(found, id, space);
      if (isBound(scope, space, name)) throw new Error(`types: ${name} is another's in ${id}: add a rename`);
      if (name !== node.name) edit(node.start, node.start + node.name.length, name);
    };
    /** `A`, `A.B`, as a type or a value. */
    const entity = (node, scope, space) => {
      if (node.type === 'Identifier') return refer(node, scope, space);
      if (node.type === 'ThisExpression') return;
      if (node.type === 'TSImportType') return importType(node, scope, space);
      const isMember = node.type === 'MemberExpression';
      if ((!isMember && node.type !== 'TSQualifiedName') || node.computed)
        throw new Error(`types: ${node.type}, in ${id}, is not understood`);
      const [left, right] = isMember ? [node.object, node.property] : [node.left, node.right];
      if (left.type === 'Identifier' && !isBound(scope, space, left.name)) {
        const found = local(m, left.name);
        if (found?.name === '*' && !namespaceOf(found))
          return edit(node.start, node.end, take(exported(found.file, right.name, m.file), id, space));
      }
      entity(left, scope, space);
    };
    const importType = (node, scope, space = 'type') => {
      visit(node.typeArguments, scope);
      const file = target(m.file, node.source.value);
      const path = [];
      for (let q = node.qualifier; q; q = q.left) path.unshift(q.type === 'TSQualifiedName' ? q.right : q);
      if (!path.length) {
        // `typeof import('…')`: the type is the module's, and not its `typeof`
        const isTypeof = /typeof\s+$/.exec(m.text.slice(0, node.start));
        return edit(isTypeof ? isTypeof.index : node.start, node.end, take({ file, name: '*' }, id, space));
      }
      let found = exported(file, path[0].name, m.file);
      let end = path[0].end;
      if (found.name === '*' && path[1]) {
        found = exported(found.file, path[1].name, m.file);
        end = path[1].end;
      }
      edit(node.start, end, take(found, id, space));
    };
    const namespace = (node, scope) => {
      const body = node.body.body.map((s) => (s.type === 'ExportNamedDeclaration' && s.declaration) || s);
      const own = body.filter((d) => d.type !== 'ExportNamedDeclaration');
      const wrong = own.find((d) => !Declarations.has(d.type));
      if (wrong) throw new Error(`types: ${wrong.type}, in the namespace ${id}, is not understood`);
      const both = own.flatMap(namesOf);
      for (const x of body.flatMap((s) => (s.type === 'ExportNamedDeclaration' ? s.specifiers : [])))
        if (!both.includes(nameOf(x.local)))
          throw new Error(`types: the namespace ${id} exports ${nameOf(x.local)}, not its own`);
      visit(own, within(scope, { both }));
    };
    const conditional = (node, scope) => {
      visit(node.checkType, scope);
      const inner = within(scope, { types: inferred(node.extendsType) });
      visit(node.extendsType, inner);
      visit(node.trueType, inner);
      visit(node.falseType, scope);
    };
    const visit = (node, outer) => {
      if (Array.isArray(node)) {
        for (const n of node) visit(n, outer);
        return;
      }
      if (!node || typeof node !== 'object') return;
      let scope = outer;
      if (node.typeParameters?.params)
        scope = within(scope, { types: node.typeParameters.params.map((p) => p.name.name) });
      if (Array.isArray(node.params) && !node.type.startsWith('TSTypeParameter'))
        scope = within(scope, { values: node.params.map((p) => (p.argument ?? p.parameter ?? p).name) });
      const rest = (...but) => {
        for (const k in node) if (k !== 'type' && !but.includes(k)) visit(node[k], scope);
      };
      switch (node.type) {
        case 'Identifier': // a parameter, a declared name: its type alone
          return visit(node.typeAnnotation, scope);
        case 'TSTypeReference':
          entity(node.typeName, scope, 'type');
          return visit(node.typeArguments, scope);
        case 'TSTypeQuery':
          entity(node.exprName, scope, 'value');
          return visit(node.typeArguments, scope);
        case 'TSInterfaceHeritage':
        case 'TSClassImplements':
          entity(node.expression, scope, 'type');
          return visit(node.typeArguments, scope);
        case 'TSImportType':
          return importType(node, scope);
        case 'TSConditionalType':
          return conditional(node, scope);
        case 'TSModuleDeclaration':
          return namespace(node, scope);
        case 'TSMappedType':
          visit(node.constraint, scope);
          scope = within(scope, { types: [nameOf(node.key)] });
          return rest('key', 'constraint');
        case 'TSTypePredicate':
          return visit(node.typeAnnotation, scope);
        case 'TSNamedTupleMember':
          return visit(node.elementType, scope);
        case 'TSTypeParameter':
          return rest('name');
        case 'ClassDeclaration':
          if (node.superClass) entity(node.superClass, scope, 'value');
          return rest('id', 'superClass');
        case 'TSEnumDeclaration':
          return;
        case 'MemberExpression':
          return entity(node, scope, 'value');
      }
      if (node.key && typeof node.key === 'object') {
        if (node.computed) entity(node.key, scope, 'value');
        return rest('key');
      }
      rest();
    };
    visit(root, undefined);
  }

  // each file's exports, then all they need
  const files = outputs.map((o) => ({ ...o, exports: new Map() }));
  const exportsOf = (file, by, seen = new Set()) => {
    if (seen.has(file)) return [];
    seen.add(file);
    const m = load(file, by);
    return [...m.exported.keys(), ...m.stars.flatMap((s) => exportsOf(target(file, s), file, seen))];
  };
  for (const o of files)
    for (const name of o.entry ? new Set([...(o.first ?? []), ...exportsOf(o.entry, o.file)]) : []) {
      const found = exported(o.entry, name, o.file);
      if (found.name === '*') throw new Error(`types: ${o.file} exports a whole module as ${name}`);
      o.exports.set(name, idOf(found));
      take(found, o.file, 'both');
    }
  for (let one = queue.shift(); one; one = queue.shift())
    try {
      one.text = textOf(one);
    } catch (e) {
      const way = [];
      for (let id = one.id; id; id = taken.get(id)?.by) way.push(id);
      throw new Error(`${e.message}\n  reached by ${way.join(' < ')}`);
    }

  // a module that adds to a type that is here would be left out
  // (one brought in for that alone too: a Map gives those added while it is gone through)
  for (const m of modules.values()) {
    for (const name of m.sides) {
      const side = resolve(m.file, name);
      if (side) load(side, m.file);
    }
    for (const d of m.adds) {
      const file = resolve(m.file, d.id.value);
      const adds = d.body.body.map((s) => s.declaration ?? s).filter((x) => Declarations.has(x.type));
      for (const name of adds.flatMap(namesOf)) {
        const found = file && modules.has(file) && exportOf(file, name);
        if (found && taken.has(idOf(found)) && !stops[idOf(found)])
          throw new Error(`types: ${m.file} adds to ${idOf(found)} by declare module, which is not rolled in`);
      }
    }
  }
  for (const k of Object.keys(stops))
    if (!usedStops.has(k)) throw new Error(`types: the stop ${k} is reached by nothing`);
  for (const k of Object.keys(renames))
    if (!usedRenames.has(k)) throw new Error(`types: the rename ${k} is of nothing`);

  // each goes to the file that owns it, else to the first
  for (const one of taken.values()) one.home = files.find((o) => o.owns?.(one.id)) ?? files.find((o) => o.entry);
  return new Map(files.map((o) => [o.file, { text: write(o), exports: [...o.exports.keys()], values: valuesOf(o) }]));

  function valuesOf(o) {
    return [...o.exports].flatMap(([as, id]) => {
      const { ref } = taken.get(id);
      return load(ref.file)
        .declared.get(ref.name)
        .some(({ d }) => spaceOf(d) !== 'type')
        ? [as]
        : [];
    });
  }

  function write(o) {
    const own = [...taken.values()].filter((one) => one.home === o);
    const exports = [...o.exports].map(([as, id]) => ({ as, one: taken.get(id) }));
    const spec = ({ as, one }) => (as === one.name ? as : `${one.name} as ${as}`);
    const imports = files.flatMap((x) => {
      if (x === o) return [];
      const from = `'./${x.file.replace(/\.d\.ts$/, '.js')}'`;
      const types = [...new Set(own.flatMap((one) => [...one.needs]))]
        .map((id) => taken.get(id))
        .filter((n) => n.home === x);
      const passed = exports.filter(({ one }) => one.home === x);
      if (!types.length && !passed.length) return [];
      return [
        ...(x.about ? [`// ${x.about}`] : []),
        ...(types.length ? [`import type { ${types.map((t) => t.name).join(', ')} } from ${from};`] : []),
        ...(passed.length ? [`export { ${passed.map(spec).join(', ')} } from ${from};`] : []),
        '',
      ];
    });
    // `export` where it is one by its own name, or another file asks for it
    const inline = new Set([
      ...exports.filter(({ as, one }) => as === one.name).map(({ one }) => one),
      ...[...taken.values()].filter((x) => x.home !== o).flatMap((x) => [...x.needs].map((id) => taken.get(id))),
      ...files.filter((x) => x !== o).flatMap((x) => [...x.exports.values()].map((id) => taken.get(id))),
    ]);
    const body = own.map((one) =>
      inline.has(one) ? one.text.replace(/^(?=(?:declare |interface |type |abstract |enum ))/gm, 'export ') : one.text,
    );
    const named = exports.filter(({ one }) => one.home === o && !inline.has(one));
    // (without one, every declaration of a `.d.ts` is an export)
    const last = named.length
      ? [`export { ${named.map(spec).join(', ')} };`]
      : own.some((one) => !inline.has(one))
        ? ['export {};']
        : [];
    return `${[...(o.head ? [`${o.head.trim()}\n`] : []), ...(imports.length ? [imports.join('\n')] : []), body.join('\n\n'), ...last.map((l) => `\n${l}`)].join('\n')}\n`;
  }
}
