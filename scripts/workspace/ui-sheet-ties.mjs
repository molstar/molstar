/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The ties between two sheets (styles §9, in `packages/ui/core`): two rules of different sheets that can match one element, set one property to
// different values, and have one layer and one specificity. The later sheet wins then, and which is later is whichever
// part the page loaded last, so the look would depend on the imports. A test keeps the library without any
// (`_test/ui-sheet-ties.test.mjs`).
//
// That two rules can match one element is read from the selectors and the sources (every `class`, and what a component
// passes on to its outermost element):
// - both subjects name one class (a sheet that styles another part's class), or one element is given both;
// - a subject that names no class (`.list > *`, `.bar [data-row]`) takes the elements the sources put there, or, where
//   the content is given from outside, any part's outermost element; its attributes are ones the source writes.
//
// Not seen: a class or an attribute set by script (`className`, `setAttribute`); an ancestor's part of a selector (a
// pair no page can have is reported all the same: `Apart` says why it cannot); two rules that both name no class and
// reach their elements as descendants (`.a th`, `.b th`); a pair whose conditions (`@container`) exclude each other is
// reported; a sheet written in a script (`defineStyles` with its rules inline, in the Struct* viewer and the console):
// only `.css` files are read.
//
// Usage: node scripts/workspace/ui-sheet-ties.mjs

import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import ts from '@typescript/typescript6';
import { compile, cssPackage, Features, transform } from '../../packages/ui/core/scripts/css.mjs';

/** Longhands by shorthand, for the properties that overlap under two names. */
const sides = (p, s = '') => ['top', 'right', 'bottom', 'left'].map((x) => `${p}-${x}${s}`);
const logical = {
  inline: ['left', 'right'],
  block: ['top', 'bottom'],
  'inline-start': ['left'],
  'inline-end': ['right'],
  'block-start': ['top'],
  'block-end': ['bottom'],
};
const Longhands = {
  padding: sides('padding'),
  margin: sides('margin'),
  inset: ['top', 'right', 'bottom', 'left'],
  overflow: ['overflow-x', 'overflow-y'],
  gap: ['row-gap', 'column-gap'],
  flex: ['flex-grow', 'flex-shrink', 'flex-basis'],
  'flex-flow': ['flex-direction', 'flex-wrap'],
  background: ['background-color', 'background-image', 'background-size', 'background-position', 'background-repeat'],
  font: ['font-size', 'font-family', 'font-weight', 'font-style', 'line-height', 'font-variant-numeric'],
  'border-radius': ['top-left', 'top-right', 'bottom-right', 'bottom-left'].map((x) => `border-${x}-radius`),
  animation: ['name', 'duration', 'delay', 'timing-function', 'iteration-count', 'fill-mode'].map(
    (x) => `animation-${x}`,
  ),
  transition: ['property', 'duration', 'delay', 'timing-function'].map((x) => `transition-${x}`),
  mask: ['mask-image', 'mask-size', 'mask-position', 'mask-repeat'],
  'list-style': ['list-style-type', 'list-style-position', 'list-style-image'],
  outline: ['outline-width', 'outline-style', 'outline-color'],
  container: ['container-name', 'container-type'],
  'grid-column': ['grid-column-start', 'grid-column-end'],
  'grid-row': ['grid-row-start', 'grid-row-end'],
  'grid-area': ['grid-column-start', 'grid-column-end', 'grid-row-start', 'grid-row-end'],
  'grid-template': ['grid-template-columns', 'grid-template-rows', 'grid-template-areas'],
  'place-items': ['align-items', 'justify-items'],
  'place-content': ['align-content', 'justify-content'],
  'place-self': ['align-self', 'justify-self'],
  'text-decoration': ['text-decoration-line', 'text-decoration-style', 'text-decoration-color'],
  border: ['width', 'style', 'color'].flatMap((x) => sides('border', `-${x}`)),
};
for (const x of ['width', 'style', 'color']) Longhands[`border-${x}`] = sides('border', `-${x}`);
for (const s of ['top', 'right', 'bottom', 'left'])
  Longhands[`border-${s}`] = ['width', 'style', 'color'].map((x) => `border-${s}-${x}`);
for (const [l, of] of Object.entries(logical)) {
  for (const p of ['padding', 'margin']) Longhands[`${p}-${l}`] = of.map((s) => `${p}-${s}`);
  Longhands[`inset-${l}`] = of;
  Longhands[`border-${l}`] = of.flatMap((s) => Longhands[`border-${s}`]);
}
Object.assign(Longhands, {
  'inline-size': ['width'],
  'block-size': ['height'],
  'min-inline-size': ['min-width'],
  'min-block-size': ['min-height'],
  'max-inline-size': ['max-width'],
  'max-block-size': ['max-height'],
});
const longhands = (p) => Longhands[p] ?? [p];

const add = (a, b) => a.map((x, i) => x + b[i]);
const maxOf = (all) => all.reduce((a, b) => ((a[0] - b[0] || a[1] - b[1] || a[2] - b[2]) >= 0 ? a : b), [0, 0, 0]);

/** A selector's specificity (Selectors 4), of lightningcss's parts. */
export function specificity(selector) {
  let s = [0, 0, 0];
  for (const c of selector) {
    if (c.type === 'id') s = add(s, [1, 0, 0]);
    else if (c.type === 'class' || c.type === 'attribute') s = add(s, [0, 1, 0]);
    else if (c.type === 'type') s = add(s, [0, 0, 1]);
    else if (c.type === 'pseudo-element') s = add(s, [0, 0, 1]);
    else if (c.type === 'pseudo-class') {
      if (c.kind === 'where') continue;
      if (c.kind === 'is' || c.kind === 'not' || c.kind === 'has' || c.kind === 'any')
        s = add(s, maxOf(c.selectors.map(specificity)));
      else s = add(s, add([0, 1, 0], c.of ? maxOf(c.of.map(specificity)) : [0, 0, 0]));
    }
  }
  return s;
}

const empty = () => ({ classes: [], tag: undefined, attributes: {}, never: [], states: [], pseudo: '' });
const attributeOf = (c) => [c.name, c.operation?.operator === 'equal' ? c.operation.value : undefined];

/** The classes a parent is known by (one of them), where its selector always names one. */
const parentsOf = (selector) => {
  const of = subjects(selector).map((w) => w.classes[0]);
  return of.every(Boolean) ? [...new Set(of)] : undefined;
};

/** What an element must be to be a selector's subject: one for each way its `:is()`s and `:where()`s can be met. */
export function subjects(selector) {
  const last = selector.findLastIndex((c) => c.type === 'combinator' && c.value !== 'pseudo-element');
  let ways = [
    { ...empty(), parents: selector[last]?.value === 'child' ? parentsOf(selector.slice(0, last)) : undefined },
  ];
  for (const c of selector.slice(last + 1)) {
    const every = (f) => ways.forEach(f);
    if (c.type === 'class') every((w) => w.classes.push(c.name));
    else if (c.type === 'type') every((w) => (w.tag = c.name));
    else if (c.type === 'attribute') {
      const [name, value] = attributeOf(c);
      every((w) => (w.attributes[name] ??= value));
    } else if (c.type === 'pseudo-element') every((w) => (w.pseudo += `::${c.kind}`));
    else if (c.type === 'pseudo-class' && (c.kind === 'is' || c.kind === 'where')) {
      const inner = c.selectors.flatMap(subjects);
      ways = ways.flatMap((w) =>
        inner.map((i) => ({
          parents: w.parents ?? i.parents,
          classes: [...w.classes, ...i.classes],
          tag: i.tag ?? w.tag,
          attributes: { ...w.attributes, ...i.attributes },
          never: [...w.never, ...i.never],
          states: [...w.states, ...i.states],
          pseudo: w.pseudo + i.pseudo,
        })),
      );
    } else if (c.type === 'pseudo-class' && c.kind === 'not')
      // (one simple part refused: `:not(.a)`, `:not([hidden])`)
      for (const s of c.selectors.filter((x) => x.length === 1)) every((w) => w.never.push(s[0]));
    else if (c.type === 'pseudo-class') every((w) => w.states.push(c.kind));
  }
  return ways;
}

const refuses = (a, b) =>
  a.never.some(
    (n) =>
      (n.type === 'class' && b.classes.includes(n.name)) ||
      (n.type === 'type' && n.name === b.tag) ||
      (n.type === 'pseudo-class' && b.states.includes(n.kind)) ||
      (n.type === 'attribute' &&
        n.name in b.attributes &&
        [undefined, b.attributes[n.name]].includes(attributeOf(n)[1])),
  );

/** Whether nothing the two say of the element beside its classes rules the other out. */
const agree = (a, b) =>
  a.pseudo === b.pseudo &&
  (!a.tag || !b.tag || a.tag === b.tag) &&
  !refuses(a, b) &&
  !refuses(b, a) &&
  Object.entries(a.attributes).every(
    ([k, v]) => v === undefined || b.attributes[k] === undefined || b.attributes[k] === v,
  );

/** The rules of a sheet: `{ sheet, selector, layer, specificity, subjects, sets }` (`sets`: a value by longhand). */
export function rulesOf(sheet, css) {
  const flat = transform({ filename: sheet, code: Buffer.from(css), include: Features.Nesting, minify: false });
  const out = [];
  const walk = (rules, layer) => {
    for (const r of rules) {
      const v = r.value;
      if (r.type === 'layer-block') walk(v.rules, [layer, (v.name ?? []).join('.')].filter(Boolean).join('.'));
      else if (r.type === 'style') out.push(...ofStyle(v, layer));
      else if (Array.isArray(v?.rules)) walk(v.rules, layer);
    }
  };
  const text = (value) => JSON.stringify(value, (k, x) => (k === 'loc' || k === 'vendorPrefix' ? undefined : x));
  const ofStyle = (v, layer) => {
    const sets = new Map();
    for (const [list, important] of [
      [v.declarations.declarations, ''],
      [v.declarations.importantDeclarations, '!'],
    ])
      for (const d of list) {
        const name =
          d.property === 'custom' ? d.value.name : d.property === 'unparsed' ? d.value.propertyId.property : d.property;
        for (const l of longhands(name)) sets.set(important + l, { name, value: text(d.value) });
      }
    return v.selectors.map((s) => ({
      sheet,
      selector: print(s),
      layer,
      specificity: specificity(s).join(),
      subjects: subjects(s),
      sets,
    }));
  };
  transform({
    filename: sheet,
    code: flat.code,
    visitor: {
      StyleSheet(s) {
        walk(s.rules, '');
      },
    },
  });
  return out;
}

/** A selector as text, enough to find it by. */
function print(selector) {
  return selector
    .map((c) => {
      if (c.type === 'combinator')
        return { child: ' > ', descendant: ' ', 'next-sibling': ' + ', 'later-sibling': ' ~ ' }[c.value] ?? '';
      if (c.type === 'class') return `.${c.name}`;
      if (c.type === 'type') return c.name;
      if (c.type === 'universal') return '*';
      if (c.type === 'attribute') return `[${c.name}${c.operation ? `="${c.operation.value}"` : ''}]`;
      if (c.type === 'pseudo-element') return `::${c.kind}`;
      if (c.selectors) return `:${c.kind}(${c.selectors.map(print).join(', ')})`;
      return `:${c.kind ?? c.type}`;
    })
    .join('');
}

const isSource = (f) => /\.tsx?$/.test(f) && !/(?:^|\/)(?:_generated|_test|_stories|testing)\//.test(f);

/**
 * The elements the sources make, each `{ classes, attributes, tag }`, a component's outermost ones with what its callers
 * pass on (`class` where the component takes it, attributes where it spreads them), and the children of a class's
 * elements (`undefined`: put in from outside, so any part's outermost element).
 */
export function elementsOf(files) {
  /** By component name: `{ classes, open, attributes, spread, tag }` an element, `{ to, ... }` a component it returns. */
  const roots = new Map();
  const nodes = [];
  for (const { file, text, sheetOf } of files) {
    const kind = file.endsWith('x') ? ts.ScriptKind.TSX : ts.ScriptKind.TS;
    const source = ts.createSourceFile(file, text, ts.ScriptTarget.Latest, true, kind);
    /** The generated modules' classes, by the name they are imported under. */
    const modules = new Map();
    for (const s of source.statements)
      if (ts.isImportDeclaration(s) && /\.css\.js$/.test(s.moduleSpecifier.text))
        for (const e of s.importClause?.namedBindings?.elements ?? [])
          if ((e.propertyName ?? e.name).text === 'classes') modules.set(e.name.text, sheetOf(s.moduleSpecifier.text));
    const consts = new Map();
    const scan = (node) => {
      if (ts.isVariableDeclaration(node) && ts.isIdentifier(node.name) && node.initializer) {
        if (!ts.isArrowFunction(node.initializer)) consts.set(node.name.text, node.initializer);
      }
      ts.forEachChild(node, scan);
    };
    scan(source);
    const read = (node, out, seen = []) => {
      if (ts.isPropertyAccessExpression(node)) {
        const of = ts.isIdentifier(node.expression) && modules.get(node.expression.text);
        if (of) {
          if (of[node.name.text]) out.classes.add(of[node.name.text]);
          return;
        }
        if (node.name.text === 'class') out.open = true;
      } else if (ts.isIdentifier(node) && consts.has(node.text) && !seen.includes(node.text)) {
        read(consts.get(node.text), out, [...seen, node.text]);
      } else if (ts.isStringLiteralLike(node) || ts.isTemplateHead(node) || ts.isTemplateMiddleOrTemplateTail(node)) {
        for (const c of node.text.split(/\s+/)) if (/^msui-[\w-]+$/.test(c)) out.classes.add(c);
      }
      ts.forEachChild(node, (n) => read(n, out, seen));
    };
    /** The values an attribute can have, where the source writes every one out; `undefined`: any. */
    const literals = (n) => {
      if (!n) return undefined;
      if (ts.isStringLiteralLike(n)) return new Set([n.text]);
      if (ts.isJsxExpression(n) || ts.isParenthesizedExpression(n)) return literals(n.expression);
      if (ts.isIdentifier(n) && n.text === 'undefined') return new Set();
      if (!ts.isConditionalExpression(n)) return undefined;
      const [yes, no] = [literals(n.whenTrue), literals(n.whenFalse)];
      return yes && no && new Set([...yes, ...no]);
    };
    const isJsx = (n) => ts.isJsxElement(n) || ts.isJsxSelfClosingElement(n) || ts.isJsxFragment(n);
    /** The topmost elements in a piece of source, a fragment's as its own. */
    const topmost = (n, out = []) => {
      if (ts.isJsxFragment(n)) for (const c of n.children) topmost(c, out);
      else if (isJsx(n)) out.push(n);
      else ts.forEachChild(n, (c) => void topmost(c, out));
      return out;
    };
    const made = new Map();
    const describe = (n) => {
      if (made.has(n)) return made.get(n);
      const opening = ts.isJsxElement(n) ? n.openingElement : n;
      const tag = opening.tagName.getText();
      const e = { classes: new Set(), open: false, attributes: new Map(), spread: false, tag, children: [] };
      made.set(n, e);
      for (const p of opening.attributes.properties) {
        if (ts.isJsxSpreadAttribute(p)) e.spread = true;
        else if (p.name.getText() === 'class') p.initializer && read(p.initializer, e);
        else e.attributes.set(p.name.getText(), literals(p.initializer));
      }
      for (const c of ts.isJsxElement(n) ? n.children : []) {
        const inner = topmost(c);
        for (const i of inner) e.children.push(describe(i));
        if (ts.isJsxExpression(c) && c.expression && !inner.length) e.children.push(undefined);
      }
      return e;
    };
    const visit = (node, component) => {
      if (ts.isFunctionDeclaration(node) && node.name) component = node.name.text;
      if (component && ts.isReturnStatement(node) && node.expression) {
        const of = roots.get(component) ?? roots.set(component, new Set()).get(component);
        let from = node.expression;
        if (ts.isIdentifier(from) && consts.has(from.text)) from = consts.get(from.text);
        for (const n of topmost(from)) of.add(describe(n));
      }
      if (isJsx(node) && !ts.isJsxFragment(node)) nodes.push(describe(node));
      ts.forEachChild(node, (n) => visit(n, component));
    };
    visit(source);
  }
  const isComponent = (e) => /^[A-Z]/.test(e.tag);
  /** What an element of the sources is on the page: itself, or its component's outermost ones, given what it passes. */
  const real = (e, depth = 0) => {
    if (!isComponent(e)) return [e];
    if (depth > 6) return [];
    return [...(roots.get(e.tag) ?? [])]
      .flatMap((r) => real(r, depth + 1))
      .map((r) => ({
        ...r,
        classes: r.open ? new Set([...r.classes, ...e.classes]) : r.classes,
        open: r.open && e.open,
        attributes: r.spread ? new Map([...r.attributes, ...e.attributes]) : r.attributes,
        spread: r.spread && e.spread,
      }));
  };
  const all = nodes.flatMap((e) => real(e));
  const outermost = [...roots]
    .filter(([name]) => /^[A-Z]/.test(name))
    .flatMap(([, of]) => [...of].flatMap((e) => real(e)));
  // (a component not found, as `Show`, stands for its own children; an expression, for anything put in)
  const childOf = (e) => {
    if (!e) return outermost;
    if (!isComponent(e) || roots.has(e.tag)) return real(e);
    return e.children.length ? e.children.flatMap(childOf) : outermost;
  };
  const children = new Map();
  for (const e of nodes)
    if (e.children.length && !isComponent(e))
      for (const c of e.classes) {
        const of = children.get(c) ?? children.set(c, new Set()).get(c);
        for (const r of e.children.flatMap(childOf)) of.add(r);
      }
  return { all, outermost, children };
}

/** The ties among rules of different sheets, one a pair of rules. */
export function tiesOf(rules, { all = [], outermost = [], children = new Map() } = {}) {
  const has = (e, s) =>
    s.classes.every((c) => e.classes.has(c)) &&
    !s.never.some((n) => n.type === 'class' && e.classes.has(n.name)) &&
    (!s.tag || s.tag === e.tag) &&
    Object.entries(s.attributes).every(
      ([k, v]) => e.attributes.has(k) && (v === undefined || (e.attributes.get(k)?.has(v) ?? true)),
    );
  const byClass = new Map();
  for (const e of all)
    for (const c of e.classes) {
      if (!byClass.has(c)) byClass.set(c, []);
      byClass.get(c).push(e);
    }
  const withClass = (c) => byClass.get(c) ?? [];
  /** An element has one parent: two children's rules need one that both their parents' classes are on. */
  const oneParent = (a, b) =>
    !a.parents ||
    !b.parents ||
    a.parents.some((p) => b.parents.some((q) => p === q || withClass(p).some((e) => e.classes.has(q))));
  const canMeet = (a, b) => {
    if (!agree(a, b) || !oneParent(a, b)) return false;
    if (a.classes.some((c) => b.classes.includes(c))) return true;
    const both = {
      classes: [...a.classes, ...b.classes],
      tag: a.tag ?? b.tag,
      attributes: { ...a.attributes, ...b.attributes },
      never: [...a.never, ...b.never],
    };
    if (a.classes.length && b.classes.length)
      return withClass(a.classes[0]).some((e) => has(e, { ...both, tag: undefined, attributes: {} }));
    if (!a.classes.length && !b.classes.length && !a.parents && !b.parents) return false;
    const bare = a.classes.length ? b : a;
    const from = bare.parents
      ? bare.parents.flatMap((p) => [...(children.get(p) ?? outermost)])
      : both.classes.length
        ? withClass(both.classes[0])
        : all;
    return from.some((e) => has(e, both));
  };
  const by = new Map();
  for (const r of rules) {
    const key = `${r.layer}|${r.specificity}`;
    if (!by.has(key)) by.set(key, []);
    by.get(key).push(r);
  }
  const ties = [];
  for (const group of by.values())
    group.forEach((a, i) => {
      for (const b of group.slice(i + 1)) {
        if (a.sheet === b.sheet) continue;
        const both = [...a.sets.keys()].filter((p) => b.sets.has(p) && b.sets.get(p).value !== a.sets.get(p).value);
        if (!both.length || !a.subjects.some((x) => b.subjects.some((y) => canMeet(x, y)))) continue;
        ties.push({ a: `${a.sheet} ${a.selector}`, b: `${b.sheet} ${b.selector}`, properties: both });
      }
    });
  return ties;
}

/**
 * Pairs that cannot be on one page as they would have to be, which the sources do not say: `place` (a selector's start)
 * against the rules of `sheets`. One that no tie needs any more is an error.
 */
export const Apart = [
  {
    place: '.msui-stage-marks',
    sheets: ['shell/shell', 'commands/command-menu/command-menu'],
    why: "a stage's marks are drawings; the shell and the command menu are around a stage, never in its marks",
  },
  {
    place: '.msui-stage-marks',
    sheets: ['parts/logo/wordmark'],
    why: "the live wordmark is the empty stage's (`emptyMark`), a layer of its own beside the marks",
  },
  {
    place: '.msui-button-toolbar[data-strip] > button',
    sheets: ['components/playback/playback'],
    why: "an icon strip is a view's block; the playback bar holds its own buttons only",
  },
];

/** The packages whose sheets share the library's layer. */
const repo = path.resolve(path.dirname(fileURLToPath(import.meta.url)), '../..');
const Packages = [cssPackage(), cssPackage(path.join(repo, 'packages/struct/viewer'), 'struct')];

/** Every tie among the sheets of these packages (`cssPackage`s). */
export function sheetTies(packages = Packages) {
  const rules = [];
  const files = [];
  for (const pkg of packages) {
    const all = fs
      .readdirSync(pkg.srcRoot, { recursive: true, withFileTypes: true })
      .filter((e) => e.isFile())
      .map((e) => path.join(e.parentPath, e.name))
      .filter((f) => !/\/(?:_test|_stories)\//.test(f));
    const classes = new Map();
    for (const f of all.filter((x) => x.endsWith('.css'))) {
      const { out, content } = compile(f, pkg);
      const css = content.slice(content.indexOf('`', content.indexOf('defineStyles(')) + 1, content.lastIndexOf('`'));
      rules.push(...rulesOf(path.relative(pkg.srcRoot, f), css.replace(/\\([`\\$])/g, '$1')));
      classes.set(
        out,
        Object.fromEntries([...content.matchAll(/^ {2}'([^']+)': '([^']+)',$/gm)].map((m) => [m[1], m[2]])),
      );
    }
    for (const file of all.filter(isSource))
      files.push({
        file,
        text: fs.readFileSync(file, 'utf8'),
        sheetOf: (specifier) => classes.get(path.resolve(path.dirname(file), specifier.replace(/\.js$/, '.ts'))) ?? {},
      });
  }
  return tiesOf(rules, elementsOf(files));
}

/** The ties `Apart` does not explain, and its entries that explain none. */
export function unexplained(ties, apart = Apart) {
  const used = new Set();
  const explains = (e, x, y) =>
    x.slice(x.indexOf(' ') + 1).startsWith(e.place) && e.sheets.some((s) => y.startsWith(`${s}.module.css `));
  const left = ties.filter((t) => {
    const by = apart.filter((e) => explains(e, t.a, t.b) || explains(e, t.b, t.a));
    for (const e of by) used.add(e);
    return !by.length;
  });
  return { ties: left, stale: apart.filter((e) => !used.has(e)) };
}

if (process.argv[1] === fileURLToPath(import.meta.url)) {
  const { ties, stale } = unexplained(sheetTies());
  for (const t of ties) console.error(`${t.a}\n  ${t.b}\n    ${t.properties.join(', ')}`);
  for (const e of stale) console.error(`Apart explains no tie: ${e.place}`);
  if (ties.length || stale.length) process.exitCode = 1;
  else console.log('no two sheets tie');
}
