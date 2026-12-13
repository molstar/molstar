/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A stylesheet's text written for jsdom: jsdom's parser refuses a nested rule whose selector does not begin with `&`
// (`[data-x] > &`, `.a:hover &`: valid CSS nesting that browsers read) and applies no rule inside an `@layer`. The text
// returned has every nested rule written flat (its selector resolved against its parents', a nested at-rule wrapping
// the rule it sits in) and every layer unwrapped, so the computed styles hold every rule the browser applies. The rules of a layer
// come in the order the sheet's `@layer a, b;` statement gives (the later layer wins at equal specificity, whatever the
// order the sheet's pieces were registered in), the unlayered rules last. Pure and dependency free: the test setup loads it for every file.
// Its canary, over the setup's hook: `_test/sheets-canary.test.ts` (dom § Tests).

interface Block {
  readonly prelude: string;
  /** The declarations before, between and after the nested blocks. */
  readonly declarations: string;
  readonly children: Block[];
}

/** The text without its comments: those inside a string are text. */
function stripComments(text: string): string {
  let out = '';
  let quote = '';
  for (let i = 0; i < text.length; i++) {
    const ch = text[i];
    if (quote) {
      out += ch;
      if (ch === '\\' && i + 1 < text.length) out += text[++i];
      else if (ch === quote) quote = '';
    } else if (ch === '/' && text[i + 1] === '*') {
      const end = text.indexOf('*/', i + 2);
      i = end < 0 ? text.length : end + 1;
    } else {
      if (ch === '"' || ch === "'") quote = ch;
      out += ch;
    }
  }
  return out;
}

/** The blocks of a CSS text, and the declarations (statements) outside them; braces inside a string open nothing. */
function parse(text: string): { declarations: string; children: Block[] } {
  const source = stripComments(text);
  let at = 0;
  const level = (): { declarations: string; children: Block[] } => {
    let declarations = '';
    const children: Block[] = [];
    let start = at;
    let quote = '';
    while (at < source.length) {
      const ch = source[at];
      if (quote) {
        if (ch === '\\') at++;
        else if (ch === quote) quote = '';
        at++;
      } else if (ch === '"' || ch === "'") {
        quote = ch;
        at++;
      } else if (ch === '{') {
        const prelude = source.slice(start, at).trim();
        at++;
        children.push({ prelude, ...level() });
        start = at;
      } else if (ch === '}') {
        declarations += source.slice(start, at);
        at++;
        return { declarations, children };
      } else if (ch === ';') {
        declarations += source.slice(start, at + 1);
        at++;
        start = at;
      } else at++;
    }
    declarations += source.slice(start);
    return { declarations, children };
  };
  return level();
}

/** A selector list's members: split at the commas outside parentheses, brackets and strings. */
function splitList(list: string): string[] {
  const out: string[] = [];
  let depth = 0;
  let quote = '';
  let start = 0;
  for (let i = 0; i < list.length; i++) {
    const ch = list[i];
    if (quote) {
      if (ch === '\\') i++;
      else if (ch === quote) quote = '';
    } else if (ch === '"' || ch === "'") quote = ch;
    else if (ch === '(' || ch === '[') depth++;
    else if (ch === ')' || ch === ']') depth--;
    else if (ch === ',' && depth === 0) {
      out.push(list.slice(start, i).trim());
      start = i + 1;
    }
  }
  out.push(list.slice(start).trim());
  return out.filter(Boolean);
}

/** The selectors as one parent: a list is `:is(list)`, which takes the specificity of its most specific member. */
const asParent = (selectors: readonly string[]): string =>
  selectors.length > 1 ? `:is(${selectors.join(', ')})` : selectors[0];

/** Whether a selector has a combinator outside parentheses, brackets and strings: more than one compound. */
function isComplex(selector: string): boolean {
  let depth = 0;
  let quote = '';
  for (let i = 0; i < selector.length; i++) {
    const ch = selector[i];
    if (quote) {
      if (ch === '\\') i++;
      else if (ch === quote) quote = '';
    } else if (ch === '"' || ch === "'") quote = ch;
    else if (ch === '(' || ch === '[') depth++;
    else if (ch === ')' || ch === ']') depth--;
    else if (depth === 0 && /[\s>+~]/.test(ch)) return true;
  }
  return false;
}

/**
 * A nested selector against its parent: a leading `&` is the parent itself (`&:hover` is the parent's last compound
 * with `:hover`); any other `&` (outside a string) stands for the element the parent matches: the parent where it is a
 * compound and begins one (`.x &`), else `:is(parent)` (`& + &` under `.p .a` is `.p .a + :is(.p .a)`, `.x&` under
 * `div` is `.x:is(div)`); no `&` is a descendant (a leading combinator is its own).
 */
function resolveOne(parent: string, selector: string): string {
  let out = '';
  let quote = '';
  let used = false;
  for (let i = 0; i < selector.length; i++) {
    const ch = selector[i];
    if (quote) {
      out += ch;
      if (ch === '\\' && i + 1 < selector.length) out += selector[++i];
      else if (ch === quote) quote = '';
    } else if (ch === '"' || ch === "'") {
      quote = ch;
      out += ch;
    } else if (ch === '&') {
      used = true;
      const begins = i === 0 || /[\s>+~(,]/.test(selector[i - 1]);
      out += i === 0 || (begins && !isComplex(parent)) ? parent : `:is(${parent})`;
    } else out += ch;
  }
  return used ? out : `${parent} ${selector}`;
}

function resolve(parent: string | undefined, list: string): string[] {
  const own = splitList(list);
  return parent === undefined ? own : own.map((selector) => resolveOne(parent, selector));
}

const Verbatim = /^@(?:keyframes|-webkit-keyframes|font-face|property|counter-style|font-feature-values|page)\b/i;

function verbatim(b: Block): string {
  const inner = b.children.map((c) => `${c.prelude} {${c.declarations.trim()}}`).join('\n');
  return `${b.prelude} {${[b.declarations.trim(), inner].filter(Boolean).join('\n')}}`;
}

/** The rules written so far by layer ('' for no layer), in the order each layer was first met. */
type Sink = Map<string, string[]>;
const lines = (sink: Sink, layer: string): string[] => {
  let l = sink.get(layer);
  if (!l) sink.set(layer, (l = []));
  return l;
};

let anonymous = 0;

function write(blocks: readonly Block[], parent: string | undefined, layer: string, sink: Sink) {
  for (const b of blocks) {
    if (b.prelude.startsWith('@layer')) {
      const name = b.prelude.slice('@layer'.length).trim() || `\0${anonymous++}`;
      const own = b.declarations.trim();
      const full = layer ? `${layer}.${name}` : name;
      if (parent && own) lines(sink, full).push(`${parent} {${own}}`);
      write(b.children, parent, full, sink);
    } else if (Verbatim.test(b.prelude)) lines(sink, layer).push(verbatim(b));
    else if (b.prelude.startsWith('@')) {
      const inner: Sink = new Map();
      const own = b.declarations.trim();
      if (parent && own) lines(inner, layer).push(`${parent} {${own}}`);
      write(b.children, parent, layer, inner);
      for (const [l, rules] of inner) if (rules.length) lines(sink, l).push(`${b.prelude} {\n${rules.join('\n')}\n}`);
    } else {
      const selectors = resolve(parent, b.prelude);
      const own = b.declarations.trim();
      if (own) lines(sink, layer).push(`${selectors.join(', ')} {${own}}`);
      write(b.children, asParent(selectors), layer, sink);
    }
  }
}

/** The stylesheet text with its nesting written flat and its layers unwrapped, in their order. */
export function flattenSheet(text: string): string {
  const root = parse(text);
  const sink: Sink = new Map();
  write(root.children, undefined, '', sink);
  const declared: string[] = [];
  for (const m of root.declarations.matchAll(/@layer\s+([^;{]+);/g))
    for (const name of splitList(m[1])) if (!declared.includes(name)) declared.push(name);
  const order = [...declared, ...[...sink.keys()].filter((k) => k && !declared.includes(k)), ''];
  return order.flatMap((l) => sink.get(l) ?? []).join('\n');
}
