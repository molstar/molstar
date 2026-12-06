/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A stylesheet's text written for jsdom: jsdom's parser refuses a nested rule whose selector does not begin with `&`
// (`[data-x] > &`, `.a:hover &`: valid CSS nesting that browsers read) and applies no rule inside an `@layer`. The text
// returned has every nested rule written flat (its selector resolved against its parents', a nested at-rule wrapping
// the rule it sits in) and every layer unwrapped, so the computed styles hold every rule the browser applies, in source
// order (the layers' priority order is not kept). Pure and dependency free: the test setup loads it for every file.

interface Block {
  readonly prelude: string;
  /** The declarations before, between and after the nested blocks. */
  readonly declarations: string;
  readonly children: Block[];
}

/** The blocks of a CSS text, comments taken out; braces inside a string do not open a block. */
function parse(text: string): Block[] {
  const source = text.replace(/\/\*[\s\S]*?\*\//g, '');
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
  return level().children;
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
 * A nested rule's selectors against its parents': `&` is each parent, no `&` is a descendant (or the combinator's). A
 * complex parent written where `&` does not begin the selector is wrapped in `:is()`, as `&` stands for the element it
 * matches: `.a & ` under `.b .c` is `.a :is(.b .c)`, and the `.a` may be the `.b`.
 */
function resolve(parents: readonly string[] | undefined, list: string): string[] {
  const own = splitList(list);
  if (!parents) return own;
  const out: string[] = [];
  for (const parent of parents)
    for (const selector of own) {
      if (!selector.includes('&')) out.push(`${parent} ${selector}`);
      else {
        const inner = selector.startsWith('&') || !isComplex(parent) ? parent : `:is(${parent})`;
        out.push(selector.replaceAll('&', inner));
      }
    }
  return out;
}

const Verbatim = /^@(?:keyframes|-webkit-keyframes|font-face|property|counter-style|font-feature-values|page)\b/i;

function verbatim(b: Block): string {
  const inner = b.children.map((c) => `${c.prelude} {${c.declarations.trim()}}`).join('\n');
  return `${b.prelude} {${[b.declarations.trim(), inner].filter(Boolean).join('\n')}}`;
}

function write(blocks: readonly Block[], parents: readonly string[] | undefined, out: string[]) {
  for (const b of blocks) {
    if (b.prelude.startsWith('@layer')) write(b.children, parents, out);
    else if (Verbatim.test(b.prelude)) out.push(verbatim(b));
    else if (b.prelude.startsWith('@')) {
      const inner: string[] = [];
      const own = b.declarations.trim();
      if (parents && own) inner.push(`${parents.join(', ')} {${own}}`);
      write(b.children, parents, inner);
      if (inner.length) out.push(`${b.prelude} {\n${inner.join('\n')}\n}`);
    } else {
      const selectors = resolve(parents, b.prelude);
      const own = b.declarations.trim();
      if (own) out.push(`${selectors.join(', ')} {${own}}`);
      write(b.children, selectors, out);
    }
  }
}

/** The stylesheet text with its nesting written flat and its layers unwrapped. */
export function flattenSheet(text: string): string {
  const out: string[] = [];
  write(parse(text), undefined, out);
  return out.join('\n');
}
