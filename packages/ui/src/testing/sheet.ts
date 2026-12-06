/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A generated style module's CSS as jsdom can apply it. jsdom applies no rule inside an `@layer` (the generated modules
// wrap theirs in one) and refuses a sheet holding a nested rule whose selector does not begin with `&` (printing "Could
// not parse CSS stylesheet"). So a test that asks `getComputedStyle` what a rule sets reads the module's CSS here: out of
// its layer, each rule's own declarations kept and its nested rules left out; an at-rule (`@media`, `@supports`) kept
// with its rules read the same way. A test that needs a nested rule's effect reads it from the source instead. jsdom lays
// out nothing: a size, a scroll or a hit is not computed.

import { readFileSync } from 'node:fs';

interface Block {
  readonly prelude: string;
  /** The declarations before, between and after the nested blocks. */
  readonly declarations: string;
  readonly children: Block[];
}

/** The blocks of a CSS text, comments and the template's escapes taken out. */
function parse(text: string): { declarations: string; children: Block[] } {
  const source = text.replace(/\/\*[\s\S]*?\*\//g, '');
  let at = 0;
  const level = (): { declarations: string; children: Block[] } => {
    let declarations = '';
    const children: Block[] = [];
    let start = at;
    while (at < source.length) {
      const ch = source[at];
      if (ch === '{') {
        const prelude = source.slice(start, at).trim();
        at++;
        const inner = level();
        children.push({ prelude, ...inner });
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

function write(blocks: readonly Block[]): string {
  const out: string[] = [];
  for (const b of blocks) {
    if (b.prelude.startsWith('@layer')) out.push(write(b.children));
    else if (b.prelude.startsWith('@')) out.push(`${b.prelude} {\n${write(b.children)}\n}`);
    else out.push(`${b.prelude} {${b.declarations.trim()}}`);
  }
  return out.join('\n');
}

/** The CSS a generated module (`_generated/x.css.ts`) registers: the text of its template literal. */
export function generatedCss(modulePath: string): string {
  const text = readFileSync(modulePath, 'utf8');
  const open = text.indexOf('`', text.indexOf('defineStyles('));
  const close = text.lastIndexOf('`');
  if (open < 0 || close <= open) throw new Error(`${modulePath}: no CSS template in the module`);
  return text.slice(open + 1, close).replace(/\\([`\\$])/g, '$1');
}

/** A generated module's CSS as jsdom applies it: its layer unwrapped, its nested rules left out. */
export function jsdomSheetText(modulePath: string): string {
  return write(parse(generatedCss(modulePath)).children);
}

/** Puts a generated module's CSS in the document as jsdom applies it (`jsdomSheetText`); returns its removal. */
export function applyGeneratedSheet(modulePath: string): () => void {
  const style = document.createElement('style');
  style.textContent = jsdomSheetText(modulePath);
  document.head.append(style);
  return () => style.remove();
}
