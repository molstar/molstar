/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The string literals of a script, in order: what it names word for word. Not a parser: comments, regular expressions
// and templates are told from strings, and where a guess is wrong (text between JSX tags) only that line is misread.

export interface Literal {
  readonly text: string;
  /** Of the literal with its quotes. */
  readonly start: number;
  readonly end: number;
}

const Escapes: Readonly<Record<string, string>> = { n: '\n', r: '\r', t: '\t', b: '\b', f: '\f', v: '\v', '0': '\0' };
const plain = (raw: string) =>
  raw.includes('\\')
    ? raw.replace(/\\(?:u\{([0-9a-f]+)\}|u([0-9a-f]{4})|x([0-9a-f]{2})|\r?\n|([\s\S]))/gi, (_, a, b, c, d) => {
        const code = a ?? b ?? c;
        if (code !== undefined)
          return Number.parseInt(code, 16) <= 0x10ffff ? String.fromCodePoint(Number.parseInt(code, 16)) : '';
        return d === undefined ? '' : (Escapes[d] ?? d);
      })
    : raw;

/** The strings and the templates with nothing put in them. */
export function literalsOf(code: string): Literal[] {
  const found: Literal[] = [];
  const add = (start: number, end: number) => found.push({ text: plain(code.slice(start + 1, end - 1)), start, end });
  /** Whether a `/` at `i` begins a regular expression: nothing to divide is before it. */
  const isPattern = (i: number) => {
    const before = code.slice(Math.max(0, i - 24), i).trimEnd();
    return (
      before === '' || /[(,=:[!&|?{};+*%~^<>-]$/.test(before) || /\b(?:return|typeof|case|in|of|void)$/.test(before)
    );
  };
  /** Reads on from `i`; in a template's `${`, to after its `}`. */
  const scan = (i: number, isInTemplate: boolean): number => {
    let depth = 0;
    while (i < code.length) {
      const c = code[i];
      if (c === '/' && code[i + 1] === '/') {
        const end = code.indexOf('\n', i);
        i = end < 0 ? code.length : end;
      } else if (c === '/' && code[i + 1] === '*') {
        const end = code.indexOf('*/', i + 2);
        i = end < 0 ? code.length : end + 2;
      } else if (c === '"' || c === "'") {
        let j = i + 1;
        while (j < code.length && code[j] !== c && code[j] !== '\n') j += code[j] === '\\' ? 2 : 1;
        if (code[j] === c) {
          add(i, j + 1);
          i = j + 1;
        } else i++;
      } else if (c === '`') {
        const start = i++;
        let isWhole = true;
        while (i < code.length && code[i] !== '`') {
          if (code[i] === '\\') i += 2;
          else if (code[i] === '$' && code[i + 1] === '{') {
            isWhole = false;
            i = scan(i + 2, true);
          } else i++;
        }
        i++;
        if (isWhole && i <= code.length) add(start, i);
      } else if (c === '/' && isPattern(i)) {
        let j = i + 1;
        let isInClass = false;
        while (j < code.length && code[j] !== '\n' && (isInClass || code[j] !== '/')) {
          if (code[j] === '[') isInClass = true;
          else if (code[j] === ']') isInClass = false;
          j += code[j] === '\\' ? 2 : 1;
        }
        i = code[j] === '/' ? j + 1 : i + 1;
      } else {
        if (isInTemplate && c === '{') depth++;
        else if (isInTemplate && c === '}' && depth-- === 0) return i + 1;
        i++;
      }
    }
    return i;
  };
  scan(0, false);
  return found.sort((a, b) => a.start - b.start);
}
