/**
 * Copyright (c) 2026 Mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Expression } from './expression.js';

/** The same expression with its fields in one order, so what compares it as JSON finds an equal one equal. */
export function sortedExpression<T extends Expression>(expression: T): T {
  const made = new Map<object, unknown>();
  const sort = (v: unknown): unknown => {
    if (typeof v !== 'object' || v === null) return v;
    const known = made.get(v);
    if (known) return known;
    const out = Array.isArray(v)
      ? v.map(sort)
      : Object.fromEntries(
          Object.keys(v)
            .sort()
            .map((k) => [k, sort((v as Record<string, unknown>)[k])]),
        );
    made.set(v, out);
    return out;
  };
  return sort(expression) as T;
}

/**
 * A text that is the same for the same expression (or any data without cycles), whatever the order of its fields and
 * whichever of its objects are shared: each different object is written once, by its number, so a value that uses its
 * parts again and again costs no more than its parts. `undefined` and `NaN` are told from `null`.
 */
export function expressionKey(value: unknown): string {
  const numbers = new Map<object, string>();
  const byText = new Map<string, string>();
  const write = (v: unknown): string => {
    if (typeof v === 'string') return JSON.stringify(v);
    if (typeof v !== 'object' || v === null) return String(v);
    const known = numbers.get(v);
    if (known) return known;
    const text = Array.isArray(v)
      ? `[${Array.from(v, write).join()}]`
      : `{${Object.keys(v)
          .sort()
          .map((k) => `${JSON.stringify(k)}:${write((v as Record<string, unknown>)[k])}`)
          .join()}}`;
    const number = byText.get(text) ?? `#${byText.size}`;
    byText.set(text, number);
    numbers.set(v, number);
    return number;
  };
  const top = write(value);
  return byText.size ? [...byText.keys()].join('\n') : top;
}
