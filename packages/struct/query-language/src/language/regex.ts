/**
 * Copyright (c) 2026 Mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Whose a query's regular expression is. A query runs them with core's `Pattern`, within the bounds of its run, but
// those of code: `RegExp` runs these, with all it has. Which they are is told by the call itself, an object made by
// `MS.re` or given to `trustPatterns`, never by what it says: no text, file or link can hold the mark, and what is
// copied loses it.

const Trusted = new WeakSet<object>();

/** The arguments of a `core.type.regex` that code wrote. */
export function trustedArgs<T extends object>(args: T): T {
  Trusted.add(args);
  return args;
}

/** Whether these arguments of a `core.type.regex` are code's own. */
export const isTrusted = (args: object | undefined): boolean => !!args && Trusted.has(args);

/**
 * `expression`, which the caller answers for: its regular expressions run in JavaScript's own engine, which has more
 * (`(?!…)`) and may never end. For one your code has from somewhere else than `MS.re`, never for somebody else's.
 */
export function trustPatterns<T>(expression: T): T {
  const seen = new Set<object>();
  const stack: unknown[] = [expression];
  while (stack.length) {
    const e = stack.pop() as { head?: { name?: unknown }; args?: unknown } | null;
    if (typeof e !== 'object' || e === null || seen.has(e) || ArrayBuffer.isView(e)) continue;
    seen.add(e);
    if (e.head?.name === 'core.type.regex' && typeof e.args === 'object' && e.args) Trusted.add(e.args);
    for (const v of Object.values(e)) if (typeof v === 'object') stack.push(v);
  }
  return expression;
}
