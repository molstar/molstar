/**
 * Copyright (c) 2026 Mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Imports nothing: a page's first bundle has it.

/** Calls inside one another: what every reader of an expression, each of them recursive, can follow. */
const MaxDepth = 1000;
/** Calls to run of an expression that uses its own parts again and again: past it, seconds for a small structure. */
const MaxSharedCalls = 20_000;

const isObject = (v: unknown): v is object => typeof v === 'object' && v !== null;
const inside = (e: object) =>
  Object.entries(e).flatMap(([k, v]: [string, unknown]) =>
    !isObject(v) || (k === 'head' && !Object.values(v).some(isObject))
      ? []
      : k === 'args'
        ? Object.values(v).filter(isObject)
        : [v],
  );

/**
 * Why nothing that reads an expression could follow this one, in words: it contains itself, is nested too deep, or
 * uses its own parts again so often that it never ends. Asked before anything else walks it; reads each object once,
 * without recursion.
 */
export function nestingProblem(root: unknown): string | undefined {
  if (!isObject(root)) return undefined;
  /** Of each object read: how deep it is, and the calls to run. None: it is being read. */
  const read = new Map<object, { depth: number; calls: number } | undefined>([[root, undefined]]);
  const deep = `It is nested more than ${MaxDepth} calls deep.`;
  const stack = [{ e: root, parts: inside(root), next: 0 }];
  while (stack.length) {
    const top = stack[stack.length - 1];
    if (top.next < top.parts.length) {
      const e = top.parts[top.next++];
      if (read.get(e)) continue;
      if (read.has(e)) return 'It contains itself.';
      if (stack.length >= MaxDepth) return deep;
      read.set(e, undefined);
      stack.push({ e, parts: inside(e), next: 0 });
      continue;
    }
    let depth = 1;
    let calls = 1;
    for (const part of top.parts) {
      const of = read.get(part)!;
      depth = Math.max(depth, of.depth + 1);
      calls += of.calls;
    }
    // (what is shared is met again at another depth)
    if (depth > MaxDepth) return deep;
    read.set(top.e, { depth, calls });
    stack.pop();
  }
  const { calls } = read.get(root)!;
  return calls > MaxSharedCalls && calls > 10 * read.size
    ? `It uses its own parts again so often that it is ${calls} calls to run, made of ${read.size}: use each part once.`
    : undefined;
}
