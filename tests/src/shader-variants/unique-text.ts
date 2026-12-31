/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// Shader texts made another without another meaning, to time a compile no cache has: the browser's and the driver's
// both are on disk and outlive what is measured

/**
 * `code` with a statement at the start of the body of its entry point, `head` up to it, that `unique` alone makes
 * another and no compiler drops: a comment is gone before the driver sees the shader, whose cache on disk then has it
 */
function withStatement(code: string, head: RegExp, statement: (input: string) => string) {
  const start = head.exec(code);
  // a clear, a probe: nothing to compile
  if (!start) return code;
  const at = start.index + start[0].length;
  return `${code.slice(0, at)}\n${statement(start[1])}\n${code.slice(at)}`;
}

/** whether `position` is at a place outside of every picture, `unique` over both coordinates: a float holds neither whole */
const isNowhere = (position: string, unique: number) =>
  `${position}.x == -${Math.floor(unique / 4096) + 16}.25 && ${position}.y == -${(unique % 4096) + 16}.25`;

const uniqueFragment = (code: string, unique: number) =>
  withStatement(
    code,
    /fn fragmentMain\(\s*(\w+): VertexOutput[^{]*\{/,
    (input) => `if (${isNowhere(`${input}.position`, unique)}) { discard; }`,
  );

/** no branch: a kernel's barriers may not follow one that takes its invocations apart */
const uniqueKernel = (code: string, unique: number) =>
  `${withStatement(code, /@compute[^{]*\{/, () => `atomicMax(&uniqueScratch, ${unique}u);`)}
var<workgroup> uniqueScratch: atomic<u32>;
`;

/** the fragment stage's: a program is as new as its newest stage */
export const uniqueGlsl = (code: string, unique: number) =>
  withStatement(code, /void main\s*\(\s*(void)?\s*\)\s*\{/, () => `if (${isNowhere('gl_FragCoord', unique)}) discard;`);

/** `code` of a module, a kernel's or one that draws, as another; as it is where it has no entry point known here */
export function uniqueWgsl(code: string, unique: number) {
  if (code.includes('fn fragmentMain(')) return uniqueFragment(code, unique);
  return code.includes('@compute') ? uniqueKernel(code, unique) : code;
}
