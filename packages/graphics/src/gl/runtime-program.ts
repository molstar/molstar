/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// Programs whose sources are given at runtime (a user's shader): full-screen programs of a fragment stage per
// language, the backend adding its quad vertex stage. Held backend-neutral, as strings (`runtime-program-sources.ts`):
// an extension making them imports neither backend (a build of one backend stubs the other's modules), each backend
// reads its language's source by the program's name

import { hashString } from '@molstar/core/data/util';
import {
  countLineBreaks,
  deleteRuntimeProgramSources,
  getRuntimeProgramSources,
  onRuntimeProgramRemoved,
  type RuntimeProgramSources,
  setRuntimeProgramSources,
} from './runtime-program-sources.js';
import { ShaderCode } from './shader-code.js';

export { countLineBreaks, getRuntimeProgramSources, onRuntimeProgramRemoved, type RuntimeProgramSources };

/** A runtime program in use (`acquireRuntimeProgram`), until released */
export interface RuntimeProgram {
  /** of the program, for the render items drawing it; the same for the same sources */
  readonly shaderCode: ShaderCode;
  readonly sources: RuntimeProgramSources;
  /**
   * ends this use: the program is removed with its last use, WebGPU dropping what it made of it (WebGL keeps its linked
   * programs, as every program, reused where the same sources come back: `ShaderCodes`)
   */
  release(): void;
}

/**
 * A compile error of a program (`GraphicsContext.getProgramStatus`): `line` and `column` (1-based) in the fragment
 * source of a runtime program (`RuntimeProgramSources`), undefined where the error is not in it (a link error, another
 * stage) or the backend gave none
 */
export interface ProgramError {
  readonly message: string;
  readonly line?: number;
  readonly column?: number;
}

/**
 * Where the programs of a `ShaderCode` are on a context: `unused` (none made yet), `compiling`, `ready`, or `error`
 * (they never draw)
 */
export type ProgramStatus =
  | { readonly state: 'unused' | 'compiling' | 'ready' }
  | { readonly state: 'error'; readonly errors: readonly ProgramError[] };

export const ProgramStatusUnused: ProgramStatus = { state: 'unused' };
export const ProgramStatusCompiling: ProgramStatus = { state: 'compiling' };
export const ProgramStatusReady: ProgramStatus = { state: 'ready' };

interface Entry {
  readonly shaderCode: ShaderCode;
  readonly sources: RuntimeProgramSources;
  uses: number;
}

const Programs = new Map<string, Entry>();
/**
 * The `ShaderCode` of each program name made, kept after its removal: the same sources acquired again get the same one,
 * so that a backend caching programs by it (WebGL's, by `ShaderCode.id`) finds what it linked, not a new program
 */
const ShaderCodes = new Map<string, { readonly shaderCode: ShaderCode; readonly sources: RuntimeProgramSources }>();
function sameSources(a: RuntimeProgramSources, b: RuntimeProgramSources) {
  return a.glsl === b.glsl && a.wgsl === b.wgsl;
}

/** The program name of `sources`: `prefix`, the hash of both sources and their lengths (collisions get a suffix) */
function getName(prefix: string, sources: RuntimeProgramSources) {
  const glsl = sources.glsl ?? '';
  const wgsl = sources.wgsl ?? '';
  const base = `${prefix}:${(hashString(glsl) >>> 0).toString(36)}${(hashString(wgsl) >>> 0).toString(36)}:${glsl.length}.${wgsl.length}`;
  let name = base;
  for (let i = 1; ; ++i) {
    const entry = Programs.get(name);
    if (!entry || sameSources(entry.sources, sources)) return name;
    name = `${base}#${i}`;
  }
}

/**
 * A use of the runtime program of `sources` (`prefix` names its kind, e.g. `shader-background`): the same sources give
 * the same program, shared, until the last use is released. Its status per context: `GraphicsContext.getProgramStatus`
 */
export function acquireRuntimeProgram(prefix: string, sources: RuntimeProgramSources): RuntimeProgram {
  const name = getName(prefix, sources);
  let entry = Programs.get(name);
  if (!entry) {
    let made = ShaderCodes.get(name);
    if (!made || !sameSources(made.sources, sources)) {
      made = { shaderCode: ShaderCode(name), sources: { glsl: sources.glsl, wgsl: sources.wgsl } };
      ShaderCodes.set(name, made);
    }
    entry = { shaderCode: made.shaderCode, sources: made.sources, uses: 0 };
    Programs.set(name, entry);
    setRuntimeProgramSources(name, entry.sources);
  }
  entry.uses += 1;
  const used = entry;
  let released = false;
  return {
    shaderCode: used.shaderCode,
    sources: used.sources,
    release() {
      if (released) return;
      released = true;
      used.uses -= 1;
      if (used.uses > 0 || Programs.get(name) !== used) return;
      Programs.delete(name);
      deleteRuntimeProgramSources(name);
    },
  };
}

/**
 * The compile errors of a GLSL info log (`ERROR: 0:12: message`, Mesa's `0:12(5): error: message`), their lines
 * relative to `lineOffset` (the line breaks before the runtime source in the compiled one, `countLineBreaks`): a line
 * outside the source (of `lineCount` lines) is left out, the message kept
 */
export function parseGlslErrors(log: string, lineOffset: number, lineCount: number): ProgramError[] {
  const errors: ProgramError[] = [];
  for (const raw of log.split('\n')) {
    const text = raw.trim();
    if (!text) continue;
    // a warning is not why it failed (Mesa's `0:3(10): warning: ...`)
    if (/^(?:WARNING:|\d+:\d+(?:\(\d+\))?:\s*warning:)/i.test(text)) continue;
    const m = text.match(/^(?:ERROR:\s*)?\d+:(\d+)(?:\((\d+)\))?:\s*(?:error:\s*)?(.*)$/i);
    if (!m) {
      if (/error/i.test(text)) errors.push({ message: text });
      continue;
    }
    const line = Number(m[1]) - lineOffset;
    const column = m[2] !== undefined ? Number(m[2]) : undefined;
    const message = m[3].trim();
    errors.push(line >= 1 && line <= lineCount ? { message, line, column } : { message });
  }
  return errors;
}
