/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The WGSL programs by name, without the package's own (`programs.ts` registers those): what an extension registers
// into (`gl/extend/webgpu`) imports none of the built-in sources; a runtime program's (`gl/runtime-program`) read by
// name

import type { ProgramVariant } from '../../render-item.js';
import type { DefineLookup } from '../../renderable/schema.js';
import {
  blankComments,
  countLineBreaks,
  getRuntimeProgramSources,
  type RuntimeProgramSources,
} from '../../runtime-program-sources.js';
import type { DefineValues } from '../../shader-code.js';
import { quad_vert_wgsl } from './chunks/quad.wgsl.js';

/**
 * A WGSL program, by the name of the `ShaderCode` it replaces. `source` may depend on the variant's defines (a lookup
 * of the flattened names, `dX` and `dX_value`): what a variant turns off (a feature's helpers, the reads of its
 * textures) is left out of the source, so that it is not bound; defines inside the source are for small branches
 */
export interface WgslProgram {
  readonly source: string | ((defines: DefineLookup) => string);
  /** render variants the source implements */
  readonly variants: readonly ProgramVariant[];
  /** the first feature selected by `defines` that the source doesn't implement */
  readonly getUnsupported?: (defines: DefineValues) => string | undefined;
  /**
   * a runtime program's fragment source in `source` (`gl/runtime-program`): the line breaks before it and its line
   * count. Its lines are kept (preprocessed line for line), its compile errors given in them
   */
  readonly fragmentLines?: { readonly offset: number; readonly count: number };
}

/** the WGSL program of a runtime program's sources: the quad vertex stage, then its fragment stage */
const RuntimePrograms = new WeakMap<RuntimeProgramSources, WgslProgram>();
const QuadVertex = `${quad_vert_wgsl}\n`;

function getRuntimeWgslProgram(name: string): WgslProgram | undefined {
  const sources = getRuntimeProgramSources(name);
  if (sources?.wgsl === undefined) return undefined;
  let program = RuntimePrograms.get(sources);
  if (!program) {
    program = {
      // its comments blanked, as on WebGL: a `#` in one is not a directive to the preprocessor
      source: `${QuadVertex}${blankComments(sources.wgsl, true)}`,
      variants: ['compute'],
      fragmentLines: { offset: countLineBreaks(QuadVertex), count: countLineBreaks(sources.wgsl) + 1 },
    };
    RuntimePrograms.set(sources, program);
  }
  return program;
}

const Programs = new Map<string, WgslProgram>();
/** the package's own programs, which `unregisterWgslProgram` keeps */
const BuiltIn = new Set<string>();

/** The package's own programs (`programs.ts`), registered once */
export function registerBuiltInWgslPrograms(programs: { readonly [name: string]: WgslProgram }) {
  for (const name of Object.keys(programs)) {
    Programs.set(name, programs[name]);
    BuiltIn.add(name);
  }
}

/**
 * Registers the WGSL program of the `ShaderCode` named `name` (an extension's program, beside its GLSL one,
 * `registerGlslProgram`): its draws on WebGPU then use it; throws where another program has the name
 */
export function registerWgslProgram(name: string, program: WgslProgram) {
  const registered = Programs.get(name);
  if (registered && registered !== program) throw new Error(`WGSL program '${name}' is already registered`);
  Programs.set(name, program);
}

/** Removes a program `registerWgslProgram` added (a test restoring the registry); the package's own stay */
export function unregisterWgslProgram(name: string) {
  if (!BuiltIn.has(name)) Programs.delete(name);
}

export function getWgslProgram(name: string): WgslProgram | undefined {
  return Programs.get(name) ?? getRuntimeWgslProgram(name);
}

export function hasWgslProgram(name: string) {
  return Programs.has(name) || getRuntimeProgramSources(name)?.wgsl !== undefined;
}

/** The names of the registered programs (e.g. for a check that every one compiles) */
export function getWgslProgramNames(): string[] {
  return [...Programs.keys()];
}
