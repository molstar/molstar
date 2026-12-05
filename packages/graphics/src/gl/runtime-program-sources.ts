/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The sources of the runtime programs by name (`gl/runtime-program`): strings, importing nothing, so that the backends'
// program registries read them without what makes the programs (the extension modules reach only the registries)

/** The fragment stage of a runtime program per language; a backend whose language is missing does not support it */
export interface RuntimeProgramSources {
  /**
   * GLSL for WebGL: a fragment shader's `main` writing `gl_FragColor`, after the quad vertex stage (no varyings;
   * `gl_FragCoord` from the bottom-left). Its uniforms and textures are declared from the schema, not in the source
   */
  readonly glsl?: string;
  /**
   * WGSL for WebGPU: `@fragment fn fragmentMain(in: VertexOutput) -> @location(0) vec4<f32>`, after the quad vertex
   * stage (`VertexOutput` has the `position` only, from the top-left). Its bindings are declared from the schema
   * (`uObject.*`, the textures by name), not in the source
   */
  readonly wgsl?: string;
}

const Sources = new Map<string, RuntimeProgramSources>();
const removedListeners = new Set<(name: string) => void>();

/** The sources of the runtime program `name`, undefined where there is none (a built-in or registered program) */
export function getRuntimeProgramSources(name: string): RuntimeProgramSources | undefined {
  return Sources.get(name);
}

/** Sets the sources of the runtime program `name` (`acquireRuntimeProgram`) */
export function setRuntimeProgramSources(name: string, sources: RuntimeProgramSources) {
  Sources.set(name, sources);
}

/** Removes the runtime program `name` (its last use released), telling the listeners (`onRuntimeProgramRemoved`) */
export function deleteRuntimeProgramSources(name: string) {
  if (!Sources.delete(name)) return;
  for (const listener of removedListeners) listener(name);
}

/** Tells `listener` of each runtime program removed (its last use released), by name; returns the unsubscribe */
export function onRuntimeProgramRemoved(listener: (name: string) => void) {
  removedListeners.add(listener);
  return () => {
    removedListeners.delete(listener);
  };
}

/** The line breaks in `text`: of the text before a source, the line offset of the source in the whole */
export function countLineBreaks(text: string) {
  let n = 0;
  for (let i = 0; i < text.length; ++i) if (text.charCodeAt(i) === 10) n += 1;
  return n;
}

/**
 * `source` without its comments, every character of them a space but their line breaks: the lines and columns kept
 * (a runtime program's errors are in its lines), a `#` in a comment not read as a directive by the preprocessor.
 * `nested`: block comments nest (WGSL's: `/* a /* b *\/ c *\/` is one comment), else the first `*\/` ends one (GLSL's)
 */
export function blankComments(source: string, nested = false) {
  const out = source.split('');
  let depth = 0;
  for (let i = 0; i < source.length; ++i) {
    const c = source[i];
    const next = source[i + 1];
    if (depth === 0 && c === '/' && next === '/') {
      for (; i < source.length && source[i] !== '\n'; ++i) out[i] = ' ';
      continue;
    }
    if (c === '/' && next === '*' && (depth === 0 || nested)) {
      depth += 1;
      out[i] = out[i + 1] = ' ';
      i += 1;
    } else if (depth > 0 && c === '*' && next === '/') {
      depth -= 1;
      out[i] = out[i + 1] = ' ';
      i += 1;
    } else if (depth > 0 && c !== '\n') {
      out[i] = ' ';
    }
  }
  return out.join('');
}
