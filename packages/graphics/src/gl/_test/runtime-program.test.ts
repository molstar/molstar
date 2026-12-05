/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import {
  acquireRuntimeProgram,
  countLineBreaks,
  getRuntimeProgramSources,
  onRuntimeProgramRemoved,
  parseGlslErrors,
} from '../runtime-program.js';
import { blankComments } from '../runtime-program-sources.js';
import { getGlslProgram, hasGlslProgram } from '../webgl/program-registry.js';
import { getWgslProgram, hasWgslProgram } from '../webgpu/shader/program-registry.js';

const glsl = 'void main() {\n    gl_FragColor = vec4(1.0);\n}';
const wgsl = '@fragment\nfn fragmentMain(in: VertexOutput) -> @location(0) vec4<f32> {\n    return vec4<f32>(1.0);\n}';

describe('runtime programs', () => {
  it('share a program for the same sources, removed with the last use', () => {
    const removed: string[] = [];
    const unsubscribe = onRuntimeProgramRemoved((name) => removed.push(name));
    const a = acquireRuntimeProgram('test', { glsl, wgsl });
    const b = acquireRuntimeProgram('test', { glsl, wgsl });
    const other = acquireRuntimeProgram('test', { glsl: `${glsl}\n` });
    expect(b.shaderCode).toBe(a.shaderCode);
    expect(other.shaderCode.name).not.toBe(a.shaderCode.name);
    expect(a.shaderCode.name.startsWith('test:')).toBe(true);
    const { name } = a.shaderCode;
    a.release();
    a.release(); // a use ends once
    expect(getRuntimeProgramSources(name)).toBeDefined();
    b.release();
    expect(getRuntimeProgramSources(name)).toBeUndefined();
    expect(removed).toEqual([name]);
    other.release();
    unsubscribe();
  });

  it('acquired again after its removal, has the same shader code (a backend caching programs by it reuses them)', () => {
    const a = acquireRuntimeProgram('test', { glsl, wgsl });
    const { shaderCode } = a;
    a.release();
    expect(getRuntimeProgramSources(shaderCode.name)).toBeUndefined();
    const b = acquireRuntimeProgram('test', { glsl, wgsl });
    expect(b.shaderCode).toBe(shaderCode);
    expect(getRuntimeProgramSources(shaderCode.name)).toBeDefined();
    b.release();
  });

  it('has its comments blanked for the GLSL preprocessor, its lines and columns kept', () => {
    const commented = 'void main() {\n    /* #pragma\n    #extension x : enable */ gl_FragColor = vec4(1.0); // #if\n}';
    const p = acquireRuntimeProgram('test', { glsl: commented });
    const { frag } = getGlslProgram(p.shaderCode.name);
    expect(frag).not.toContain('#');
    expect(frag.split('\n').map((l) => l.length)).toEqual(commented.split('\n').map((l) => l.length));
    expect(frag.split('\n')[2].indexOf('gl_FragColor')).toBe(commented.split('\n')[2].indexOf('gl_FragColor'));
    p.release();
  });

  it('is read by each backend in its language, after its quad vertex stage, its lines kept', () => {
    const both = acquireRuntimeProgram('test', { glsl, wgsl });
    const glslOnly = acquireRuntimeProgram('test', { glsl });
    const { name } = both.shaderCode;
    expect(hasGlslProgram(name) && hasWgslProgram(name)).toBe(true);
    expect(hasGlslProgram(glslOnly.shaderCode.name)).toBe(true);
    expect(hasWgslProgram(glslOnly.shaderCode.name)).toBe(false);

    const gl = getGlslProgram(name);
    expect(gl.frag).toBe(glsl);
    expect(gl.keepLines).toBe(true);
    expect(gl.vert).toContain('gl_Position');

    const gpu = getWgslProgram(name)!;
    expect(gpu.variants).toEqual(['compute']);
    const source = gpu.source as string;
    expect(source).toContain('fn vertexMain');
    // the fragment source starts after `offset` line breaks, its `count` lines
    const lines = source.split('\n');
    expect(lines[gpu.fragmentLines!.offset]).toBe('@fragment');
    expect(gpu.fragmentLines!.count).toBe(4);

    both.release();
    glslOnly.release();
    expect(hasGlslProgram(name) || hasWgslProgram(name)).toBe(false);
  });
});

describe('GLSL compile errors', () => {
  it('are read from the ANGLE and Mesa logs, in the lines of the runtime source', () => {
    const angle = "ERROR: 0:12: 'foo' : undeclared identifier\nERROR: 0:3: 'x' : in the prefix\n";
    expect(parseGlslErrors(angle, 10, 5)).toEqual([
      { message: "'foo' : undeclared identifier", line: 2, column: undefined },
      { message: "'x' : in the prefix" },
    ]);
    const mesa = "0:14(7): error: `foo' undeclared";
    expect(parseGlslErrors(mesa, 10, 5)).toEqual([{ message: "`foo' undeclared", line: 4, column: 7 }]);
    // warnings are not errors (Mesa's, ANGLE's)
    const warnings =
      "0:12(3): warning: `x' unused\nWARNING: 0:13: 'y' : extension directive\n0:14(7): error: `foo' undeclared";
    expect(parseGlslErrors(warnings, 10, 5)).toEqual([{ message: "`foo' undeclared", line: 4, column: 7 }]);
    // a line of no known form kept as it is where it tells of an error
    expect(parseGlslErrors('Something: error here\nwarning only', 0, 1)).toEqual([
      { message: 'Something: error here' },
    ]);
  });

  it('count the line breaks before a source as its offset', () => {
    expect(countLineBreaks('')).toBe(0);
    expect(countLineBreaks('a\nb\n')).toBe(2);
  });

  it('blanks comments, keeping lines and columns; nested block comments where they nest (WGSL)', () => {
    const src = 'a /* b /* c */ d */ e // f\ng';
    const blank = (n: number) => ' '.repeat(n);
    // GLSL: the first `*/` ends the comment
    expect(blankComments(src)).toBe(`a ${blank(12)} d */ e ${blank(4)}\ng`);
    // WGSL: the comment ends at the `*/` closing the outer one
    expect(blankComments(src, true)).toBe(`a ${blank(17)} e ${blank(4)}\ng`);
  });
});
