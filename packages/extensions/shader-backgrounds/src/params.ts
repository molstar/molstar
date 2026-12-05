/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// A preset's own params (`ShaderBackgroundPreset.params`): numbers, colours and switches, each a uniform its code reads
// as a member of `i.params` (`BackgroundParams`, generated per preset by the wrapper)

import { Vec3 } from '@molstar/core/math/linear-algebra';
import { ValueCell } from '@molstar/core/util';
import { Color } from '@molstar/core/util/color';
import type { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { UniformSpec } from '@molstar/graphics/gl/renderable/schema';
import type { BackgroundLanguage } from './wrapper.js';

/** The kinds of param a preset can have: a number (`float`), a colour (`vec3`, display rgb 0–1) and a switch (`bool`) */
export type BackgroundParam = PD.Numeric | PD.Color | PD.BooleanParam;
export type BackgroundParams = { readonly [name: string]: BackgroundParam };

/** An identifier in both languages, not of the wrapper's (`bg` prefix) nor a builtin's (`gl_`) */
const Name = /^[A-Za-z][A-Za-z0-9]*$/;

/**
 * The words either language keeps for itself, which a member of `i.params` cannot be named: GLSL ES's keywords and
 * reserved words, WGSL's keywords and reserved words (as of the WGSL recommendation), and the types of both
 */
const Reserved = new Set(
  `attribute const uniform varying break continue do for while if else in out inout float int void bool true false lowp
mediump highp precision invariant discard return mat2 mat3 mat4 vec2 vec3 vec4 ivec2 ivec3 ivec4 bvec2 bvec3 bvec4
sampler2D samplerCube struct asm class union enum typedef template this packed goto switch default inline noinline
volatile public static extern external interface flat long short double half fixed unsigned superp input output
hvec2 hvec3 hvec4 dvec2 dvec3 dvec4 fvec2 fvec3 fvec4 sampler1D sampler3D sampler1DShadow sampler2DShadow sampler2DRect
sampler3DRect sampler2DRectShadow sizeof cast namespace using layout centroid smooth case uint
alias array atomic f16 f32 fn i32 let loop mat2x2 mat2x3 mat2x4 mat3x2 mat3x3 mat3x4 mat4x2 mat4x3 mat4x4 override ptr
sampler sampler_comparison u32 var vec2 vec3 vec4 diagnostic discard enable requires continuing const_assert
NULL Self abstract active alignas alignof as asm_fragment async attribute auto await become binding_array cast catch
cbuffer char coherent column_major common compile compile_fragment concept const_cast consteval constexpr constinit
crate debugger decltype delete demote demote_to_helper do dynamic_cast enum explicit export extends extern external
fallthrough filter final finally friend from fxgroup get goto groupshared highp impl implements import inline
instanceof interface layout lowp macro macro_rules match mediump meta mod module move mut mutable namespace new nil
noexcept noinline nointerpolation noperspective null nullptr of operator package packoffset partition pass patch
pixelfragment precise precision premerge priv protected pub public readonly ref regardless register reinterpret_cast
require resource restrict self set shared sizeof smooth snorm static static_assert static_cast std subroutine super
target template this thread_local throw trait try type typedef typeid typename typeof union unless unorm unsafe unsized
use using varying virtual volatile wgsl where with writeonly yield`.split(/\s+/),
);

/** Why the params of a preset cannot be used (a kind not supported, a name not an identifier); undefined where they can */
export function checkBackgroundParams(params: PD.Params | undefined): string | undefined {
  if (!params) return undefined;
  for (const [name, p] of Object.entries(params)) {
    if (!Name.test(name) || name.startsWith('bg') || Reserved.has(name)) {
      return `the param '${name}' is not a name its code can read`;
    }
    if (p.type !== 'number' && p.type !== 'color' && p.type !== 'boolean') {
      return `the param '${name}' is of a kind a shader cannot read ('${p.type}': numbers, colours and switches only)`;
    }
  }
  return undefined;
}

/** The uniform holding the param `name` */
export function paramUniform(name: string) {
  return `uBgParam_${name}`;
}

const GlslTypes = { number: 'float', color: 'vec3', boolean: 'bool' } as const;
const WgslTypes = { number: 'f32', color: 'vec3<f32>', boolean: 'bool' } as const;

/** The `BackgroundParams` struct of `params` in `language`, empty where there are none (GLSL has no empty structs) */
export function paramsStruct(language: BackgroundLanguage, params: BackgroundParams | undefined) {
  const entries = Object.entries(params ?? {});
  if (entries.length === 0) return '';
  if (language === 'glsl') {
    const fields = entries.map(([name, p]) => `    ${GlslTypes[p.type]} ${name};\n`).join('');
    return `struct BackgroundParams {\n${fields}};\n\n`;
  }
  const fields = entries.map(([name, p]) => `    ${name}: ${WgslTypes[p.type]},\n`).join('');
  return `struct BackgroundParams {\n${fields}};\n\n`;
}

/** The lines of `main` filling `i.params` from the uniforms, in `language` */
export function paramsFill(language: BackgroundLanguage, params: BackgroundParams | undefined) {
  const entries = Object.entries(params ?? {});
  if (language === 'glsl') return entries.map(([name]) => `    i.params.${name} = ${paramUniform(name)};\n`).join('');
  return entries
    .map(([name, p]) => {
      const u = `uObject.${paramUniform(name)}`;
      // a switch is a u32 in the uniform buffer, as `uBgPointerDown`
      return `    i.params.${name} = ${p.type === 'boolean' ? `${u} != 0u` : u};\n`;
    })
    .join('');
}

const SpecTypes = { number: 'f', color: 'v3', boolean: 'b' } as const;

/** The uniforms of `params`, for the schema of the preset's render item */
export function paramsSchema(params: BackgroundParams | undefined) {
  const schema: Record<string, ReturnType<typeof UniformSpec>> = {};
  for (const [name, p] of Object.entries(params ?? {})) schema[paramUniform(name)] = UniformSpec(SpecTypes[p.type]);
  return schema;
}

type UniformValue = number | boolean | Vec3;

function toUniform(p: BackgroundParam, value: unknown, out?: Vec3): UniformValue {
  switch (p.type) {
    case 'number':
      return typeof value === 'number' && Number.isFinite(value) ? value : p.defaultValue;
    case 'boolean':
      return typeof value === 'boolean' ? value : p.defaultValue;
    case 'color':
      return Color.toVec3Normalized(out ?? Vec3(), typeof value === 'number' ? (value as Color) : p.defaultValue);
  }
}

/** The values of `params`' uniforms, at their defaults */
export function createParamsValues(params: BackgroundParams | undefined) {
  const values: Record<string, ValueCell<UniformValue>> = {};
  for (const [name, p] of Object.entries(params ?? {})) {
    values[paramUniform(name)] = ValueCell.create(toUniform(p, p.defaultValue));
  }
  return values;
}

/** Sets the uniforms of `params` to `given` (a param not given at its default) */
export function updateParamsValues(
  values: Record<string, ValueCell<any>>,
  params: BackgroundParams | undefined,
  given: Record<string, unknown> | undefined,
) {
  for (const [name, p] of Object.entries(params ?? {})) {
    const cell = values[paramUniform(name)] as ValueCell<UniformValue>;
    const value = given?.[name];
    if (p.type === 'color') {
      const v = cell.ref.value as Vec3;
      const [r, g, b] = v;
      toUniform(p, value, v);
      if (v[0] !== r || v[1] !== g || v[2] !== b) ValueCell.update(cell, v);
    } else {
      ValueCell.updateIfChanged(cell, toUniform(p, value));
    }
  }
}
