/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The user's code wrapped into the fragment stage of a runtime program (`gl/runtime-program`): the inputs it reads
// (`BackgroundInput`), the call of its `background` function, the colour decoded where the space is linear, the scene
// composited over it (premultiplied). The user's code declares no uniforms (its params are `i.params`, generated per
// preset: `params.ts`); its errors are mapped to its own lines

import { MaxLightCount } from '@molstar/graphics/gl/renderable/schema';
import { countLineBreaks } from '@molstar/graphics/gl/runtime-program';
import { type BackgroundParams, paramsFill, paramsStruct } from './params.js';

/** A preset's code, per language: a `background` function of a `BackgroundInput` returning the colour (rgba) */
export interface BackgroundSources {
  readonly glsl?: string;
  readonly wgsl?: string;
}

export type BackgroundLanguage = keyof BackgroundSources;

/** What the user's code reads of the inputs: whether it changes with time, or with the pointer */
export interface SourceReads {
  readonly time: boolean;
  readonly pointer: boolean;
}

/** `code` without its comments, their line breaks kept: in one pass, so that a comment's opener inside another is its */
export function stripComments(code: string) {
  return code.replace(/\/\*[\s\S]*?\*\/|\/\/[^\n]*/g, (m) => m.replace(/[^\n]/g, ' '));
}

/**
 * What `code` reads of the inputs, by the members it names (`.time`, `.delta`, `.frame`; `.pointer`,
 * `.pointerDown`) outside comments: a source naming none of the time inputs draws once, as a still background
 */
export function getSourceReads(code: string): SourceReads {
  const text = stripComments(code);
  return {
    time: /\.\s*(time|delta|frame)\b/.test(text),
    pointer: /\.\s*(pointer|pointerDown)\b/.test(text),
  };
}

const GlslHeader = /* glsl */ `precision highp float;
precision highp int;

`;

const GlslInput = /* glsl */ `struct BackgroundInput {
    vec2 uv;
    vec2 pixel;
    vec2 resolution;
    vec3 ray;
    float time;
    float delta;
    float frame;
    vec2 pointer;
    bool pointerDown;
    vec3 cameraPosition;
    vec3 cameraDirection;
    vec3 cameraUp;
    mat4 view;
    mat4 projection;
    float near;
    float far;
    float fov;
    bool orthographic;
    vec3 cameraTarget;
    float cameraDistance;
    int lightCount;
    vec3 lightDirection[${MaxLightCount}];
    vec3 lightColor[${MaxLightCount}];
    vec3 ambientColor;
};

`;

const GlslSuffix = /* glsl */ `

vec3 bgSrgbToLinear(vec3 c) {
    vec3 x = max(c, vec3(0.0));
    vec3 lo = x * 0.0773993808;
    vec3 hi = pow(x * 0.9478672986 + vec3(0.0521327014), vec3(2.4));
    return mix(hi, lo, vec3(lessThanEqual(x, vec3(0.04045))));
}

// past 1 as below it (the light above 1 kept where the image keeps it, as tone mapping's encode)
vec3 bgLinearToSrgb(vec3 c) {
    vec3 x = max(c, vec3(0.0));
    vec3 lo = x * 12.92;
    vec3 hi = 1.055 * pow(x, vec3(1.0 / 2.4)) - vec3(0.055);
    return mix(hi, lo, vec3(lessThanEqual(x, vec3(0.0031308))));
}

void main() {
    vec2 pixel = gl_FragCoord.xy - uViewport.xy;
    BackgroundInput i;
    i.uv = pixel / uViewport.zw;
    i.pixel = pixel;
    i.resolution = uViewport.zw;
    vec2 ndc = i.uv * 2.0 - 1.0;
    i.ray = normalize(uBgCameraDirection + ndc.x * uBgRayRight + ndc.y * uBgRayUp);
    i.time = uBgTime;
    i.delta = uBgDelta;
    i.frame = uBgFrame;
    i.pointer = uBgPointer;
    i.pointerDown = uBgPointerDown;
    i.cameraPosition = uBgCameraPosition;
    i.cameraDirection = uBgCameraDirection;
    i.cameraUp = uBgCameraUp;
    i.view = uBgView;
    i.projection = uBgProjection;
    i.near = uBgNear;
    i.far = uBgFar;
    i.fov = uBgFov;
    i.orthographic = uBgOrthographic;
    i.cameraTarget = uBgCameraTarget;
    i.cameraDistance = length(uBgCameraPosition - uBgCameraTarget);
    // the scene's lights, their directions toward the light (the renderer's are the way it travels), from the view's
    // frame into the world's (as \`ray\`)
    i.lightCount = uBgLightCount;
    for (int k = 0; k < ${MaxLightCount}; k++) {
        i.lightDirection[k] = -(vec4(uBgLightDirection[k], 0.0) * uBgView).xyz;
        i.lightColor[k] = uBgLightColor[k];
    }
    i.ambientColor = uBgAmbientColor;
#params
    vec4 color = background(i);
    // into the chain's space: display values decoded where it is linear, light encoded where it is not
    if (uBgLinear && !uBgOutputLinear) color.rgb = bgSrgbToLinear(color.rgb);
    else if (!uBgLinear && uBgOutputLinear) color.rgb = bgLinearToSrgb(color.rgb);
    color.rgb *= color.a;
    vec4 scene = texture2D(tColor, gl_FragCoord.xy * uTexSizeInv);
    gl_FragColor = scene + color * (1.0 - scene.a);
}
`;

const WgslInput = /* wgsl */ `struct BackgroundInput {
    uv: vec2<f32>,
    pixel: vec2<f32>,
    resolution: vec2<f32>,
    ray: vec3<f32>,
    time: f32,
    delta: f32,
    frame: f32,
    pointer: vec2<f32>,
    pointerDown: bool,
    cameraPosition: vec3<f32>,
    cameraDirection: vec3<f32>,
    cameraUp: vec3<f32>,
    view: mat4x4<f32>,
    projection: mat4x4<f32>,
    near: f32,
    far: f32,
    fov: f32,
    orthographic: bool,
    cameraTarget: vec3<f32>,
    cameraDistance: f32,
    lightCount: i32,
    lightDirection: array<vec3<f32>, ${MaxLightCount}>,
    lightColor: array<vec3<f32>, ${MaxLightCount}>,
    ambientColor: vec3<f32>,
};

`;

const WgslSuffix = /* wgsl */ `

fn bgSrgbToLinear(c: vec3<f32>) -> vec3<f32> {
    let x = max(c, vec3<f32>(0.0));
    return select(pow(x * 0.9478672986 + vec3<f32>(0.0521327014), vec3<f32>(2.4)), x * 0.0773993808, x <= vec3<f32>(0.04045));
}

// past 1 as below it (the light above 1 kept where the image keeps it, as tone mapping's encode)
fn bgLinearToSrgb(c: vec3<f32>) -> vec3<f32> {
    let x = max(c, vec3<f32>(0.0));
    return select(1.055 * pow(x, vec3<f32>(1.0 / 2.4)) - vec3<f32>(0.055), x * 12.92, x <= vec3<f32>(0.0031308));
}

@fragment
fn fragmentMain(in: VertexOutput) -> @location(0) vec4<f32> {
    let vp = uObject.uViewport;
    // from the view's bottom-left, as on WebGL
    let pixel = vec2<f32>(in.position.x - vp.x, vp.w - (in.position.y - vp.y));
    var i: BackgroundInput;
    i.uv = pixel / vp.zw;
    i.pixel = pixel;
    i.resolution = vp.zw;
    let ndc = i.uv * 2.0 - 1.0;
    i.ray = normalize(uObject.uBgCameraDirection + ndc.x * uObject.uBgRayRight + ndc.y * uObject.uBgRayUp);
    i.time = uObject.uBgTime;
    i.delta = uObject.uBgDelta;
    i.frame = uObject.uBgFrame;
    i.pointer = uObject.uBgPointer;
    i.pointerDown = uObject.uBgPointerDown != 0u;
    i.cameraPosition = uObject.uBgCameraPosition;
    i.cameraDirection = uObject.uBgCameraDirection;
    i.cameraUp = uObject.uBgCameraUp;
    i.view = uObject.uBgView;
    i.projection = uObject.uBgProjection;
    i.near = uObject.uBgNear;
    i.far = uObject.uBgFar;
    i.fov = uObject.uBgFov;
    i.orthographic = uObject.uBgOrthographic != 0u;
    i.cameraTarget = uObject.uBgCameraTarget;
    i.cameraDistance = length(uObject.uBgCameraPosition - uObject.uBgCameraTarget);
    // the scene's lights, their directions toward the light (the renderer's are the way it travels), from the view's
    // frame into the world's (as \`ray\`)
    i.lightCount = uObject.uBgLightCount;
    for (var k = 0; k < ${MaxLightCount}; k++) {
        i.lightDirection[k] = -(vec4<f32>(uObject.uBgLightDirection[k], 0.0) * uObject.uBgView).xyz;
        i.lightColor[k] = uObject.uBgLightColor[k];
    }
    i.ambientColor = uObject.uBgAmbientColor;
#params
    var color = background(i);
    // into the chain's space: display values decoded where it is linear, light encoded where it is not
    if (uObject.uBgLinear != 0u && uObject.uBgOutputLinear == 0u) {
        color = vec4<f32>(bgSrgbToLinear(color.rgb), color.a);
    } else if (uObject.uBgLinear == 0u && uObject.uBgOutputLinear != 0u) {
        color = vec4<f32>(bgLinearToSrgb(color.rgb), color.a);
    }
    let premultiplied = vec4<f32>(color.rgb * color.a, color.a);
    let scene = textureLoad(tColor, vec2<i32>(in.position.xy), 0);
    return scene + premultiplied * (1.0 - scene.a);
}
`;

/** What comes before the user's code in `language`: the header, the params' struct, the input with its `params` */
function prefixOf(language: BackgroundLanguage, params: BackgroundParams | undefined) {
  const struct = paramsStruct(language, params);
  const input = language === 'glsl' ? GlslInput : WgslInput;
  if (struct === '') return language === 'glsl' ? `${GlslHeader}${input}` : input;
  const member = language === 'glsl' ? '    BackgroundParams params;' : '    params: BackgroundParams,';
  // the member last in the input
  const end = input.lastIndexOf('};');
  const withParams = `${input.slice(0, end)}${member}\n${input.slice(end)}`;
  return `${language === 'glsl' ? GlslHeader : ''}${struct}${withParams}`;
}

/** The line breaks before the user's code in the wrapped source of `language`, with `params` (the preset's) */
export function userLineOffset(language: BackgroundLanguage, params?: BackgroundParams) {
  return countLineBreaks(prefixOf(language, params));
}

const GlslComposite = /* glsl */ `    vec4 scene = texture2D(tColor, gl_FragCoord.xy * uTexSizeInv);
    gl_FragColor = scene + color * (1.0 - scene.a);
`;
const WgslComposite = /* wgsl */ `    let scene = textureLoad(tColor, vec2<i32>(in.position.xy), 0);
    return scene + premultiplied * (1.0 - scene.a);
`;

/**
 * The fragment stage of the runtime program for the user's `code` in `language`: the scene composited over the colour
 * (`composite`), or the colour alone, premultiplied (into a target of its own: `resolution` below 1, the scene
 * composited by `shader-background-composite`); `params` the preset's (`i.params`, from their uniforms)
 */
export function wrapSource(language: BackgroundLanguage, code: string, composite = true, params?: BackgroundParams) {
  const fill = paramsFill(language, params);
  if (language === 'glsl') {
    const suffix = composite ? GlslSuffix : GlslSuffix.replace(GlslComposite, '    gl_FragColor = color;\n');
    return `${prefixOf(language, params)}${code}${suffix.replace('#params\n', fill)}`;
  }
  const suffix = composite ? WgslSuffix : WgslSuffix.replace(WgslComposite, '    return premultiplied;\n');
  return `${prefixOf(language, params)}${code}${suffix.replace('#params\n', fill)}`;
}

/**
 * A line of the wrapped source (`ProgramError.line`) in the user's code of `lineCount` lines, after the wrapper's
 * `offset` line breaks (`userLineOffset`); undefined where it is in the wrapper (an error the user's code caused there,
 * e.g. no `background` function)
 */
export function toUserLine(offset: number, line: number | undefined, lineCount: number) {
  if (line === undefined) return undefined;
  const user = line - offset;
  return user >= 1 && user <= lineCount ? user : undefined;
}
