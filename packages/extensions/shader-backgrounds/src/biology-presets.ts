/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// Presets inspired by biology. Their layers are spheres around the camera's target, of radii in camera distances
// (`cameraTarget`, `cameraDistance`): orbiting moves the near ones against the far ones (parallax), zooming keeps their size. The
// pointer's ray is built as the wrapper builds `ray`; the hashes are of integer cells without `sin`, so that the
// backends agree

import { Color } from '@molstar/core/util/color';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { MaxLightCount } from '@molstar/graphics/gl/renderable/schema';
import type { ShaderBackgroundPreset } from './presets.js';

function colorParam(r: number, g: number, b: number, label?: string) {
  return PD.Color(Color.fromNormalizedRgb(r, g, b), label ? { label } : undefined);
}

/** what the biology presets share, in GLSL: hashes, value noise, the layers' spheres, the pointer's ray and nearness */
const GlslCommon = /* glsl */ `float bioHash(vec3 c) {
    vec3 p = fract(c * vec3(0.1031, 0.1030, 0.0973));
    p += dot(p, p.yzx + 33.33);
    return fract((p.x + p.y) * p.z);
}

vec3 bioHash3(vec3 c) {
    return vec3(bioHash(c), bioHash(c + vec3(17.0, 59.0, 11.0)), bioHash(c + vec3(37.0, 7.0, 83.0)));
}

float bioNoise(vec3 p) {
    vec3 c = floor(p);
    vec3 f = fract(p);
    vec3 u = f * f * (3.0 - 2.0 * f);
    float n000 = bioHash(c);
    float n100 = bioHash(c + vec3(1.0, 0.0, 0.0));
    float n010 = bioHash(c + vec3(0.0, 1.0, 0.0));
    float n110 = bioHash(c + vec3(1.0, 1.0, 0.0));
    float n001 = bioHash(c + vec3(0.0, 0.0, 1.0));
    float n101 = bioHash(c + vec3(1.0, 0.0, 1.0));
    float n011 = bioHash(c + vec3(0.0, 1.0, 1.0));
    float n111 = bioHash(c + vec3(1.0, 1.0, 1.0));
    float a = mix(mix(n000, n100, u.x), mix(n010, n110, u.x), u.y);
    float b = mix(mix(n001, n101, u.x), mix(n011, n111, u.x), u.y);
    return mix(a, b, u.z);
}

float bioFbm(vec3 p) {
    float v = 0.0;
    float a = 0.5;
    for (int o = 0; o < 3; o++) {
        v += a * bioNoise(p);
        p = p * 2.07 + vec3(5.1, 1.3, 7.7);
        a *= 0.5;
    }
    return v / 0.875;
}

// where \`ray\` leaves the sphere of \`radius\` camera distances around the target: a unit direction from the target
vec3 bioSphere(BackgroundInput i, vec3 ray, float radius) {
    vec3 o = (i.cameraPosition - i.cameraTarget) / max(i.cameraDistance, 1e-6);
    float b = dot(o, ray);
    float c = dot(o, o) - radius * radius;
    float t = -b + sqrt(max(b * b - c, 0.0));
    return normalize(o + ray * t);
}

// the ray through the pointer, as the wrapper's through a pixel
vec3 bioPointerRay(BackgroundInput i) {
    vec3 right = normalize(cross(i.cameraDirection, i.cameraUp));
    float t = tan(i.fov * 0.5);
    vec2 ndc = i.pointer * 2.0 - 1.0;
    return normalize(i.cameraDirection + right * (ndc.x * t * i.resolution.x / i.resolution.y) + i.cameraUp * (ndc.y * t));
}

// how near \`q\` is to \`at\` (both on a layer's unit sphere): 1 at it, fading over about \`reach\`
float bioNear(vec3 q, vec3 at, float reach) {
    vec3 d = q - at;
    return exp(-dot(d, d) / (reach * reach));
}
`;

/** `GlslCommon` in WGSL */
const WgslCommon = /* wgsl */ `fn bioHash(c: vec3<f32>) -> f32 {
    var p = fract(c * vec3<f32>(0.1031, 0.1030, 0.0973));
    p = p + vec3<f32>(dot(p, p.yzx + vec3<f32>(33.33)));
    return fract((p.x + p.y) * p.z);
}

fn bioHash3(c: vec3<f32>) -> vec3<f32> {
    return vec3<f32>(bioHash(c), bioHash(c + vec3<f32>(17.0, 59.0, 11.0)), bioHash(c + vec3<f32>(37.0, 7.0, 83.0)));
}

fn bioNoise(p: vec3<f32>) -> f32 {
    let c = floor(p);
    let f = fract(p);
    let u = f * f * (vec3<f32>(3.0) - 2.0 * f);
    let n000 = bioHash(c);
    let n100 = bioHash(c + vec3<f32>(1.0, 0.0, 0.0));
    let n010 = bioHash(c + vec3<f32>(0.0, 1.0, 0.0));
    let n110 = bioHash(c + vec3<f32>(1.0, 1.0, 0.0));
    let n001 = bioHash(c + vec3<f32>(0.0, 0.0, 1.0));
    let n101 = bioHash(c + vec3<f32>(1.0, 0.0, 1.0));
    let n011 = bioHash(c + vec3<f32>(0.0, 1.0, 1.0));
    let n111 = bioHash(c + vec3<f32>(1.0, 1.0, 1.0));
    let a = mix(mix(n000, n100, u.x), mix(n010, n110, u.x), u.y);
    let b = mix(mix(n001, n101, u.x), mix(n011, n111, u.x), u.y);
    return mix(a, b, u.z);
}

fn bioFbm(q: vec3<f32>) -> f32 {
    var p = q;
    var v = 0.0;
    var a = 0.5;
    for (var o = 0; o < 3; o++) {
        v += a * bioNoise(p);
        p = p * 2.07 + vec3<f32>(5.1, 1.3, 7.7);
        a *= 0.5;
    }
    return v / 0.875;
}

// where \`ray\` leaves the sphere of \`radius\` camera distances around the target: a unit direction from the target
fn bioSphere(i: BackgroundInput, ray: vec3<f32>, radius: f32) -> vec3<f32> {
    let o = (i.cameraPosition - i.cameraTarget) / max(i.cameraDistance, 1e-6);
    let b = dot(o, ray);
    let c = dot(o, o) - radius * radius;
    let t = -b + sqrt(max(b * b - c, 0.0));
    return normalize(o + ray * t);
}

// the ray through the pointer, as the wrapper's through a pixel
fn bioPointerRay(i: BackgroundInput) -> vec3<f32> {
    let right = normalize(cross(i.cameraDirection, i.cameraUp));
    let t = tan(i.fov * 0.5);
    let ndc = i.pointer * 2.0 - vec2<f32>(1.0);
    return normalize(i.cameraDirection + right * (ndc.x * t * i.resolution.x / i.resolution.y) + i.cameraUp * (ndc.y * t));
}

// how near \`q\` is to \`at\` (both on a layer's unit sphere): 1 at it, fading over about \`reach\`
fn bioNear(q: vec3<f32>, at: vec3<f32>, reach: f32) -> f32 {
    let d = q - at;
    return exp(-dot(d, d) / (reach * reach));
}
`;

/**
 * Inside a cell: the cytoplasm around the scene, membrane folds and lamellae far away, mitochondria in the middle,
 * vesicles near and drifting, those by the pointer a little brighter (more while a button is held)
 */
export const CellPreset: ShaderBackgroundPreset = {
  id: 'cell',
  label: 'Inside a Cell',
  description: 'The cytoplasm around the scene: membranes, mitochondria and drifting vesicles, brighter by the pointer',
  params: {
    cytoplasm: colorParam(0.16, 0.22, 0.3),
    membrane: colorParam(0.55, 0.7, 0.8),
    organelle: colorParam(0.75, 0.45, 0.4, 'Mitochondria'),
    vesicle: colorParam(0.85, 0.9, 0.7),
    density: PD.Numeric(0.08, { min: 0, max: 0.5, step: 0.01 }, { description: 'How many vesicles' }),
    drift: PD.Numeric(1, { min: 0, max: 5, step: 0.1 }, { description: 'How fast the vesicles drift' }),
    scale: PD.Numeric(1, { min: 0.25, max: 4, step: 0.05 }, { description: 'The size of what is in the cell' }),
  },
  luminance: 0.05,
  glsl: /* glsl */ `${GlslCommon}
// mitochondria: capsules of a few cells of a jittered grid at \`freq\`: their fill, and the folds across their axis
vec2 cellMitochondria(vec3 q, float freq) {
    vec3 p = q * freq;
    vec3 c = floor(p);
    vec2 m = vec2(0.0);
    for (int x = -1; x <= 1; x++) {
        for (int y = -1; y <= 1; y++) {
            for (int z = -1; z <= 1; z++) {
                vec3 n = c + vec3(float(x), float(y), float(z));
                vec3 h = bioHash3(n + 101.0);
                if (h.x > 0.35) continue;
                vec3 site = n + 0.3 + 0.4 * h;
                vec3 axis = normalize(bioHash3(n + 211.0) - 0.5 + 1e-3);
                vec3 rel = p - site;
                float s = clamp(dot(rel, axis), -0.35, 0.35);
                float d = length(rel - axis * s) / 0.16;
                float fill = 1.0 - smoothstep(0.8, 1.0, d);
                if (fill > m.x) m = vec2(fill, 0.5 + 0.5 * sin(dot(rel, axis) * 40.0));
            }
        }
    }
    return m;
}

// vesicles: balls with a brighter rim, in \`density\` of the cells of a jittered grid at \`freq\`, drifting by
// \`offset\`, seen along \`ray\` from a camera looking along \`view\` (round on the screen)
float cellVesicles(vec3 q, vec3 ray, vec3 view, float freq, float density, vec3 offset) {
    vec3 p = q * freq + offset;
    vec3 c = floor(p);
    float v = 0.0;
    for (int x = -1; x <= 1; x++) {
        for (int y = -1; y <= 1; y++) {
            for (int z = -1; z <= 1; z++) {
                vec3 n = c + vec3(float(x), float(y), float(z));
                vec3 h = bioHash3(n);
                if (h.x > density) continue;
                vec3 site = n + 0.25 + 0.5 * bioHash3(n + 53.0);
                vec3 rel = site - p;
                // where the ray crosses the plane through the site facing the camera: round on the screen
                float along = dot(rel, view) / dot(ray, view);
                float d = length(rel - ray * along) / (0.18 + 0.14 * h.y);
                // faded out with its depth from the layer (its sphere: around \`offset\`, of radius \`freq\`), the same
                // over its disc, before it can leave the cells searched (no cut edges)
                float fade = 1.0 - smoothstep(0.3, 0.55, abs(length(site - offset) - freq));
                v = max(v, (1.0 - smoothstep(0.85, 1.0, d)) * (0.45 + 0.55 * smoothstep(0.5, 0.95, d)) * fade);
            }
        }
    }
    return v;
}

vec4 background(BackgroundInput i) {
    float s = i.params.scale;
    float t = i.time * i.params.drift;
    vec3 qFar = bioSphere(i, i.ray, 4.0);
    vec3 qMid = bioSphere(i, i.ray, 3.2);
    // the cytoplasm, uneven; a membrane fold where it crosses a level
    float cloud = bioFbm(qFar * 2.0 / s + vec3(0.0, 0.0, 0.02 * t));
    vec3 color = i.params.cytoplasm * (0.75 + 0.5 * cloud);
    color = mix(color, i.params.membrane, (1.0 - smoothstep(0.0, 0.035, abs(cloud - 0.55))) * 0.7);
    // lamellae of the reticulum in places
    float band = abs(fract(bioFbm(qMid * 2.5 / s) * 6.0) - 0.5);
    float lamellae = (1.0 - smoothstep(0.03, 0.08, band)) * smoothstep(0.55, 0.7, bioNoise(qMid * 1.5 / s + 3.0));
    color = mix(color, i.params.membrane, lamellae * 0.35);
    vec2 m = cellMitochondria(qMid, 4.0 / s);
    color = mix(color, i.params.organelle * (0.75 + 0.35 * m.y), m.x * 0.9);
    // vesicles on two near spheres, those near the pointer a little brighter
    vec3 qNear = bioSphere(i, i.ray, 2.0);
    float v = cellVesicles(qNear, i.ray, i.cameraDirection, 8.0 / s, i.params.density, vec3(0.0, 0.1 * t, 0.05 * t));
    float v2 = cellVesicles(bioSphere(i, i.ray, 2.6), i.ray, i.cameraDirection, 11.0 / s, i.params.density, vec3(0.07 * t, 0.0, 0.03 * t));
    float glow = bioNear(qNear, bioSphere(i, bioPointerRay(i), 2.0), 0.25) * (i.pointerDown ? 0.25 : 0.15);
    color = mix(color, i.params.vesicle * (1.0 + glow), max(v, 0.6 * v2));
    return vec4(color, 1.0);
}`,
  wgsl: /* wgsl */ `${WgslCommon}
// mitochondria: capsules of a few cells of a jittered grid at \`freq\`: their fill, and the folds across their axis
fn cellMitochondria(q: vec3<f32>, freq: f32) -> vec2<f32> {
    let p = q * freq;
    let c = floor(p);
    var m = vec2<f32>(0.0);
    for (var x = -1; x <= 1; x++) {
        for (var y = -1; y <= 1; y++) {
            for (var z = -1; z <= 1; z++) {
                let n = c + vec3<f32>(f32(x), f32(y), f32(z));
                let h = bioHash3(n + vec3<f32>(101.0));
                if (h.x > 0.35) { continue; }
                let site = n + vec3<f32>(0.3) + 0.4 * h;
                let axis = normalize(bioHash3(n + vec3<f32>(211.0)) - vec3<f32>(0.5) + vec3<f32>(1e-3));
                let rel = p - site;
                let s = clamp(dot(rel, axis), -0.35, 0.35);
                let d = length(rel - axis * s) / 0.16;
                let fill = 1.0 - smoothstep(0.8, 1.0, d);
                if (fill > m.x) { m = vec2<f32>(fill, 0.5 + 0.5 * sin(dot(rel, axis) * 40.0)); }
            }
        }
    }
    return m;
}

// vesicles: balls with a brighter rim, in \`density\` of the cells of a jittered grid at \`freq\`, drifting by
// \`offset\`, seen along \`ray\` from a camera looking along \`view\` (round on the screen)
fn cellVesicles(q: vec3<f32>, ray: vec3<f32>, view: vec3<f32>, freq: f32, density: f32, offset: vec3<f32>) -> f32 {
    let p = q * freq + offset;
    let c = floor(p);
    var v = 0.0;
    for (var x = -1; x <= 1; x++) {
        for (var y = -1; y <= 1; y++) {
            for (var z = -1; z <= 1; z++) {
                let n = c + vec3<f32>(f32(x), f32(y), f32(z));
                let h = bioHash3(n);
                if (h.x > density) { continue; }
                let site = n + vec3<f32>(0.25) + 0.5 * bioHash3(n + vec3<f32>(53.0));
                let rel = site - p;
                // where the ray crosses the plane through the site facing the camera: round on the screen
                let along = dot(rel, view) / dot(ray, view);
                let d = length(rel - ray * along) / (0.18 + 0.14 * h.y);
                // faded out with its depth from the layer (its sphere: around \`offset\`, of radius \`freq\`), the same
                // over its disc, before it can leave the cells searched (no cut edges)
                let fade = 1.0 - smoothstep(0.3, 0.55, abs(length(site - offset) - freq));
                v = max(v, (1.0 - smoothstep(0.85, 1.0, d)) * (0.45 + 0.55 * smoothstep(0.5, 0.95, d)) * fade);
            }
        }
    }
    return v;
}

fn background(i: BackgroundInput) -> vec4<f32> {
    let s = i.params.scale;
    let t = i.time * i.params.drift;
    let qFar = bioSphere(i, i.ray, 4.0);
    let qMid = bioSphere(i, i.ray, 3.2);
    // the cytoplasm, uneven; a membrane fold where it crosses a level
    let cloud = bioFbm(qFar * 2.0 / s + vec3<f32>(0.0, 0.0, 0.02 * t));
    var color = i.params.cytoplasm * (0.75 + 0.5 * cloud);
    color = mix(color, i.params.membrane, (1.0 - smoothstep(0.0, 0.035, abs(cloud - 0.55))) * 0.7);
    // lamellae of the reticulum in places
    let band = abs(fract(bioFbm(qMid * 2.5 / s) * 6.0) - 0.5);
    let lamellae = (1.0 - smoothstep(0.03, 0.08, band)) * smoothstep(0.55, 0.7, bioNoise(qMid * 1.5 / s + vec3<f32>(3.0)));
    color = mix(color, i.params.membrane, lamellae * 0.35);
    let m = cellMitochondria(qMid, 4.0 / s);
    color = mix(color, i.params.organelle * (0.75 + 0.35 * m.y), m.x * 0.9);
    // vesicles on two near spheres, those near the pointer a little brighter
    let qNear = bioSphere(i, i.ray, 2.0);
    let v = cellVesicles(qNear, i.ray, i.cameraDirection, 8.0 / s, i.params.density, vec3<f32>(0.0, 0.1 * t, 0.05 * t));
    let v2 = cellVesicles(bioSphere(i, i.ray, 2.6), i.ray, i.cameraDirection, 11.0 / s, i.params.density, vec3<f32>(0.07 * t, 0.0, 0.03 * t));
    let glow = bioNear(qNear, bioSphere(i, bioPointerRay(i), 2.0), 0.25) * select(0.15, 0.25, i.pointerDown);
    color = mix(color, i.params.vesicle * (1.0 + glow), max(v, 0.6 * v2));
    return vec4<f32>(color, 1.0);
}`,
};

/**
 * A tissue of cells (an epithelium, as stained for a slide): Voronoi cells on a sphere around the scene, a nucleus in
 * each (round on the screen), their membranes between them, each cell swelling a little in its own rhythm; the cell
 * under the pointer lit a little (more while a button is held)
 */
export const TissuePreset: ShaderBackgroundPreset = {
  id: 'tissue',
  label: 'Tissue',
  description: 'A tissue of cells around the scene, the cell under the pointer lit a little',
  params: {
    cell: colorParam(0.86, 0.72, 0.78),
    membrane: colorParam(0.62, 0.36, 0.5),
    nucleus: colorParam(0.36, 0.3, 0.6),
    breathing: PD.Numeric(0.5, { min: 0, max: 1, step: 0.05 }, { description: 'How much the cells swell' }),
    scale: PD.Numeric(1, { min: 0.25, max: 4, step: 0.05 }, { description: 'The size of the cells' }),
  },
  luminance: 0.5,
  glsl: /* glsl */ `${GlslCommon}
// the Voronoi cell of a jittered grid at \`p\`: the nearest site's grid cell and position, the nearest two distances
struct TissueCell {
    vec3 cell;
    vec3 site;
    float f1;
    float f2;
};

TissueCell tissueCell(vec3 p) {
    vec3 c = floor(p);
    TissueCell r;
    r.cell = c;
    r.site = c;
    r.f1 = 1e9;
    r.f2 = 1e9;
    for (int x = -1; x <= 1; x++) {
        for (int y = -1; y <= 1; y++) {
            for (int z = -1; z <= 1; z++) {
                vec3 n = c + vec3(float(x), float(y), float(z));
                vec3 site = n + 0.15 + 0.7 * bioHash3(n);
                float d = length(p - site);
                if (d < r.f1) {
                    r.f2 = r.f1;
                    r.f1 = d;
                    r.cell = n;
                    r.site = site;
                } else if (d < r.f2) {
                    r.f2 = d;
                }
            }
        }
    }
    return r;
}

// the distance of \`rel\` (a point from the ray's) across the ray, in the plane facing the camera: round on the screen
float tissueAcross(vec3 rel, vec3 ray, vec3 view) {
    return length(rel - ray * (dot(rel, view) / dot(ray, view)));
}

vec4 background(BackgroundInput i) {
    float freq = 6.0 / i.params.scale;
    vec3 p = bioSphere(i, i.ray, 3.5) * freq;
    TissueCell c = tissueCell(p);
    TissueCell at = tissueCell(bioSphere(i, bioPointerRay(i), 3.5) * freq);
    bool hovered = all(equal(c.cell, at.cell));
    float h = bioHash(c.cell + 7.0);
    float swell = 1.0 + i.params.breathing * 0.08 * sin(i.time * 0.8 + h * 6.2832);
    // the cell's body, each a little different
    vec3 color = i.params.cell * (0.92 + 0.12 * h);
    // its nucleus around the site, a darker nucleolus off its centre
    vec3 rel = c.site - p;
    float nucleus = 1.0 - smoothstep(0.24 * swell, 0.27 * swell, tissueAcross(rel, i.ray, i.cameraDirection));
    color = mix(color, i.params.nucleus, nucleus * 0.85);
    vec3 off = (bioHash3(c.cell + 31.0) - 0.5) * 0.12;
    float nucleolus = 1.0 - smoothstep(0.05, 0.07, tissueAcross(rel + off, i.ray, i.cameraDirection));
    color = mix(color, i.params.nucleus * 0.6, nucleolus * 0.8);
    // the membranes between the cells, the hovered one's a little wider
    float w = 0.05 * swell + (hovered ? 0.005 : 0.0);
    color = mix(color, i.params.membrane, 1.0 - smoothstep(w, w + 0.04, c.f2 - c.f1));
    if (hovered) color *= i.pointerDown ? 1.06 : 1.03;
    return vec4(color, 1.0);
}`,
  wgsl: /* wgsl */ `${WgslCommon}
// the Voronoi cell of a jittered grid at \`p\`: the nearest site's grid cell and position, the nearest two distances
struct TissueCell {
    cell: vec3<f32>,
    site: vec3<f32>,
    f1: f32,
    f2: f32,
};

fn tissueCell(p: vec3<f32>) -> TissueCell {
    let c = floor(p);
    var r = TissueCell(c, c, 1e9, 1e9);
    for (var x = -1; x <= 1; x++) {
        for (var y = -1; y <= 1; y++) {
            for (var z = -1; z <= 1; z++) {
                let n = c + vec3<f32>(f32(x), f32(y), f32(z));
                let site = n + vec3<f32>(0.15) + 0.7 * bioHash3(n);
                let d = length(p - site);
                if (d < r.f1) {
                    r.f2 = r.f1;
                    r.f1 = d;
                    r.cell = n;
                    r.site = site;
                } else if (d < r.f2) {
                    r.f2 = d;
                }
            }
        }
    }
    return r;
}

// the distance of \`rel\` (a point from the ray's) across the ray, in the plane facing the camera: round on the screen
fn tissueAcross(rel: vec3<f32>, ray: vec3<f32>, view: vec3<f32>) -> f32 {
    return length(rel - ray * (dot(rel, view) / dot(ray, view)));
}

fn background(i: BackgroundInput) -> vec4<f32> {
    let freq = 6.0 / i.params.scale;
    let p = bioSphere(i, i.ray, 3.5) * freq;
    let c = tissueCell(p);
    let at = tissueCell(bioSphere(i, bioPointerRay(i), 3.5) * freq);
    let hovered = all(c.cell == at.cell);
    let h = bioHash(c.cell + vec3<f32>(7.0));
    let swell = 1.0 + i.params.breathing * 0.08 * sin(i.time * 0.8 + h * 6.2832);
    // the cell's body, each a little different
    var color = i.params.cell * (0.92 + 0.12 * h);
    // its nucleus around the site, a darker nucleolus off its centre
    let rel = c.site - p;
    let nucleus = 1.0 - smoothstep(0.24 * swell, 0.27 * swell, tissueAcross(rel, i.ray, i.cameraDirection));
    color = mix(color, i.params.nucleus, nucleus * 0.85);
    let off = (bioHash3(c.cell + vec3<f32>(31.0)) - vec3<f32>(0.5)) * 0.12;
    let nucleolus = 1.0 - smoothstep(0.05, 0.07, tissueAcross(rel + off, i.ray, i.cameraDirection));
    color = mix(color, i.params.nucleus * 0.6, nucleolus * 0.8);
    // the membranes between the cells, the hovered one's a little wider
    let w = 0.05 * swell + select(0.0, 0.005, hovered);
    color = mix(color, i.params.membrane, 1.0 - smoothstep(w, w + 0.04, c.f2 - c.f1));
    if (hovered) { color = color * select(1.03, 1.06, i.pointerDown); }
    return vec4<f32>(color, 1.0);
}`,
};

/**
 * A blood stream: red cells (tilted discs, paler in their middle) and a few white ones drifting past in layers, the
 * flow along a world axis; those by the pointer a little lighter (more while a button is held)
 */
export const BloodPreset: ShaderBackgroundPreset = {
  id: 'blood',
  label: 'Blood Stream',
  description: 'Red and white blood cells drifting past, lighter by the pointer',
  params: {
    plasma: colorParam(0.16, 0.03, 0.04),
    redCell: colorParam(0.9, 0.2, 0.18, 'Red Cells'),
    whiteCell: colorParam(0.92, 0.88, 0.84, 'White Cells'),
    platelet: colorParam(0.86, 0.78, 0.55, 'Platelets'),
    density: PD.Numeric(0.3, { min: 0, max: 1, step: 0.05 }, { description: 'How many cells' }),
    flow: PD.Numeric(1, { min: 0, max: 5, step: 0.1 }, { description: 'How fast the cells drift' }),
    tumble: PD.Numeric(0.3, { min: 0, max: 2, step: 0.05 }, { description: 'How fast the cells tumble' }),
    scale: PD.Numeric(1, { min: 0.25, max: 4, step: 0.05 }, { description: 'The size of the cells' }),
  },
  luminance: 0.05,
  glsl: /* glsl */ `${GlslCommon}
// a smooth union of two distances, over \`k\`
float bloodSmin(float a, float b, float k) {
    float h = clamp(0.5 + 0.5 * (b - a) / k, 0.0, 1.0);
    return mix(b, a, h) - k * h * (1.0 - h);
}

// a red cell at \`x\` (in its radii, its axis y): biconcave, a thick rounded rim around a thin dimpled middle
float bloodRed(vec3 x) {
    float rho = length(x.xz);
    float rim = length(vec2(rho - 0.6, x.y)) - 0.3;
    float plate = max(rho - 0.68, abs(x.y) - 0.09);
    return bloodSmin(rim, plate, 0.18);
}

// a platelet: a small wrinkled body with a few tapering arms, by \`seed\`
float bloodPlatelet(vec3 x, vec3 seed) {
    float d = length(x) - 0.45 + 0.1 * bioNoise(x * 4.0 + seed * 7.0);
    for (int a = 0; a < 5; a++) {
        vec3 dir = normalize(bioHash3(seed + float(a) * 13.0) - 0.5 + 1e-3);
        float len = 0.7 + 0.5 * bioHash(seed + float(a) * 29.0);
        float along = clamp(dot(x, dir), 0.0, len);
        d = bloodSmin(d, length(x - dir * along) - 0.09 * (1.0 - 0.6 * along / len), 0.15);
    }
    return d;
}

// a white cell: a sphere covered in short rounded villi, a bump around each site of a jittered grid near its surface
// (the distance scaled down: the bumps make it no exact distance); away from the surface the sphere's alone
float bloodWhite(vec3 x, vec3 seed) {
    float r = length(x);
    if (r > 1.05) return r - 0.98;
    if (r < 0.6) return r - 0.85;
    vec3 p = x * 4.5 + seed * 3.0;
    vec3 c = floor(p);
    float f1 = 1e9;
    for (int ix = -1; ix <= 1; ix++) {
        for (int iy = -1; iy <= 1; iy++) {
            for (int iz = -1; iz <= 1; iz++) {
                vec3 n = c + vec3(float(ix), float(iy), float(iz));
                f1 = min(f1, length(p - (n + 0.2 + 0.6 * bioHash3(n + 17.0))));
            }
        }
    }
    float villi = 1.0 - smoothstep(0.1, 0.42, f1);
    return (r - 0.84 - 0.14 * villi) * 0.7;
}

// \`v\` turned by \`angle\` about the unit \`spin\` (Rodrigues)
vec3 bloodTurn(vec3 v, vec3 spin, float angle) {
    float c = cos(angle);
    return v * c + cross(spin, v) * sin(angle) + spin * (dot(spin, v) * (1.0 - c));
}

float bloodShape(vec3 x, float kind, vec3 seed) {
    if (kind < 0.5) return bloodRed(x);
    if (kind < 1.5) return bloodPlatelet(x, seed);
    return bloodWhite(x, seed);
}

// the cells of one layer: \`density\` of the cells of a jittered grid at \`freq\` (its sphere around \`offset\`, of radius
// \`freq\`), red cells, a few platelets and white cells, each ray-marched in its own frame and lit by the scene's lights.
// rgb its colour, a its cover
vec4 bloodCells(BackgroundInput i, vec3 q, float freq, vec3 offset, float density) {
    vec3 ray = i.ray;
    vec3 p = q * freq + offset;
    vec3 c = floor(p);
    // the two nearest cells, the front one over the other: a fading cell lets the one behind show
    vec4 front = vec4(0.0);
    float frontT = 1e9;
    vec4 back = vec4(0.0);
    float backT = 1e9;
    for (int x = -1; x <= 1; x++) {
        for (int y = -1; y <= 1; y++) {
            for (int z = -1; z <= 1; z++) {
                vec3 n = c + vec3(float(x), float(y), float(z));
                vec3 h = bioHash3(n);
                if (h.x > density) continue;
                vec3 site = n + 0.25 + 0.5 * bioHash3(n + 53.0);
                // faded with its depth from the layer, the same over the cell, before it can leave the cells searched
                float fade = 1.0 - smoothstep(0.1, 0.5, abs(length(site - offset) - freq));
                if (fade <= 0.0) continue;
                float kind = h.z > 0.97 ? 2.0 : (h.z > 0.9 ? 1.0 : 0.0);
                float size = kind > 1.5 ? 0.34 : (kind > 0.5 ? 0.2 : 0.3);
                float bound = kind > 1.5 ? 1.0 : (kind > 0.5 ? 1.3 : 0.95);
                // the cell's frame, by its hash, tumbling slowly about an axis of its own; the ray in it, in its radii
                vec3 axis = normalize(bioHash3(n + 91.0) - 0.5 + 1e-3);
                vec3 u = normalize(cross(axis, abs(axis.x) < 0.9 ? vec3(1.0, 0.0, 0.0) : vec3(0.0, 1.0, 0.0)));
                vec3 spin = normalize(bioHash3(n + 71.0) - 0.5 + 1e-3);
                float angle = i.time * i.params.tumble * (0.4 + h.y);
                axis = bloodTurn(axis, spin, angle);
                u = bloodTurn(u, spin, angle);
                vec3 w = cross(axis, u);
                vec3 rel = p - site;
                vec3 o = vec3(dot(rel, u), dot(rel, axis), dot(rel, w)) / size;
                vec3 d = vec3(dot(ray, u), dot(ray, axis), dot(ray, w));
                float b = dot(o, d);
                float disc = b * b - dot(o, o) + bound * bound;
                if (disc <= 0.0) continue;
                float t = -b - sqrt(disc);
                float end = -b + sqrt(disc);
                if (t * size >= backT) continue;
                // marched to its surface; the closest it came, for a soft outline where it misses by a little
                bool hit = false;
                float closest = 1e9;
                for (int k = 0; k < 96; k++) {
                    float dist = bloodShape(o + d * t, kind, n);
                    closest = min(closest, dist);
                    if (dist < 0.002) {
                        hit = true;
                        break;
                    }
                    t += dist;
                    if (t > end) break;
                }
                float cover = hit ? 1.0 : 1.0 - smoothstep(0.0, 0.03, closest);
                float depth = t * size;
                if (cover <= 0.0 || depth >= backT) continue;
                vec3 at = o + d * min(t, end);
                // its normal by the shape's gradient (a tetrahedron's four samples), back in the layer's frame
                vec2 e = vec2(0.01, -0.01);
                vec3 g = e.xyy * bloodShape(at + e.xyy, kind, n) + e.yyx * bloodShape(at + e.yyx, kind, n) +
                    e.yxy * bloodShape(at + e.yxy, kind, n) + e.xxx * bloodShape(at + e.xxx, kind, n);
                vec3 nl = normalize(g);
                vec3 normal = normalize(u * nl.x + axis * nl.y + w * nl.z);
                // creases darker (the dimple, between the villi): how open the space just off the surface is
                float open = clamp(bloodShape(at + nl * 0.15, kind, n) / 0.15, 0.0, 1.0);
                vec3 lit = i.ambientColor * (0.45 + 0.55 * open);
                vec3 shine = vec3(0.0);
                for (int k = 0; k < ${MaxLightCount}; k++) {
                    if (k >= i.lightCount) break;
                    vec3 l = i.lightDirection[k];
                    lit += i.lightColor[k] * max(dot(normal, l), 0.0) * (0.6 + 0.4 * open);
                    shine += i.lightColor[k] * pow(max(dot(reflect(ray, normal), l), 0.0), 20.0);
                }
                vec3 base = kind > 1.5 ? i.params.whiteCell : (kind > 0.5 ? i.params.platelet : i.params.redCell);
                vec4 cell = vec4(base * lit + shine * 0.3, cover * fade);
                if (depth < frontT) {
                    back = front;
                    backT = frontT;
                    front = cell;
                    frontT = depth;
                } else {
                    back = cell;
                    backT = depth;
                }
            }
        }
    }
    float a = front.a + back.a * (1.0 - front.a);
    vec3 rgb = front.rgb * front.a + back.rgb * (back.a * (1.0 - front.a));
    return a > 0.0 ? vec4(rgb / a, a) : vec4(0.0);
}

vec4 background(BackgroundInput i) {
    float s = i.params.scale;
    vec3 flow = vec3(0.9, 0.15, 0.4) * (i.time * 0.08 * i.params.flow);
    vec3 pointerRay = bioPointerRay(i);
    float lift = i.pointerDown ? 0.2 : 0.12;
    vec3 far = bioSphere(i, i.ray, 4.0);
    vec3 color = i.params.plasma * (0.8 + 0.4 * bioFbm(far * 2.0 + flow * 0.1));
    // the layers back to front, each over the last
    for (int k = 0; k < 3; k++) {
        float layer = float(2 - k);
        float radius = 2.0 + 0.7 * layer;
        float freq = (5.0 + 2.0 * layer) / s;
        vec3 q = bioSphere(i, i.ray, radius);
        vec4 cell = bloodCells(i, q, freq, flow * (1.0 + 0.2 * layer), i.params.density);
        // the farther layers a little darker, in the plasma; those near the pointer a little lighter
        float near = bioNear(q, bioSphere(i, pointerRay, radius), 0.22) * lift;
        color = mix(color, cell.rgb * (1.0 - 0.18 * layer) * (1.0 + near), cell.a);
    }
    return vec4(color, 1.0);
}`,
  wgsl: /* wgsl */ `${WgslCommon}
// a smooth union of two distances, over \`k\`
fn bloodSmin(a: f32, b: f32, k: f32) -> f32 {
    let h = clamp(0.5 + 0.5 * (b - a) / k, 0.0, 1.0);
    return mix(b, a, h) - k * h * (1.0 - h);
}

// a red cell at \`x\` (in its radii, its axis y): biconcave, a thick rounded rim around a thin dimpled middle
fn bloodRed(x: vec3<f32>) -> f32 {
    let rho = length(x.xz);
    let rim = length(vec2<f32>(rho - 0.6, x.y)) - 0.3;
    let plate = max(rho - 0.68, abs(x.y) - 0.09);
    return bloodSmin(rim, plate, 0.18);
}

// a platelet: a small wrinkled body with a few tapering arms, by \`seed\`
fn bloodPlatelet(x: vec3<f32>, seed: vec3<f32>) -> f32 {
    var d = length(x) - 0.45 + 0.1 * bioNoise(x * 4.0 + seed * 7.0);
    for (var a = 0; a < 5; a++) {
        let dir = normalize(bioHash3(seed + vec3<f32>(f32(a) * 13.0)) - vec3<f32>(0.5) + vec3<f32>(1e-3));
        let len = 0.7 + 0.5 * bioHash(seed + vec3<f32>(f32(a) * 29.0));
        let along = clamp(dot(x, dir), 0.0, len);
        d = bloodSmin(d, length(x - dir * along) - 0.09 * (1.0 - 0.6 * along / len), 0.15);
    }
    return d;
}

// a white cell: a sphere covered in short rounded villi, a bump around each site of a jittered grid near its surface
// (the distance scaled down: the bumps make it no exact distance); away from the surface the sphere's alone
fn bloodWhite(x: vec3<f32>, seed: vec3<f32>) -> f32 {
    let r = length(x);
    if (r > 1.05) { return r - 0.98; }
    if (r < 0.6) { return r - 0.85; }
    let p = x * 4.5 + seed * 3.0;
    let c = floor(p);
    var f1 = 1e9;
    for (var ix = -1; ix <= 1; ix++) {
        for (var iy = -1; iy <= 1; iy++) {
            for (var iz = -1; iz <= 1; iz++) {
                let n = c + vec3<f32>(f32(ix), f32(iy), f32(iz));
                f1 = min(f1, length(p - (n + vec3<f32>(0.2) + 0.6 * bioHash3(n + vec3<f32>(17.0)))));
            }
        }
    }
    let villi = 1.0 - smoothstep(0.1, 0.42, f1);
    return (r - 0.84 - 0.14 * villi) * 0.7;
}

// \`v\` turned by \`angle\` about the unit \`spin\` (Rodrigues)
fn bloodTurn(v: vec3<f32>, spin: vec3<f32>, angle: f32) -> vec3<f32> {
    let c = cos(angle);
    return v * c + cross(spin, v) * sin(angle) + spin * (dot(spin, v) * (1.0 - c));
}

fn bloodShape(x: vec3<f32>, kind: f32, seed: vec3<f32>) -> f32 {
    if (kind < 0.5) { return bloodRed(x); }
    if (kind < 1.5) { return bloodPlatelet(x, seed); }
    return bloodWhite(x, seed);
}

// the cells of one layer: \`density\` of the cells of a jittered grid at \`freq\` (its sphere around \`offset\`, of radius
// \`freq\`), red cells, a few platelets and white cells, each ray-marched in its own frame and lit by the scene's lights.
// rgb its colour, a its cover
fn bloodCells(i: BackgroundInput, q: vec3<f32>, freq: f32, offset: vec3<f32>, density: f32) -> vec4<f32> {
    let ray = i.ray;
    let p = q * freq + offset;
    let c = floor(p);
    // the two nearest cells, the front one over the other: a fading cell lets the one behind show
    var front = vec4<f32>(0.0);
    var frontT = 1e9;
    var back = vec4<f32>(0.0);
    var backT = 1e9;
    for (var x = -1; x <= 1; x++) {
        for (var y = -1; y <= 1; y++) {
            for (var z = -1; z <= 1; z++) {
                let n = c + vec3<f32>(f32(x), f32(y), f32(z));
                let h = bioHash3(n);
                if (h.x > density) { continue; }
                let site = n + vec3<f32>(0.25) + 0.5 * bioHash3(n + vec3<f32>(53.0));
                // faded with its depth from the layer, the same over the cell, before it can leave the cells searched
                let fade = 1.0 - smoothstep(0.1, 0.5, abs(length(site - offset) - freq));
                if (fade <= 0.0) { continue; }
                let kind = select(select(0.0, 1.0, h.z > 0.9), 2.0, h.z > 0.97);
                let size = select(select(0.3, 0.2, kind > 0.5), 0.34, kind > 1.5);
                let bound = select(select(0.95, 1.3, kind > 0.5), 1.0, kind > 1.5);
                // the cell's frame, by its hash, tumbling slowly about an axis of its own; the ray in it, in its radii
                let axis0 = normalize(bioHash3(n + vec3<f32>(91.0)) - vec3<f32>(0.5) + vec3<f32>(1e-3));
                let u0 = normalize(cross(axis0, select(vec3<f32>(0.0, 1.0, 0.0), vec3<f32>(1.0, 0.0, 0.0), abs(axis0.x) < 0.9)));
                let spin = normalize(bioHash3(n + vec3<f32>(71.0)) - vec3<f32>(0.5) + vec3<f32>(1e-3));
                let angle = i.time * i.params.tumble * (0.4 + h.y);
                let axis = bloodTurn(axis0, spin, angle);
                let u = bloodTurn(u0, spin, angle);
                let w = cross(axis, u);
                let rel = p - site;
                let o = vec3<f32>(dot(rel, u), dot(rel, axis), dot(rel, w)) / size;
                let d = vec3<f32>(dot(ray, u), dot(ray, axis), dot(ray, w));
                let b = dot(o, d);
                let disc = b * b - dot(o, o) + bound * bound;
                if (disc <= 0.0) { continue; }
                var t = -b - sqrt(disc);
                let end = -b + sqrt(disc);
                if (t * size >= backT) { continue; }
                // marched to its surface; the closest it came, for a soft outline where it misses by a little
                var hit = false;
                var closest = 1e9;
                for (var k = 0; k < 96; k++) {
                    let dist = bloodShape(o + d * t, kind, n);
                    closest = min(closest, dist);
                    if (dist < 0.002) {
                        hit = true;
                        break;
                    }
                    t += dist;
                    if (t > end) { break; }
                }
                let cover = select(1.0 - smoothstep(0.0, 0.03, closest), 1.0, hit);
                let depth = t * size;
                if (cover <= 0.0 || depth >= backT) { continue; }
                let at = o + d * min(t, end);
                // its normal by the shape's gradient (a tetrahedron's four samples), back in the layer's frame
                let e = vec2<f32>(0.01, -0.01);
                let g = e.xyy * bloodShape(at + e.xyy, kind, n) + e.yyx * bloodShape(at + e.yyx, kind, n) +
                    e.yxy * bloodShape(at + e.yxy, kind, n) + e.xxx * bloodShape(at + e.xxx, kind, n);
                let nl = normalize(g);
                let normal = normalize(u * nl.x + axis * nl.y + w * nl.z);
                // creases darker (the dimple, between the villi): how open the space just off the surface is
                let open = clamp(bloodShape(at + nl * 0.15, kind, n) / 0.15, 0.0, 1.0);
                var lit = i.ambientColor * (0.45 + 0.55 * open);
                var shine = vec3<f32>(0.0);
                for (var k = 0; k < ${MaxLightCount}; k++) {
                    if (k >= i.lightCount) { break; }
                    let l = i.lightDirection[k];
                    lit += i.lightColor[k] * max(dot(normal, l), 0.0) * (0.6 + 0.4 * open);
                    shine += i.lightColor[k] * pow(max(dot(reflect(ray, normal), l), 0.0), 20.0);
                }
                let base = select(select(i.params.redCell, i.params.platelet, kind > 0.5), i.params.whiteCell, kind > 1.5);
                let cell = vec4<f32>(base * lit + shine * 0.3, cover * fade);
                if (depth < frontT) {
                    back = front;
                    backT = frontT;
                    front = cell;
                    frontT = depth;
                } else {
                    back = cell;
                    backT = depth;
                }
            }
        }
    }
    let a = front.a + back.a * (1.0 - front.a);
    let rgb = front.rgb * front.a + back.rgb * (back.a * (1.0 - front.a));
    if (a <= 0.0) { return vec4<f32>(0.0); }
    return vec4<f32>(rgb / a, a);
}

fn background(i: BackgroundInput) -> vec4<f32> {
    let s = i.params.scale;
    let flow = vec3<f32>(0.9, 0.15, 0.4) * (i.time * 0.08 * i.params.flow);
    let pointerRay = bioPointerRay(i);
    let lift = select(0.12, 0.2, i.pointerDown);
    let far = bioSphere(i, i.ray, 4.0);
    var color = i.params.plasma * (0.8 + 0.4 * bioFbm(far * 2.0 + flow * 0.1));
    // the layers back to front, each over the last
    for (var k = 0; k < 3; k++) {
        let layer = f32(2 - k);
        let radius = 2.0 + 0.7 * layer;
        let freq = (5.0 + 2.0 * layer) / s;
        let q = bioSphere(i, i.ray, radius);
        let cell = bloodCells(i, q, freq, flow * (1.0 + 0.2 * layer), i.params.density);
        // the farther layers a little darker, in the plasma; those near the pointer a little lighter
        let near = bioNear(q, bioSphere(i, pointerRay, radius), 0.22) * lift;
        color = mix(color, cell.rgb * (1.0 - 0.18 * layer) * (1.0 + near), cell.a);
    }
    return vec4<f32>(color, 1.0);
}`,
};

/** The biology presets, after the others in the default list */
export const BiologyShaderBackgroundPresets: readonly ShaderBackgroundPreset[] = [
  CellPreset,
  TissuePreset,
  BloodPreset,
];
