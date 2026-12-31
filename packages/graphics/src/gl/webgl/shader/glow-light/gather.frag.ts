/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { common } from '../chunks/common.glsl.js';

/**
 * The glow light on the opaque scene: per pixel, 7x7 reads of the cells a cell apart around it (filtered: smooth as
 * the pixel moves), each a point light at the read's position and the cells' distance: `1 / (1 + q^2)^2` with `q` the
 * 3D distance by the radius, ending between two and three radii, a normal factor from the depth; by the cell's area in
 * the scene. Scaled by the receiver's brightness (`0.2 + 0.8 * luma`), not on emitters (their own emission), fogged.
 * With `dTransparentReceiver` on the transparent front surface: its depth (packed with its alpha), its colour
 * premultiplied, its own emission the transparent emitters'
 */
export const gather_frag = `
precision highp float;
precision highp int;

${common}

const vec3 Luma = vec3(0.2126, 0.7152, 0.0722);

float getDepth(const in vec2 coords) {
    #if defined(dTransparentReceiver)
        return unpackRGBAToDepthWithAlpha(texture2D(tDepth, coords)).x;
    #elif defined(depthTextureSupport)
        return texture2D(tDepth, coords).r;
    #else
        return unpackRGBAToDepth(texture2D(tDepth, coords));
    #endif
}

// the view's rectangle (\`uBounds\`, inset by half a texel)
vec2 bounded(const in vec2 uv) {
    vec2 h = 0.5 * uTexSizeInv;
    return clamp(uv, uBounds.xy + h, uBounds.zw - h);
}

// the view position at \`uv\` and view distance \`z\` (\`uProjection\`: the x and y scale and offset of the projection)
vec3 viewPosition(const in vec2 uv, const in float z) {
    vec2 ndc = (uv - uBounds.xy) / (uBounds.zw - uBounds.xy) * 2.0 - 1.0;
    if (uIsOrtho == 1.0) return vec3((ndc - uProjection.zw) / uProjection.xy, -z);
    return vec3((ndc + uProjection.zw) * z / uProjection.xy, -z);
}

vec3 positionAt(const in vec2 uv) {
    float depth = getDepth(bounded(uv));
    return viewPosition(uv, -depthToViewZ(uIsOrtho, depth, uNear, uFar));
}

void main(void) {
    // the full-size uv of this pixel of the target (half the size, or the full; the view from its first), at the centre
    // of the first full-size pixel it covers (\`uSampleShift\`): at half the size its centre falls between four, the one
    // a read takes there decided by rounding, which a tile's size changes
    vec2 uv = uBounds.xy + (gl_FragCoord.xy + uSampleShift) * uOutSizeInv;
    float depth = getDepth(uv);
    // the background (the far plane, depth is reversed): nothing lit, at the far plane for the upsampling
    if (depth == 0.0) {
        gl_FragColor = vec4(0.0, 0.0, 0.0, 1.0);
        return;
    }
    float z = -depthToViewZ(uIsOrtho, depth, uNear, uFar);
    // at the near plane: a solid interior's cap where the near plane cuts a surface (\`dSolidInterior\`), no surface
    // of the scene: nothing lit
    if (z <= uNear * 1.001) {
        gl_FragColor = vec4(0.0);
        return;
    }
    vec3 p = viewPosition(uv, z);
    // the normal from the neighbours' positions, oriented to the camera
    vec3 n = normalize(cross(positionAt(uv + vec2(uTexSizeInv.x, 0.0)) - p, positionAt(uv + vec2(0.0, uTexSizeInv.y)) - p));
    if (dot(n, p) > 0.0) n = -n;

    // the cells around the pixel (the 7x7 about its own), each read once at its centre: a light per cell, faded by its
    // distance to the pixel (in cells, from 2 to 3): no cell enters or leaves at once, so no edge anywhere; those not
    // overlapping the view's rectangle skipped (a stereo eye its own; the last cells partly past the image kept)
    // the cells' count, whole: the inverse of the inverse lands above an integer (61.0000038 for 61), a phantom cell past
    // the last when the image is a multiple of the cell's size
    vec2 cellCount = floor(1.0 / uCellTexSizeInv + 0.5);
    // the frame's cells (\`uCellOffset\`: the target's first pixel into its first cell)
    vec2 cellShift = uCellOffset / uCellSize;
    vec2 cellPos = uv * uCellScale * cellCount + cellShift;
    vec2 cell0 = floor(cellPos);
    vec2 boundsMin = uBounds.xy * uCellScale * cellCount + cellShift;
    vec2 boundsMax = uBounds.zw * uCellScale * cellCount + cellShift;
    vec3 sum = vec3(0.0);
    for (int j = -3; j <= 3; ++j) {
        for (int i = -3; i <= 3; ++i) {
            vec2 center = cell0 + vec2(float(i), float(j)) + 0.5;
            vec2 corner = center - 0.5;
            if (corner.x < 0.0 || corner.y < 0.0 || corner.x >= cellCount.x || corner.y >= cellCount.y) continue;
            if (corner.x + 1.0 <= boundsMin.x || corner.y + 1.0 <= boundsMin.y || corner.x >= boundsMax.x || corner.y >= boundsMax.y) continue;
            float fade = 1.0 - smoothstep(2.0, 3.0, length(cellPos - center));
            if (fade <= 0.0) continue;
            vec2 cuv = center * uCellTexSizeInv;
            vec4 light = texture2D(tCells, cuv);
            float w = dot(light.rgb, Luma);
            if (w <= 0.0) continue;
            float lz = uNear + light.a / w * (uFar - uNear);
            #ifdef dCellPositions
                // the light where its emitters are in the cell: the same at any cell size
                vec2 puv = texture2D(tCellPositions, cuv).rg / w;
            #else
                vec2 puv = (center - cellShift) / (uCellScale * cellCount);
            #endif
            vec3 v = viewPosition(puv, lz) - p;
            float d = length(v);
            float q = d / uRadius;
            float f = 1.0 / ((1.0 + q * q) * (1.0 + q * q)) * (1.0 - smoothstep(2.0 * uRadius, 3.0 * uRadius, d));
            float nl = mix(0.7, 1.0, 0.5 + 0.5 * dot(n, v / max(d, 1e-4)));
            // the cell's side in the scene at its distance
            float side = uCellSize / (uIsOrtho == 1.0 ? uPixelScale : uPixelScale / lz);
            sum += light.rgb * f * nl * side * side * fade;
        }
    }
    // each cell a point light of its emitting area in atoms' disks (1.5 Å): the radius sets the reach, not the
    // brightness (a small emitter is as bright next to it at any radius)
    sum /= PI * 1.5 * 1.5;
    vec4 receiverColor = texture2D(tColor, uv);
    #ifdef dTransparentReceiver
        vec3 color = receiverColor.a > 0.0 ? receiverColor.rgb / receiverColor.a : receiverColor.rgb;
    #else
        vec3 color = receiverColor.rgb;
    #endif
    float receiver = (0.2 + 0.8 * dot(color, Luma)) * (1.0 - clamp(dot(texture2D(tEmissive, uv).rgb, Luma), 0.0, 1.0));
    float fog = 1.0 - smoothstep(uFogNear, uFogFar, z);
    // the view distance as a part of the near to the far plane, for the compose program's depth-aware upsampling
    gl_FragColor = vec4(uIntensity * receiver * fog * sum, clamp((z - uNear) / (uFar - uNear), 0.0, 1.0));
}
`;
