/**
 * Copyright (c) 2019-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Gianluca Tomasello <giagitom@gmail.com>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { common } from './chunks/common.glsl.js';
import { read_from_texture } from './chunks/read-from-texture.glsl.js';
import { common_vert_params } from './chunks/common-vert-params.glsl.js';
import { color_vert_params } from './chunks/color-vert-params.glsl.js';
import { common_clip } from './chunks/common-clip.glsl.js';
import { assign_color_varying } from './chunks/assign-color-varying.glsl.js';
import { assign_marker_varying } from './chunks/assign-marker-varying.glsl.js';
import { assign_clipping_varying } from './chunks/assign-clipping-varying.glsl.js';
import { assign_size } from './chunks/assign-size.glsl.js';
import { clip_instance } from './chunks/clip-instance.glsl.js';

export const text_vert = `
precision highp float;
precision highp int;

${common}
${read_from_texture}
${common_vert_params}
${color_vert_params}
${common_clip}

varying vec2 vTexCoord;

void main(void){
    #if defined(dInstanceData)
        readInstanceData();
    #endif

    // the item of the vertex (4 texels of \`tText\`) and its corner (4 vertices per item)
    int item = VertexID / 4;
    int corner = VertexID - item * 4;
    // the data vertex ('vertex' color, size): one per item
    int vertexId = item;
    vec4 textPosition, textFlags, textA, textB; // position and group, depth and tether, then corners or rectangles
    read_tText2(item * 4, textPosition, textFlags);
    read_tText2(item * 4 + 2, textA, textB);
    // an integer (\`rgb32f-i32\`; WebGL1 a float)
    GroupId group = readGroup_tText(item * 4);
    vec2 mapping;
    vec2 texCoord;
    if (textFlags.y > 0.5) {
        // a tether: its four corners, no glyph
        mapping = corner == 0 ? textA.xy : (corner == 1 ? textA.zw : (corner == 2 ? textB.xy : textB.zw));
        texCoord = vec2(-1e5);
    } else {
        // a glyph (texture coordinates in texels) or background (negative ones): top left, bottom left, top right,
        // bottom right of its rectangles
        bool right = corner >= 2;
        bool top = corner == 0 || corner == 2;
        mapping = vec2(right ? textA.z : textA.x, top ? textA.y : textA.w);
        texCoord = vec2(right ? textB.z : textB.x, top ? textB.y : textB.w);
    }

    ${assign_color_varying}
    ${assign_marker_varying}
    ${assign_clipping_varying}
    ${assign_size}

    vTexCoord = texCoord;

    float scale = uModelScale;

    // the position transformed, not the matrices multiplied first
    vec4 world = uObjectTransform * (aTransform * vec4(textPosition.xyz, 1.0));
    vec4 mvPosition = uHasEyeCamera ? uModelViewEye * world : uModelView * world;

    vModelPosition = (uModel * world).xyz; // for clipping in frag shader

    // a unit of the text's size and offsets in view units: the world's, or constant on screen (\`uScreenSize\` CSS
    // pixels) by the size of a CSS pixel at the label's depth; the item's depth (\`textFlags.x\`) stays in world
    // units (text.md §1)
    bool screenSized = uScreenSize > 0.0;
    float sizeScale = screenSized ? uScreenSize * cssPixelSize(-mvPosition.z, uIsOrtho == 1.0, uProjection[1][1], uCssHeight) : scale;
    float offsetZ = uOffsetZ * sizeScale + textFlags.x * 0.95 * scale;

    vec4 mvCenter = vec4(mvPosition.xyz, 1.0);

    if (vTexCoord.x < 0.0) { // indicates background plane
        // move a bit to the back, taking distance to camera into account to avoid z-fighting
        offsetZ -= 0.001 * distance(uCameraPosition, (uProjection * mvCenter).xyz);
    }

    // apply Z offset in view space
    if (!uHasEyeCamera) {
        if (uIsOrtho == 1.0) {
            mvCenter.z += offsetZ;
        } else {
            mvCenter.xyz += normalize(-mvCenter.xyz) * offsetZ;
        }
    }

    if (uHasEyeCamera) {
        mvCenter = uModelView * uInvModelViewEye * mvCenter;
    }

    // project center to clip space
    vec4 clip = uProjection * mvCenter;

    // on screen: at the depth the label is drawn at (moved by its offset), its pixels exact
    if (screenSized) sizeScale = uScreenSize * cssPixelSize(-mvCenter.z, uIsOrtho == 1.0, uProjection[1][1], uCssHeight);

    // compute corner offset in screen-space units
    vec2 cornerOffset = mapping * size * sizeScale;
    cornerOffset.x += uOffsetX * sizeScale;
    cornerOffset.y += uOffsetY * sizeScale;

    if (uHasHeadRotation) {
        vec3 rotatedOffset = (uInvHeadRotation * vec4(cornerOffset, 0.0, 0.0)).xyz;
        clip += uProjection * vec4(rotatedOffset, 0.0);
    } else {
        // apply offset in clip space to avoid perspective distortion on the quad
        clip.xy += vec2(uProjection[0][0], uProjection[1][1]) * cornerOffset;
    }

    gl_Position = clip;

    vViewPosition = -mvCenter.xyz;

    ${clip_instance}
}
`;
