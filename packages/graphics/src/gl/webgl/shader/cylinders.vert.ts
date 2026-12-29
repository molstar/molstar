/**
 * Copyright (c) 2020-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { lod_instance_distance, lod_instance_varying } from './chunks/fade-lod.glsl.js';
import { common } from './chunks/common.glsl.js';
import { read_from_texture } from './chunks/read-from-texture.glsl.js';
import { common_vert_params } from './chunks/common-vert-params.glsl.js';
import { color_vert_params } from './chunks/color-vert-params.glsl.js';
import { common_clip } from './chunks/common-clip.glsl.js';
import { common_animation } from './chunks/common-animation.glsl.js';
import { assign_color_varying } from './chunks/assign-color-varying.glsl.js';
import { assign_marker_varying } from './chunks/assign-marker-varying.glsl.js';
import { assign_clipping_varying } from './chunks/assign-clipping-varying.glsl.js';
import { assign_size } from './chunks/assign-size.glsl.js';
import { assign_lod_factor } from './chunks/assign-lod-factor.glsl.js';
import { assign_site_color } from './chunks/assign-site-color.glsl.js';
import { MaxSiteTypes } from '../../renderable/site-color.js';
import { clip_instance } from './chunks/clip-instance.glsl.js';

export const cylinders_vert = `
precision highp float;
precision highp int;

${common}
${read_from_texture}
${common_vert_params}
${color_vert_params}
${common_clip}
${common_animation}

// the cylinder's start and size, end and cap, the same at every corner of its quad: two flat varyings
#if __VERSION__ == 100
    varying vec4 vCylinderStart;
    varying vec4 vCylinderEnd;
#else
    flat out vec4 vCylinderStart;
    flat out vec4 vCylinderEnd;
#endif
${lod_instance_varying('out')}
// a stick between two balls: its half at the end of the color of the end's own group (\`tCylinder\`'s)
#if defined(dSecondGroup) && (defined(dColorType_texture) || defined(dColorType_grid) || defined(dColorType_direct)) && !defined(dUsePalette) && (defined(dRenderVariant_color) || defined(dRenderVariant_tracing) || defined(dRenderVariant_emissive))
    #define dEndColor
    #if __VERSION__ == 100
        varying vec3 vEndColor;
    #else
        flat out vec3 vEndColor;
    #endif
#endif
// colors mixed along the axis: by where the cylinder is hit
#if defined(dDualColor) && !defined(dSecondGroup) && (defined(dColorType_texture) || defined(dColorType_grid) || defined(dColorType_direct)) && !defined(dUsePalette) && (defined(dRenderVariant_color) || defined(dRenderVariant_tracing) || defined(dRenderVariant_emissive))
    #define dAxisColor
    #if __VERSION__ == 100
        varying vec3 vEndColor;
    #else
        flat out vec3 vEndColor;
    #endif
#endif
#if defined(dClipVariant_pixel) && defined(dClipObjects)
    // 1 where the clip objects may cut the cylinder (\`clipSphereClass\` of its bounding sphere): the clip tests skipped if 0
    #if __VERSION__ == 100
        varying float vClipSome;
    #else
        flat out float vClipSome;
    #endif
#endif

void main() {
    #if defined(dInstanceData)
        readInstanceData();
    #endif

    // the cylinder of the vertex (3 texels of \`tCylinder\`) and the corner of its quad (6 vertex ids per cylinder,
    // of them 0, 1, 2 and 4 drawn indexed)
    int item = VertexID / 6;
    #if __VERSION__ == 100
        int corner = imod(VertexID, 6);
    #else
        int corner = VertexID % 6;
    #endif
    // the data vertex ('vertex' color, size): the start for the corners at the start, else the end
    bool atStart = corner == 0 || corner == 1 || corner == 3;
    int vertexId = item * 2 + (atStart ? 0 : 1);
    // start xyz and group, end xyz and radius scale, cap and color mode
    vec4 cylinderStart, cylinderEnd, cylinderFlags;
    read_tCylinder3(item * 3, cylinderStart, cylinderEnd, cylinderFlags);
    // an integer (\`rgb32f-i32\`; WebGL1 a float)
    GroupId group = readGroup_tCylinder(item * 3);
    float colorMode = cylinderFlags.y;
    // -1 or 1 along the axis and across it
    vec2 mapping = vec2(atStart ? -1.0 : 1.0, corner == 0 || corner == 2 || corner == 5 ? 1.0 : -1.0);

    ${assign_color_varying}
    #if defined(dEndColor) || defined(dAxisColor)
        vec3 endBaseColor = vColor.rgb;
        bool vertexColored = false;
        #if defined(dColorType_texture)
            // a color by data vertex: the start's and the end's, at every corner both
            vertexColored = uColorIndexType == 3 || uColorIndexType == 4;
            if (vertexColored) {
                int startIndex = colorIndex - (atStart ? 0 : 1);
                vColor.rgb = read_tColor(startIndex).rgb;
                endBaseColor = read_tColor(startIndex + 1).rgb;
            }
        #endif
    #endif
    ${assign_marker_varying}
    ${assign_clipping_varying}
    #if defined(dSecondGroup)
        // the types of the two ends (\`Cylinders.siteTypes\`), as \`tSite\`'s: for sizes and colors by type
        int siteTypes = int(cylinderFlags.w);
        vec4 site = vec4(0.0, 0.0, 0.0, float(siteTypes - (siteTypes / ${MaxSiteTypes}) * ${MaxSiteTypes}));
        #if defined(dSegmented)
            int siteSizeIndex = int(aSegmentItem.z) + int(site.w);
        #else
            int siteSizeIndex = int(site.w);
        #endif
    #endif
    ${assign_size}

    mat4 transform = applyTumble(aTransform);
    vec3 wigStart = applyWiggle(cylinderStart.xyz, float(group), int(aInstance));
    vec3 wigEnd = applyWiggle(cylinderEnd.xyz, float(group), int(aInstance));

    // the ends transformed, not the matrices multiplied first: the instance's transform, the object's transient one,
    // then the model
    vCylinderStart.xyz = (uModel * (uObjectTransform * (transform * vec4(wigStart, 1.0)))).xyz;
    vCylinderEnd.xyz = (uModel * (uObjectTransform * (transform * vec4(wigEnd, 1.0)))).xyz;
    vCylinderStart.w = size * cylinderEnd.w * uModelScale;
    vCylinderEnd.w = cylinderFlags.x;

    vModelPosition = (vCylinderStart.xyz + vCylinderEnd.xyz) * 0.5;
    // drawn whole or not, and colored, by its middle's distance (as a sphere by its center's)
    ${assign_lod_factor}
    {
        // what the spheres' color reads: the radius without the instance's scale, which a cylinder's has not
        vec4 vSphere = vec4(vCylinderStart.w * length(aTransform[0].xyz) * lodFactor);
        vec4 mvPosition = uView * vec4(vModelPosition, 1.0);
        ${assign_site_color}
        #if defined(dEndColor)
            vec4 startColor = vColor;
            vColor.rgb = endBaseColor;
            {
                GroupId group = GroupId(cylinderFlags.z);
                vec4 site = vec4(0.0, 0.0, 0.0, float(siteTypes / ${MaxSiteTypes}));
                ${assign_site_color}
            }
            vEndColor = vColor.rgb;
            vColor = startColor;
        #endif
    }
    // never thinner than some pixels (\`LodLevelsValue.minPixels\`), its color by its own size
    float leastRadius = uLodOffset < 0.0 ? -uLodOffset : uLodOffset * (dot(uCameraPlane.xyz, vModelPosition) + uCameraPlane.w) / uModelScale;
    vCylinderStart.w = max(vCylinderStart.w, leastRadius * uModelScale);
    // nor, as lines, than one of the pass's own pixels (a canvas or a pick below full resolution)
    if (uLodOffset != 0.0) {
        float depth = uProjection[2][3] == 0.0 ? 1.0 : -(uView * vec4(vModelPosition, 1.0)).z;
        vCylinderStart.w = max(vCylinderStart.w, depth / (uProjection[1][1] * uViewport.w));
    }

    #if defined(dClipVariant_pixel) && defined(dClipObjects)
        // pixel clipping by the bounding sphere: a cylinder clipped whole moved out of [ -w, +w ], one not cut not
        // tested per fragment
        float halfLength = length(vCylinderEnd.xyz - vCylinderStart.xyz) * 0.5;
        float boundingRadius = sqrt(halfLength * halfLength + vCylinderStart.w * vCylinderStart.w);
        // the ghost pass (\`uClipGhost\`): a cylinder whole by its center, kept where clipped, not tested per fragment
        int clipClass = uClipGhost
            ? (clipTest(vModelPosition / uModelScale) ? 0 : 2)
            : clipSphereClass(vModelPosition / uModelScale, boundingRadius / uModelScale);
        vClipSome = clipClass == 1 ? 1.0 : 0.0;
    #endif
    vec3 camDir = -mix(normalize(vModelPosition - uCameraPosition), uCameraDir, uIsOrtho);
    // the quad: across the view before the whole cylinder, as long and wide as it is from there, so in perspective it
    // covers all of it; \`across\` from its start to its end
    vec3 axis = vCylinderEnd.xyz - vCylinderStart.xyz;
    float axisLength = length(axis);
    float along = dot(axis, camDir);
    vec3 lies = axis - along * camDir;
    float lieLength = length(lies);
    float steep = abs(along) / max(axisLength, 0.000001);
    // seen end on: any
    vec3 across = lieLength > 0.00001 * axisLength
        ? lies / lieLength
        : normalize(cross(camDir, abs(camDir.x) < 0.9 ? vec3(1.0, 0.0, 0.0) : vec3(0.0, 1.0, 0.0)));
    vec3 left = cross(camDir, across);
    // a little more than it covers, for the rounding at its edges
    float halfAcross = (0.5 * lieLength + vCylinderStart.w * steep) * 1.002;
    float halfLeft = vCylinderStart.w * 1.002;
    float front = 0.5 * abs(along) + vCylinderStart.w * sqrt(max(0.0, 1.0 - steep * steep));

    vec4 middle = uProjection * (uView * vec4(vModelPosition, 1.0));
    float reach = 0.5 * axisLength + vCylinderStart.w;
    float reachW = reach * abs(uProjection[2].w);
    float reachX = reach * (abs(uProjection[0].x) + abs(uProjection[2].x)) + reachW;
    float reachY = reach * (abs(uProjection[1].y) + abs(uProjection[2].y)) + reachW;
    // no length, or out of the view by its bounding sphere: not drawn
    bool outside = axisLength == 0.0 || middle.w < -reachW || abs(middle.x) > middle.w + reachX || abs(middle.y) > middle.w + reachY;

    vModelPosition += camDir * front;
    vec3 toFront = vModelPosition - uCameraPosition;
    // the view's own direction: \`uCameraDir\` is the target's, elsewhere than a headset looks
    vec3 forward = -vec3(uView[0].z, uView[1].z, uView[2].z);
    float leastW = dot(toFront, forward) - halfAcross * abs(dot(across, forward)) - halfLeft * abs(dot(left, forward));
    if (uIsOrtho == 0.0 && (dot(toFront, camDir) >= 0.0 || leastW < 0.01 * uModelScale)) {
        // around, beside or right before the camera, where no quad before it is: the whole view
        vViewPosition = vec3(
            mapping.x * (1.0 + abs(uProjection[2].x)) / uProjection[0].x,
            mapping.y * (1.0 + abs(uProjection[2].y)) / uProjection[1].y,
            -1.0
        );
        vModelPosition = uCameraPosition + vViewPosition * mat3(uView[0].xyz, uView[1].xyz, uView[2].xyz);
        gl_Position = uProjection * vec4(vViewPosition, 1.0);
        gl_Position.z = gl_Position.w;
    } else {
        vModelPosition += mapping.x * halfAcross * across + mapping.y * halfLeft * left;
        vec4 mvPosition = uView * vec4(vModelPosition, 1.0);
        vViewPosition = mvPosition.xyz;
        gl_Position = uProjection * mvPosition;
        // in front of the near plane (clip z is reversed): onto it, to avoid clipping the quad; the fragment depth is
        // the impostor's
        if (gl_Position.z > gl_Position.w) {
            gl_Position.z = gl_Position.w;
        }
    }

    #if defined(dAxisColor)
        vEndColor = vertexColored ? endBaseColor : vColor.rgb;
    #endif
    #if defined(dDualColor) && (defined(dRenderVariant_color) || defined(dRenderVariant_tracing) || defined(dRenderVariant_emissive)) && defined(dColorType_texture)
        // dual-color mixing (group color types)
        // - for colorMode between 0 and 1 use colorMode to interpolate
        // - for colorMode == 2 do nothing, i.e., use vColor
        // - for colorMode == 3 use position on cylinder axis to interpolate
        if (dualColor) {
            if (colorMode <= 1.0) {
                vColor.rgb = mix(vColor.rgb, color2.rgb, colorMode);
                #if defined(dAxisColor)
                    vEndColor = vColor.rgb;
                #endif
            } else if (colorMode == 3.0) {
                #if defined(dAxisColor)
                    // the other color's half is another cylinder: at the end the middle of both
                    vEndColor = mix(vColor.rgb, color2.rgb, 0.5);
                #endif
            }
        }
    #endif

    #if defined(dClipVariant_pixel) && defined(dClipObjects)
        if (clipClass == 2) {
            gl_Position.z = 2.0 * gl_Position.w;
        }
    #endif

    if (lodCulled || outside) gl_Position.z = 2.0 * gl_Position.w;
    ${clip_instance}
    ${lod_instance_distance('transform')}
}
`;
