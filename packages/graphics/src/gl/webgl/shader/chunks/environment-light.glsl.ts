/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { EnvironmentRoughLevel, NormalChangeRoughness } from '../../../renderer/environment-light.js';

/** The light of the room around the scene (`_spec/environment.md`), a factor on the ambient light */
export const environment_light = `
#if defined(dEnvironment_diffuse) || defined(dEnvironment_mirrored)
    // what a surface gets of it over pi (\`EnvironmentLight.diffuse\`), by its \`normal\` in view space
    vec3 environmentLight(const in vec3 normal) {
        vec3 d = (uEnvironmentTransform * vec4(normal, 0.0)).xyz;
        vec3 light = uEnvironmentLight[0]
            + uEnvironmentLight[1] * d.y + uEnvironmentLight[2] * d.z + uEnvironmentLight[3] * d.x
            + uEnvironmentLight[4] * (d.x * d.y) + uEnvironmentLight[5] * (d.y * d.z)
            + uEnvironmentLight[6] * (3.0 * d.z * d.z - 1.0)
            + uEnvironmentLight[7] * (d.x * d.z) + uEnvironmentLight[8] * (d.x * d.x - d.y * d.y);
        return max(light, vec3(0.0));
    }
#endif
`;

/** What a surface mirrors of it */
export const mirrored_light = `
#if defined(dEnvironment_mirrored) && !defined(dGeometryType_directVolume) && !defined(dCelShaded) && !defined(dIgnoreLight)
    #define mirrorsEnvironment

    // how much the surface's normal changes over a pixel: it mirrors as much more, so as if it were rougher
    float normalChange = 0.0;

    // that of a round surface of \`radius\` (\`normal\` and \`viewPosition\` as the lights have them)
    float roundNormalChange(const in vec3 normal, const in vec3 viewPosition, const in float radius) {
        float pixelSize = 2.0 * mix(abs(viewPosition.z), 1.0, uIsOrtho) / (uProjection[1][1] * uViewport.w);
        return pixelSize / (radius * max(dot(normal, normalize(viewPosition)), 0.1));
    }

    // from \`direction\` in view space
    vec3 mirroredLight(const in vec3 direction, const in float roughness) {
        vec3 d = (uEnvironmentTransform * vec4(direction, 0.0)).xyz;
        float level = min(roughness + ${NormalChangeRoughness} * normalChange, 1.0) * ${EnvironmentRoughLevel.toFixed(1)};
        return textureCubeLodEXT(tEnvironment, d, level).rgb;
    }
#endif
`;

export const round_normal_change = (radius: string) => `
    #if defined(mirrorsEnvironment)
        // (a cap is flat)
        if (!isCap) normalChange = roundNormalChange(normal, vViewPosition, ${radius});
    #endif
`;

/** By the normals between a mesh's vertices */
export const mesh_normal_change = `
    #if defined(mirrorsEnvironment) && !defined(dFlatShaded)
        vec3 meshNormal = normalize(vNormal);
        vec3 meshNormalChange = max(abs(dFdx(meshNormal)), abs(dFdy(meshNormal)));
        normalChange = max(meshNormalChange.x, max(meshNormalChange.y, meshNormalChange.z));
    #endif
`;
