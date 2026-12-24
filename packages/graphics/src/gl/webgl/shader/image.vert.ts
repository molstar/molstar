/**
 * Copyright (c) 2020-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */
import { common } from './chunks/common.glsl.js';
import { common_vert_params } from './chunks/common-vert-params.glsl.js';
import { assign_position } from './chunks/assign-position.glsl.js';

export const image_vert = `
precision highp float;
precision highp int;

${common}
${common_vert_params}

varying vec2 vUv;
varying float vInstance;
varying vec3 vPosition;
#ifdef dImageSource_volume
    varying vec3 vGridPosition;
#endif

void main() {
    int vertexId = VertexID;

    ${assign_position}

    vUv = aUv;
    vInstance = float(aInstance);
    vPosition = aPosition;
    #ifdef dImageSource_volume
        vGridPosition = aGridPosition;
    #endif
}
`;
