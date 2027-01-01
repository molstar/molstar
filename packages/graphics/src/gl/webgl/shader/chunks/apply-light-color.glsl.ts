/**
 * Copyright (c) 2017-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Gianluca Tomasello <giagitom@gmail.com>
 *
 * adapted from three.js (https://github.com/mrdoob/three.js/)
 * which under the MIT License, Copyright © 2010-2021 three.js authors
 */

// no bumps on direct volumes (no bump uniforms, as on WebGPU): a substance layer sets only their material. The levels'
// debug tint (\`uDebugLevels\`) in place of the material's color, lit as it: a draw's level (\`uLodIndex\`), red for level
// 0 to blue for 5 and coarser (\`levelTintColor\` on WebGPU)
export const apply_light_color = `
#if !defined(dGeometryType_directVolume)
    if (uDebugLevels && uLodIndex >= 0.0) {
        float levelHue = clamp(uLodIndex, 0.0, 5.0) / 5.0 * (2.0 / 3.0);
        material.rgb = clamp(abs(fract(vec3(levelHue) + vec3(1.0, 2.0 / 3.0, 1.0 / 3.0)) * 6.0 - 3.0) - 1.0, 0.0, 1.0);
    }
#endif
#if defined(dIgnoreLight)
    #if (defined(dBump) || defined(dSubstance)) && !defined(dGeometryType_directVolume)
        if (uBumpFrequency > 0.0 && uBumpAmplitude > 0.0 && bumpiness > 0.0) {
            material.rgb += fbm(vModelPosition * uBumpFrequency) * uBumpAmplitude * bumpiness;
            material.rgb -= 0.5 * uBumpAmplitude * bumpiness;
        }
    #endif

    gl_FragColor = material;
    // (not into the material: the tracing's input takes its color)
    #if defined(dRenderVariant_color) || defined(dRenderVariant_tracing)
        gl_FragColor.rgb += material.rgb * emissive;
    #endif
#else
    #if (defined(dBump) || defined(dSubstance)) && !defined(dGeometryType_directVolume)
        if (uBumpFrequency > 0.0 && uBumpAmplitude > 0.0 && bumpiness > 0.0) {
            normal = perturbNormal(vModelPosition, vViewPosition, normal, uBumpFrequency, (uBumpAmplitude * bumpiness) / uBumpFrequency);
        }
    #endif

    vec4 color = material;

    #if defined(dCelShaded)
        // clamp to avoid artifacts
        metalness = clamp(metalness, 0.0, 0.99);
        roughness = clamp(roughness, 0.05, 1.0);
    #endif

    GeometricContext geometry;
    geometry.position = -vViewPosition;
    geometry.normal = normal;
    geometry.viewDir = normalize(vViewPosition);

    PhysicalMaterial physicalMaterial;
    physicalMaterial.diffuseColor = color.rgb * (1.0 - metalness);
    #ifdef enabledFragDepth
        physicalMaterial.roughness = min(max(roughness, 0.0525), 1.0);
    #else
        vec3 dxy = max(abs(dFdx(normal)), abs(dFdy(normal)));
        float geometryRoughness = max(max(dxy.x, dxy.y), dxy.z);
        physicalMaterial.roughness = min(max(roughness, 0.0525) + geometryRoughness, 1.0);
    #endif
    physicalMaterial.specularColor = mix(vec3(0.04), color.rgb, metalness);
    physicalMaterial.specularF90 = 1.0;

    IncidentLight directLight;

    vec3 outgoingLight = vec3(0.0);
    vec3 fromLights = vec3(0.0);

    // by the room around the scene where there is one, else the same from everywhere
    #if defined(dEnvironment_diffuse) || defined(dEnvironment_mirrored)
        vec3 ambient = uAmbientColor * environmentLight(-normal);
        #ifdef dLevels
            // (the first is the mean over all directions)
            ambient = mix(uAmbientColor * uEnvironmentLight[0], ambient, shownDetail);
        #endif
    #else
        vec3 ambient = uAmbientColor;
    #endif

    #if defined(dCelShaded)
        float celDiffuse;
        float celSpecular;
        float celIntensity;

        #pragma unroll_loop_start
        for (int i = 0; i < dLightCount; ++i) {
            directLight.direction = uLightDirection[i];
            directLight.color = uLightColor[i] * PI; // * PI for punctual light

            float celCosine = saturate(dot(geometry.normal, directLight.direction));
            #ifdef dLevels
                celCosine *= shownDetail;
            #endif
            celSpecular = luminance(celCosine * BRDF_GGX(directLight.direction, geometry.viewDir, geometry.normal, physicalMaterial.specularColor, physicalMaterial.specularF90, roughness));
            #ifdef dLevels
                celCosine += MeanCosine * (1.0 - shownDetail);
            #endif
            celDiffuse = RECIPROCAL_PI * celCosine * (1.0 - metalness);

            celIntensity = celDiffuse + celSpecular;
            celIntensity = ceil(celIntensity * uCelSteps) / uCelSteps;

            fromLights += color.rgb * directLight.color * celIntensity;
        }
        #pragma unroll_loop_end

        outgoingLight = fromLights + physicalMaterial.diffuseColor * ambient;
    #else
        ReflectedLight reflectedLight = ReflectedLight(vec3(0.0), vec3(0.0), vec3(0.0), vec3(0.0));

        #pragma unroll_loop_start
        for (int i = 0; i < dLightCount; ++i) {
            directLight.direction = uLightDirection[i];
            directLight.color = uLightColor[i] * PI; // * PI for punctual light
            RE_Direct_Physical(directLight, geometry, physicalMaterial, reflectedLight);
        }
        #pragma unroll_loop_end

        #if defined(dEnvironment_diffuse) || defined(dEnvironment_mirrored)
            // of the room for all materials, what they do not mirror is diffuse
            #if defined(mirrorsEnvironment)
                vec3 radiance = uAmbientColor * mirroredLight(-reflect(-geometry.viewDir, geometry.normal), physicalMaterial.roughness);
            #else
                vec3 radiance = ambient;
            #endif
            vec3 iblIrradiance = ambient * PI;
        #else
            vec3 irradiance = ambient * PI; // * PI for punctual light
            RE_IndirectDiffuse_Physical(irradiance, geometry, physicalMaterial, reflectedLight);

            // indirect specular only metals
            vec3 radiance = ambient * metalness;
            vec3 iblIrradiance = ambient * metalness;
        #endif
        vec3 clearcoatRadiance = vec3(0.0);
        RE_IndirectSpecular_Physical(radiance, iblIrradiance, clearcoatRadiance, geometry, physicalMaterial, reflectedLight);

        outgoingLight = reflectedLight.directDiffuse + reflectedLight.indirectDiffuse + reflectedLight.directSpecular + reflectedLight.indirectSpecular;
        fromLights = reflectedLight.directDiffuse + reflectedLight.directSpecular;
    #endif
    #if defined(dRenderVariant_tracing)
        ambientPart = 1.0 - luminance(fromLights) / max(luminance(outgoingLight), 0.0001);
    #endif
    // prevents black artifacts on specular highlight with transparent background; the bounds the display values 0.01
    // and 0.99 are, in linear light their decoded values (0.01 there would encode to about 0.1, lifting the blacks)
    #ifdef dLinearColor
        outgoingLight = clamp(outgoingLight, 0.000774, 0.977);
    #else
        outgoingLight = clamp(outgoingLight, 0.01, 0.99);
    #endif

    #if defined(dRenderVariant_color) || defined(dRenderVariant_tracing)
        outgoingLight += color.rgb * emissive;
    #endif

    gl_FragColor = vec4(outgoingLight, color.a);
#endif

gl_FragColor.rgb *= uExposure;
`;
