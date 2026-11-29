/**
 * Copyright (c) 2018-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The marker's bits (marker-action.ts): 1 highlight, 2 select (by `uMarkerPriority` where both), 4 the highlight's
// second tone, drawn where neither of the others is (a hover over a secondary mark reads as the hover): `markKind`
// (common.glsl) is 1.0 the highlight, 0.0 the select, 0.5 the second tone, -1.0 none.
export const apply_marker_color = `

#if defined(dColorMarker)
    float markK = markKind(marker, uMarkerPriority);
    if (markK >= 0.0) {
        gl_FragColor.rgb = mix(gl_FragColor.rgb, markK == 1.0 ? uHighlightColor : markK > 0.0 ? uHighlightSecondaryColor : uSelectColor, markK > 0.0 ? uHighlightStrength : uSelectStrength);
    } else if (uMarkerAverage > 0.0) {
        gl_FragColor.rgb = mix(gl_FragColor.rgb, uDimColor, uDimStrength);
    }
#endif
`;
