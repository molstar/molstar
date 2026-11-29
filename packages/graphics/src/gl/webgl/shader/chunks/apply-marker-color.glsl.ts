/**
 * Copyright (c) 2018-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The marker's bits (marker-action.ts): 1 highlight, 2 select (by `uMarkerPriority` where both), 4 the highlight's
// second tone, drawn where neither of the others is (a hover over a secondary mark reads as the hover).
export const apply_marker_color = `

#if defined(dColorMarker)
    float markerBase = mod(marker, 4.0);
    if (markerBase > 0.0) {
        if ((uMarkerPriority == 1 && markerBase != 2.0) || (uMarkerPriority != 1 && markerBase == 1.0)) {
            gl_FragColor.rgb = mix(gl_FragColor.rgb, uHighlightColor, uHighlightStrength);
        } else {
            gl_FragColor.rgb = mix(gl_FragColor.rgb, uSelectColor, uSelectStrength);
        }
    } else if (marker > 0.0) {
        gl_FragColor.rgb = mix(gl_FragColor.rgb, uHighlightSecondaryColor, uHighlightStrength);
    } else if (uMarkerAverage > 0.0) {
        gl_FragColor.rgb = mix(gl_FragColor.rgb, uDimColor, uDimStrength);
    }
#endif
`;
