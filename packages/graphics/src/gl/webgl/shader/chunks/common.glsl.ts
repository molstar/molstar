/**
 * Copyright (c) 2018-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

export const common = `
// TODO find a better place for these convenience defines

#if defined(dRenderVariant_colorBlended) || defined(dRenderVariant_colorWboit) || defined(dRenderVariant_colorDpoit)
    #define dRenderVariant_color
#endif

#if defined(dColorType_texture) || defined(dColorType_grid)
    #define dColorType_varying
#endif

#if ((defined(dRenderVariant_color) || defined(dRenderVariant_tracing)) && defined(dColorMarker)) || defined(dRenderVariant_marking)
    #define dNeedsMarker
#endif

#if defined(dXrayShaded_on) || defined(dXrayShaded_inverted)
    #define dXrayShaded
#endif

#if defined(dRenderVariant_color) || defined(dRenderVariant_tracing) || ((defined(dRenderVariant_depth) || defined(dRenderVariant_pick) || defined(dRenderVariant_marking)) && defined(dXrayShaded))
    #define dNeedsNormal
#endif

#define MaskAll 0
#define MaskOpaque 1
#define MaskTransparent 2

//

#define PI 3.14159265
#define RECIPROCAL_PI 0.31830988618
#define EPSILON 1e-6
#define ONE_MINUS_EPSILON 1.0 - EPSILON
#define TWO_PI 6.2831853
#define HALF_PI 1.570796325

#define PALETTE_SCALE 16777214.0 // (1 << 24) - 2

#define saturate(a) clamp(a, 0.0, 1.0)

#if __VERSION__ == 100
    #define round(x) floor((x) + 0.5)
#endif

float intDiv(const in float a, const in float b) { return float(int(a) / int(b)); }
vec2 ivec2Div(const in vec2 a, const in vec2 b) { return vec2(ivec2(a) / ivec2(b)); }
float intMod(const in float a, const in float b) { return a - b * float(int(a) / int(b)); }
int imod(const in int a, const in int b) { return a - b * (a / b); }

float pow2(const in float x) { return x * x; }

/**
 * The direction of an octahedral encoding (\`oct-normals.ts\`), not normalized (the callers normalize): the lower
 * hemisphere folded back, branchless
 */
vec3 octDecode(const in vec2 e) {
    vec3 v = vec3(e, 1.0 - abs(e.x) - abs(e.y));
    float t = max(-v.z, 0.0);
    v.xy += vec2(v.x >= 0.0 ? -t : t, v.y >= 0.0 ? -t : t);
    return v;
}

/** The affine transform of the rows \`r0\` to \`r2\` (\`affine-rows.ts\`), the last row 0, 0, 0, 1 */
mat4 affineFromRows(const in vec4 r0, const in vec4 r1, const in vec4 r2) {
    return mat4(
        vec4(r0.x, r1.x, r2.x, 0.0),
        vec4(r0.y, r1.y, r2.y, 0.0),
        vec4(r0.z, r1.z, r2.z, 0.0),
        vec4(r0.w, r1.w, r2.w, 1.0)
    );
}

vec3 packIntToRGB(in float value) {
    value = clamp(round(value), 0.0, 16777216.0 - 1.0) + 1.0;
    vec3 c = vec3(0.0);
    c.b = mod(value, 256.0);
    value = floor(value / 256.0);
    c.g = mod(value, 256.0);
    value = floor(value / 256.0);
    c.r = mod(value, 256.0);
    return c / 255.0;
}
// a pick id (object, instance, group) in 32 bits: the 24 low bits of id + 1 in rgb (as packIntToRGB), the top byte in
// alpha; ids as floats (WebGL1, volumes and images: below 2^24) with alpha 0. The null (2^32 - 2) is the
// targets' clear, white
vec4 packPickId(const in float id) {
    return vec4(packIntToRGB(id), 0.0);
}
#if __VERSION__ != 100
    vec4 packPickId(const in uint id) {
        uint v = id + 1u;
        return vec4(float((v >> 16u) & 255u), float((v >> 8u) & 255u), float(v & 255u), float(v >> 24u)) / 255.0;
    }
    vec4 packPickId(const in int id) {
        return packPickId(uint(id));
    }
#else
    vec4 packPickId(const in int id) {
        return packPickId(float(id));
    }
#endif
#define PickIdNull vec4(1.0)

// a geometry's group: an integer (exact past 2^24), a float on WebGL1 (no integer attributes)
#if __VERSION__ == 100
    #define GroupId float
#else
    #define GroupId int
#endif
float unpackRGBToInt(const in vec3 rgb) {
    return (floor(rgb.r * 255.0 + 0.5) * 256.0 * 256.0 + floor(rgb.g * 255.0 + 0.5) * 256.0 + floor(rgb.b * 255.0 + 0.5)) - 1.0;
}

// a group stored as four bytes (\`packPickId\`: id + 1; e.g. an isosurface's \`tGroup\`), all zero where none
#if __VERSION__ == 100
    GroupId unpackGroupId(const in vec4 c) {
        return unpackRGBToInt(c.rgb) + floor(c.a * 255.0 + 0.5) * 16777216.0;
    }
#else
    GroupId unpackGroupId(const in vec4 c) {
        uvec4 b = uvec4(c * 255.0 + 0.5);
        return int(((b.a << 24u) | (b.r << 16u) | (b.g << 8u) | b.b) - 1u);
    }
#endif

vec2 packUnitIntervalToRG(const in float v) {
    vec2 enc;
    enc.xy = vec2(fract(v * 256.0), v);
    enc.y -= enc.x * (1.0 / 256.0);
    enc.xy *=  256.0 / 255.0;

    return enc;
}

float unpackRGToUnitInterval(const in vec2 enc) {
    return dot(enc, vec2(255.0 / (256.0 * 256.0), 255.0 / 256.0));
}

// a packed SSAO texel (8-bit rgba): the occlusion in x, in yzw the pixel's view z as a whole number of 24 bits (y its
// high byte), linear from the far plane (0) to the near plane (SsaoDepthMax). 0 is the background and SsaoDepthMax
// what the near plane clips (the interiors drawn at it), a surface has a number between. 16 bits (a step of 1/65536
// of the range, 1.5 Å of 100000) were coarser than the blur's depth bias in large scenes
const float SsaoDepthMax = 16777215.0;


// the texel's depth of a surface at \`viewZ\`, the near plane's with \`nearClip\`
vec3 packSsaoViewZ(const in float viewZ, const in float near, const in float far, const in bool nearClip) {
    if (nearClip) return vec3(1.0);
    // from the near plane: the difference of small numbers, not far + viewZ (a float's step of far)
    float steps = (-viewZ - near) / (far - near) * SsaoDepthMax;
    float n = clamp(SsaoDepthMax - floor(steps + 0.5), 1.0, SsaoDepthMax - 1.0);
    float high = floor(n / 65536.0);
    n -= high * 65536.0;
    float mid = floor(n / 256.0);
    return vec3(high, mid, n - mid * 256.0) / 255.0;
}

float unpackSsaoViewZ(const in vec3 packedDepth, const in float near, const in float far) {
    vec3 b = floor(packedDepth * 255.0 + 0.5);
    float steps = SsaoDepthMax - (b.x * 65536.0 + b.y * 256.0 + b.z);
    return -near - steps / SsaoDepthMax * (far - near);
}

const vec3 SsaoBackgroundDepth = vec3(0.0);

bool isSsaoBackground(const in vec3 packedDepth) {
    return packedDepth == vec3(0.0);
}

bool isSsaoNearClip(const in vec3 packedDepth) {
    return packedDepth == vec3(1.0);
}

// occlusion factor from a packed SSAO texel, 0 is treated as an error (no occlusion)
float unpackSsao(const in vec4 v) {
    return v.x > 0.001 ? v.x : 1.0;
}

// one texel of a packed SSAO target for \`getSsaoUpsampled\`: its occlusion times its weight, the weight added to
// \`weightSum\` (bilinear, and by how close its view z in \`yzw\` is to \`viewZ\`)
float ssaoUpsampleTexel(const in sampler2D tex, const in vec2 size, vec2 texel, const in float bilinear, const in float viewZ, const in float near, const in float far, inout float weightSum) {
    texel = clamp(texel, vec2(0.0), size - 1.0);
    vec4 v = texture2D(tex, (texel + 0.5) / size);
    float texelViewZ = unpackSsaoViewZ(v.yzw, near, far);
    float weight = bilinear / (0.001 + abs(texelViewZ - viewZ));
    weightSum += weight;
    return unpackSsao(v) * weight;
}

// occlusion of a packed SSAO target of a lower resolution (\`size\` texels, the frame \`grid\` of them: the last in
// part) at \`coords\`, for a pixel at view z \`viewZ\`: the four nearest texels weighted bilinearly and by their depth,
// so that occlusion does not bleed across depth edges
float getSsaoUpsampled(const in sampler2D tex, const in vec2 grid, const in vec2 size, const in vec2 coords, const in float viewZ, const in float near, const in float far) {
    vec2 p = coords * grid - 0.5;
    vec2 i = floor(p);
    vec2 f = p - i;
    float weightSum = 0.0;
    float sum = ssaoUpsampleTexel(tex, size, i, (1.0 - f.x) * (1.0 - f.y), viewZ, near, far, weightSum);
    sum += ssaoUpsampleTexel(tex, size, i + vec2(1.0, 0.0), f.x * (1.0 - f.y), viewZ, near, far, weightSum);
    sum += ssaoUpsampleTexel(tex, size, i + vec2(0.0, 1.0), (1.0 - f.x) * f.y, viewZ, near, far, weightSum);
    sum += ssaoUpsampleTexel(tex, size, i + vec2(1.0, 1.0), f.x * f.y, viewZ, near, far, weightSum);
    return weightSum > 0.0 ? sum / weightSum : 1.0;
}

float pack2x4(vec2 v) {
    vec2 clamped_v = clamp(v, 0.0, 1.0);
    vec2 scaled_v = floor(clamped_v * 15.0 + 0.5); // round to 0–15
    float c = scaled_v.x + scaled_v.y * 16.0;
    return c / 255.0;
}

vec2 unpack2x4(float f) {
    float c = floor(f * 255.0 + 0.5);
    float lo = mod(c, 16.0);
    float hi = floor(c / 16.0);
    return vec2(lo, hi) / 15.0;
}

// the view size of one CSS pixel at view depth \`depth\` (at any depth when orthographic), \`projectionYY\` the
// projection's [1][1], \`cssHeight\` the viewport's height in CSS pixels: what screen-sized geometry (\`uScreenSize\`)
// is scaled by
float cssPixelSize(const in float depth, const in bool ortho, const in float projectionYY, const in float cssHeight) {
    return (ortho ? 2.0 : 2.0 * max(depth, 0.0)) / (projectionYY * cssHeight);
}

// window depth of a clip z / w, and back: the clip depth range is [0, 1] with \`clipZeroToOne\`, [-1, 1] otherwise
float clipZToDepth(const in float z) {
    #ifdef clipZeroToOne
        return z;
    #else
        return 0.5 + 0.5 * z;
    #endif
}

float depthToClipZ(const in float depth) {
    #ifdef clipZeroToOne
        return depth;
    #else
        return depth * 2.0 - 1.0;
    #endif
}

// the window depth (reversed: the near plane at 1) from which a pixel is what the near plane clips. The interiors are
// drawn close behind the plane: 1e-7 / radius of the depth off it (the sphere impostors), 2e-7 / radius (the cylinder
// ones), a mesh's cap 1e-4 of the plane's distance behind it and its depth 1e-4 towards its face's (which of two caps
// is in front). That is within 2e-4 of the near distance of the plane with a perspective, 1e-4 of the far one without:
// the depth a quarter beyond (effects.md §3)
float getSsaoNearClipDepth(const in mat4 projection, const in float near, const in float far) {
    float dist = near + 1.25e-4 * (projection[3][3] == 1.0 ? far : 2.0 * near);
    vec4 clip = projection * vec4(0.0, 0.0, -dist, 1.0);
    return clipZToDepth(clip.z / clip.w);
}

vec3 screenSpaceToViewSpace(const in vec3 ssPos, const in mat4 invProjection) {
    vec4 p = vec4(ssPos.xy * 2.0 - 1.0, depthToClipZ(ssPos.z), 1.0);
    p = invProjection * p;
    return p.xyz / p.w;
}

const float PackUpscale = 256.0 / 255.0; // fraction -> 0..1 (including 1)
const float UnpackDownscale = 255.0 / 256.0; // 0..1 -> fraction (excluding 1)
const vec3 PackFactors = vec3(256.0 * 256.0 * 256.0, 256.0 * 256.0,  256.0);
const vec4 UnpackFactors = UnpackDownscale / vec4(PackFactors, 1.0);
const float ShiftRight8 = 1.0 / 256.0;

vec4 packDepthToRGBA(const in float v) {
    vec4 r = vec4(fract(v * PackFactors), v);
    r.yzw -= r.xyz * ShiftRight8; // tidy overflow
    return r * PackUpscale;
}
float unpackRGBAToDepth(const in vec4 v) {
    return dot(v, UnpackFactors);
}

vec4 packDepthWithAlphaToRGBA(const in float depth, const in float alpha){
    vec3 r = vec3(fract(depth * PackFactors.yz), depth);
    r.yz -= r.xy * ShiftRight8; // tidy overflow
    return vec4(r * PackUpscale, alpha);
}
vec2 unpackRGBAToDepthWithAlpha(const in vec4 v) {
    return vec2(dot(v.xyz, UnpackFactors.yzw), v.w);
}

// Green stays below 0.5 for visible fragments and above it for hidden ones.
// Opaque fragments retain the original 0/1 values; opacity uses the outer quarters.
float markKind(const in float m, const in int p) {
    float b = mod(m, 4.0);
    if (b > 0.0) return (p == 1 && b != 2.0) || (p != 1 && b == 1.0) ? 1.0 : 0.0;
    return m >= 8.0 ? 0.67 : m > 0.0 ? 0.33 : -1.0;
}
vec4 packMarkingMask(const in float hidden, const in float tone, const in float fogAlpha, const in float opacity) {
    float g = hidden + (1.0 - 2.0 * hidden) * (1.0 - opacity) * 0.25;
    return vec4(0.0, g, tone, fogAlpha);
}
float unpackMarkingOpacity(const in float g) {
    return clamp(1.0 - 4.0 * min(g, 1.0 - g), 0.0, 1.0);
}

// the power's base not below 0: mix takes both sides, and the power of a negative (a splat's base colour) is NaN,
// also where the linear side is chosen (as WGSL's select)
vec4 sRGBToLinear(const in vec4 c) {
    return vec4(mix(pow(max(c.rgb * 0.9478672986 + vec3(0.0521327014), vec3(0.0)), vec3(2.4)), c.rgb * 0.0773993808, vec3(lessThanEqual(c.rgb, vec3(0.04045)))), c.a);
}
vec4 linearTosRGB(const in vec4 c) {
    return vec4(mix(pow(max(c.rgb, vec3(0.0)), vec3(0.41666)) * 1.055 - vec3(0.055), c.rgb * 12.92, vec3(lessThanEqual(c.rgb, vec3(0.0031308)))), c.a);
}

float luminance(vec3 c) {
    // https://www.w3.org/TR/WCAG21/#dfn-relative-luminance
    const vec3 W = vec3(0.2125, 0.7154, 0.0721);
    return dot(c, W);
}

float linearizeDepth(const in float depth, const in float near, const in float far) {
    return (2.0 * near) / (2.0 * near + depth * (far - near));
}

// window depth is reversed (near 1, far 0, see \`DepthRangeTag\`), which keeps the precision of small (far) depths
float perspectiveDepthToViewZ(const in float depth, const in float near, const in float far) {
    return -(near * far) / (near + (far - near) * depth);
}

float orthographicDepthToViewZ(const in float depth, const in float near, const in float far) {
    return depth * (far - near) - far;
}

float depthToViewZ(const in float isOrtho, const in float linearClipZ, const in float near, const in float far) {
    return isOrtho == 1.0 ? orthographicDepthToViewZ(linearClipZ, near, far) : perspectiveDepthToViewZ(linearClipZ, near, far);
}

// see https://github.com/graphitemaster/normals_revisited and https://www.shadertoy.com/view/3s33zj
mat3 adjoint(const in mat4 m) {
    return mat3(
        cross(m[1].xyz, m[2].xyz),
        cross(m[2].xyz, m[0].xyz),
        cross(m[0].xyz, m[1].xyz)
    );
}

#if __VERSION__ == 100
    // transpose

    float transpose(const in float m) {
        return m;
    }

    mat2 transpose2(const in mat2 m) {
        return mat2(
            m[0][0], m[1][0],
            m[0][1], m[1][1]
        );
    }

    mat3 transpose3(const in mat3 m) {
        return mat3(
            m[0][0], m[1][0], m[2][0],
            m[0][1], m[1][1], m[2][1],
            m[0][2], m[1][2], m[2][2]
        );
    }

    mat4 transpose4(const in mat4 m) {
        return mat4(
            m[0][0], m[1][0], m[2][0], m[3][0],
            m[0][1], m[1][1], m[2][1], m[3][1],
            m[0][2], m[1][2], m[2][2], m[3][2],
            m[0][3], m[1][3], m[2][3], m[3][3]
        );
    }

    // inverse

    float inverse(const in float m) {
        return 1.0 / m;
    }

    mat2 inverse2(const in mat2 m) {
        return mat2(m[1][1],-m[0][1],
                -m[1][0], m[0][0]) / (m[0][0]*m[1][1] - m[0][1]*m[1][0]);
    }

    mat3 inverse3(const in mat3 m) {
        float a00 = m[0][0], a01 = m[0][1], a02 = m[0][2];
        float a10 = m[1][0], a11 = m[1][1], a12 = m[1][2];
        float a20 = m[2][0], a21 = m[2][1], a22 = m[2][2];

        float b01 = a22 * a11 - a12 * a21;
        float b11 = -a22 * a10 + a12 * a20;
        float b21 = a21 * a10 - a11 * a20;

        float det = a00 * b01 + a01 * b11 + a02 * b21;

        return mat3(b01, (-a22 * a01 + a02 * a21), (a12 * a01 - a02 * a11),
                    b11, (a22 * a00 - a02 * a20), (-a12 * a00 + a02 * a10),
                    b21, (-a21 * a00 + a01 * a20), (a11 * a00 - a01 * a10)) / det;
    }

    mat4 inverse4(const in mat4 m) {
        float
            a00 = m[0][0], a01 = m[0][1], a02 = m[0][2], a03 = m[0][3],
            a10 = m[1][0], a11 = m[1][1], a12 = m[1][2], a13 = m[1][3],
            a20 = m[2][0], a21 = m[2][1], a22 = m[2][2], a23 = m[2][3],
            a30 = m[3][0], a31 = m[3][1], a32 = m[3][2], a33 = m[3][3],

            b00 = a00 * a11 - a01 * a10,
            b01 = a00 * a12 - a02 * a10,
            b02 = a00 * a13 - a03 * a10,
            b03 = a01 * a12 - a02 * a11,
            b04 = a01 * a13 - a03 * a11,
            b05 = a02 * a13 - a03 * a12,
            b06 = a20 * a31 - a21 * a30,
            b07 = a20 * a32 - a22 * a30,
            b08 = a20 * a33 - a23 * a30,
            b09 = a21 * a32 - a22 * a31,
            b10 = a21 * a33 - a23 * a31,
            b11 = a22 * a33 - a23 * a32,

            det = b00 * b11 - b01 * b10 + b02 * b09 + b03 * b08 - b04 * b07 + b05 * b06;

        return mat4(
            a11 * b11 - a12 * b10 + a13 * b09,
            a02 * b10 - a01 * b11 - a03 * b09,
            a31 * b05 - a32 * b04 + a33 * b03,
            a22 * b04 - a21 * b05 - a23 * b03,
            a12 * b08 - a10 * b11 - a13 * b07,
            a00 * b11 - a02 * b08 + a03 * b07,
            a32 * b02 - a30 * b05 - a33 * b01,
            a20 * b05 - a22 * b02 + a23 * b01,
            a10 * b10 - a11 * b08 + a13 * b06,
            a01 * b08 - a00 * b10 - a03 * b06,
            a30 * b04 - a31 * b02 + a33 * b00,
            a21 * b02 - a20 * b04 - a23 * b00,
            a11 * b07 - a10 * b09 - a12 * b06,
            a00 * b09 - a01 * b07 + a02 * b06,
            a31 * b01 - a30 * b03 - a32 * b00,
            a20 * b03 - a21 * b01 + a22 * b00) / det;
    }

    #define isNaN(x) ((x) != (x))
    #define isInf(x) ((x) == (x) + 1.0)
#else
    #define transpose2(m) transpose(m)
    #define transpose3(m) transpose(m)
    #define transpose4(m) transpose(m)

    #define inverse2(m) inverse(m)
    #define inverse3(m) inverse(m)
    #define inverse4(m) inverse(m)

    #define isNaN isnan
    #define isInf isinf
#endif

float hash(in float h) {
    return fract(sin(h) * 43758.5453123);
}

float noise(in vec3 x) {
    vec3 p = floor(x);
    vec3 f = fract(x);
    f = f * f * (3.0 - 2.0 * f);

    float n = p.x + p.y * 157.0 + 113.0 * p.z;
    return mix(
        mix(mix(hash(n + 0.0), hash(n + 1.0), f.x),
            mix(hash(n + 157.0), hash(n + 158.0), f.x), f.y),
        mix(mix(hash(n + 113.0), hash(n + 114.0), f.x),
            mix(hash(n + 270.0), hash(n + 271.0), f.x), f.y), f.z);
}

float fbm(in vec3 p) {
    float f = 0.0;
    f += 0.5 * noise(p);
    p *= 2.01;
    f += 0.25 * noise(p);
    p *= 2.02;
    f += 0.125 * noise(p);

    return f;
}

// the unit vector \`n\` octahedral-encoded in 2 × 12 bits over 8-bit rgb, \`a\` (unit interval) in alpha; rgb 0 is not
// produced (a zero vector, nothing drawn, see \`unpackRGBAToNormal\`)
vec4 packNormalToRGBA(const in vec3 n, const in float a) {
    vec2 p = n.xy / (abs(n.x) + abs(n.y) + abs(n.z));
    if (n.z < 0.0) p = (1.0 - abs(p.yx)) * vec2(p.x >= 0.0 ? 1.0 : -1.0, p.y >= 0.0 ? 1.0 : -1.0);
    vec2 q = floor(clamp(p * 0.5 + 0.5, 0.0, 1.0) * 4095.0 + 0.5);
    if (q.x == 0.0 && q.y == 0.0) q.y = 1.0;
    float xHigh = floor(q.x / 16.0);
    float yHigh = floor(q.y / 256.0);
    return vec4(vec3(xHigh, (q.x - xHigh * 16.0) * 16.0 + yHigh, q.y - yHigh * 256.0) / 255.0, a);
}

// the unit vector of \`packNormalToRGBA\`, a zero vector for rgb 0 (cleared)
vec3 unpackRGBAToNormal(const in vec4 v) {
    vec3 c = floor(v.rgb * 255.0 + 0.5);
    if (c == vec3(0.0)) return vec3(0.0);
    float gHigh = floor(c.y / 16.0);
    vec2 p = vec2(c.x * 16.0 + gHigh, (c.y - gHigh * 16.0) * 256.0 + c.z) / 4095.0 * 2.0 - 1.0;
    vec3 n = vec3(p, 1.0 - abs(p.x) - abs(p.y));
    float t = max(-n.z, 0.0);
    n.x += n.x >= 0.0 ? -t : t;
    n.y += n.y >= 0.0 ? -t : t;
    return normalize(n);
}
`;
