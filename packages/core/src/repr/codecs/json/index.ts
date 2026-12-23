/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// @molstar/core/repr/codecs/json: the JSON codec, the default interchange (_spec/codecs.md "Codecs").

export { InexactJsonError, parseJsonExact } from './integers.js';
export { fromJson, JsonCodec, type JsonOptions, jsonCodec, parseJson, printJson, toJson } from './json.js';
