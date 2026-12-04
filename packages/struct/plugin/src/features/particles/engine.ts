/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What the `particles` feature registers with the engine (plugin › Particles), from this chunk: the engine's opt-in
// particles registry (formats, representations, their themes, the list transforms, tiles, the frames' animation).
// Importing it registers the particle transformers, which a session holding particles needs. A composition without
// the feature (the minimal one) carries none of it.

export { ParticlesRegistry as ParticlesEngineEntries } from '@molstar/plugin/particles-registry';
