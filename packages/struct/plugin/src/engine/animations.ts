/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The engine's exportable animations no feature registers (plugin › Canvas › Animation): Unwind assembly, Spin
// structure and Animate time, for an extension's engine hook to register (video export's Other) until animation
// providers exist (F-ANIM-3). A module of its own: no bundle carries it but the chunk that imports it.

import { AnimateAssemblyUnwind } from '@molstar/plugin/state/animation/built-in/assembly-unwind';
import { AnimateStructureSpin } from '@molstar/plugin/state/animation/built-in/spin-structure';
import { AnimateTime } from '@molstar/plugin/state/animation/built-in/time';

/** v5's exportable animations besides the camera's and the snapshots' (registered as a registry entry's `animations`). */
export const ExportableEngineAnimations = [AnimateAssemblyUnwind, AnimateStructureSpin, AnimateTime] as const;
