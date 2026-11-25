/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The particle lists' configuration (plugin › Particles): `config.particles.*`.

export interface ParticlesConfig {
  particles: {
    star: {
      /** A STAR file with several tomograms opens `first` (the source form changes it), or `all`. */
      tomograms: 'first' | 'all';
    };
    /** A list's frames (Simularium): one player at a time, as a trajectory's. */
    playback: {
      mode: 'loop' | 'palindrome' | 'once';
      /** 5: one pass over every frame. */
      secondsPerPass: number;
    };
    /** `particles.focus`: the radius framed around one particle when its list has none (Å). */
    focusRadius: number;
  };
}

export function ParticlesConfigDefaults(): ParticlesConfig {
  return {
    particles: {
      star: { tomograms: 'first' },
      playback: { mode: 'loop', secondsPerPass: 5 },
      focusRadius: 50,
    },
  };
}
