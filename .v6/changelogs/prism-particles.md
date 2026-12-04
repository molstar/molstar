## Particles

- [Breaking] Particles are opt-in: `ParticlesRegistry` (`@molstar/plugin/particles-registry`) holds the particle
  formats, transformers, representations, themes and animation, and `DefaultRegistry` none of them; the classic viewer
  composes it and reads particle files as before.
- Small real particle files for tests and stories in `data/examples/particles/` (CryoET Data Portal, RELION, Dynamo,
  Artiatomi, Simularium), with their sources and licenses.
- Particles without radii are drawn at half the typical distance between neighbors (the `particle-size` theme's
  `defaultSize` is 0, "from the spacing", instead of 1 Å; `getParticleSpacingRadius`), so cryo-ET picks show at about
  their size.
- A particle reads "Particle 165 · tomo 1 · class 2 · cc 0.4213" in bold, its list's name beneath (was "list | #165 |
  tomo 1 | …"); several are "N particles".
