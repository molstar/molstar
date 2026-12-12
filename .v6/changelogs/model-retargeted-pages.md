## Particle lists: retargeted pages

- A slot list's next version reports a page given other targets alone (`Particle.withTargets`) in
  `ParticlePagesChange.retargeted`, no longer as removed and added; the particle page store keeps such a page's block
  instead of writing it again.
