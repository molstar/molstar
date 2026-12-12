## Graphics

- A particle page store replaces a known target given another `ParticleTarget` of the same geometry kind in place (its
  member's geometry; pages written again only where its center moved) instead of making everything again (2M
  particles, 50 targets: 3.7 ms against a 49–55 ms reset of 245 pages).
