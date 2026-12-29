## Plugin: Automatic Detail of particle lists

- Particle packs with atoms open with Automatic Detail: molecules in more detail the nearer they are, as a surface, then
  a cartoon, and ball & stick over the cartoon up close, with element colors. Also an action on a particle list
  ("Automatic Detail"; `ShowParticleDetail`, `showParticleDetail` in `@molstar/engine/state/helpers/particle-detail`),
  its distances, surface, sphere size and LOD tolerance to set.
- What a layer of `setParticleLayers` draws in place of what it can't (a lipid in a cartoon, as spheres) shows only
  where no other layer draws the molecule.

## Graphics: ball & stick

- Particle targets can be drawn as `ball-and-stick` (WebGPU, WebGL2 and WebGL1; on the page store and off it). Bonds are
  the pack's; where it has none, a new search finds them from how close the atoms are once a view comes near. Targets
  that are structures keep their own bonds. The sticks are made in the background. `sticksUntil` is how far they are
  drawn, in Å a pixel (0.7 by default), `stickMinPixels` their least width on screen (1 pixel), `stickMemory` the memory
  they are kept within; farther off, and for molecules without bonds, spacefill's spheres.
- Ball & stick of structures has levels of detail by size on screen: with `lodPixelSize` above 0, balls and sticks are
  drawn until `sticksUntil`, at least `stickMinPixels` wide, and solid spheres after, as spacefill's. On by default for
  structures of 30,000 residues or more (the 16.3M-atom assembly of 1M4X seen whole: 9.5 → 1.7 ms a frame).
- [5.x] Fix spacefill keeping its bounds as the size theme changes: atoms drawn larger could be culled at the view's
  edge.

## Graphics: cylinder impostors

- [Breaking] Cylinders are drawn as quads by the shared quad indices, 6 indices a cylinder instead of 12: ball & stick
  particle targets take about a quarter less time a frame (`isg_mature` close up 18.1 → 13.4 ms).
- [5.x] Fix cylinder impostors seen exactly end on in an orthographic view: they were not drawn.
- [5.x] Fix cylinder impostors colored by position (a volume's colors): the colors went in steps along a bond.

### Migration

- `drawCount` of cylinders' values is 6 a cylinder (was 12). `BoxItems` and `BoxIndexPattern`
  (`@molstar/graphics/gl/quad-indices`), `boxIndices` of the contexts' resources and `GraphicsLimits.maxBoxItemCount`
  are removed: cylinders use `QuadItems`, `quadIndices` and `maxQuadItemCount`.

## Graphics: representations layered by distance

- Particle targets: `lodUnit`, what their range (`lod`) counts in: Å from the camera plane, or the size on screen (Å a
  pixel), as levels of detail do. Images and ray picks follow the canvas; an orthographic view shows the layers of the
  perspective one.
- `VisualBands.handOverScreen`, `VisualBands.toScreen` and `unit` of `setParticleLayers`' hand-over: layers handing over
  by size on screen, each over a share of its boundary.
- Particle targets: `colorLevels`, colors by element, residue name, secondary structure, sequence id or hydrophobicity
  near the camera (a carbon's the next level's, its particle's own or its element's), up to four levels by size on
  screen, in spacefill, surfaces and cartoons; or by the list's own colorings (entity, compartment, hierarchy, index,
  attribute) in every type, volumes and shapes drawn as meshes too.
- `colorLevels` of `setParticleLayers`: these colors given once for all layers; `getParticleLayerColors` and
  `getParticleLayerColorJumps` tell what a layer shows at a size, and where a hand-over changes the color.
- `fallbackLod` and `fallbackSize` of particle targets: the range and the size of the spheres drawn in place of a
  cartoon where there is no trace; `VisualBands.without`: the range that other layers leave.
- `RendererProps.levelSpread`: how far the copies at one distance are apart in changing their level of detail (0.5, as
  before); 0 changes them all at the same distance.

## Graphics: cartoons and surfaces

- Structures' cartoons and surfaces have levels of detail by default (`lodTolerance` 4), switching (`lodFade` 0);
  particle targets' overlap as before (0.1).
- Cartoons (structures and particle targets): `lodFade`, the overlap of their levels of detail, as surfaces have.
- Structures' cartoons are drawn from control points by default on WebGPU (`tryUseGpu`): no mesh built or held.
- A large structure's cartoon (5,000 unique polymer residues or more) built as a mesh (WebGL2) has its finer levels made
  as a view wants them by default (`lodOnDemand`), at the automatic quality as fine as a medium structure's up close; a
  geometry export makes the finest of all first (`Canvas3D.holdFinestLevels`).
- Cartoons built as meshes turn their ribbons evenly in tight turns, where they pinched or folded; those of particle
  targets (WebGL, exports) are made three times as fast.

## Graphics: culling, levels of detail and memory

- Layers of very large particle lists are culled faster (WebGPU): the full yeast cell (31.5M particles, with Automatic
  Detail) takes 13.5 → 8.5 ms a frame close up and 16.0 → 10.1 whole, on the page store 11.8 → 9.5 whole. There a
  frame's CPU time as the camera moves is 5.5 → 2.9 ms.
- Representations of one particle list hold its poses and most else they have in common once, whichever is made first
  (WebGPU, on the page store and off it): the full yeast cell (spacefill, cartoon and surfaces as layers) holds 5.2 →
  2.6 GB on the GPU, on the page store 9.0 → 3.4 GB; `MG_1184` 580 → 409 MB, on the page store 1,017 → 564.
- The page's arrays of the same cell: 1,409 → 1,157 MB, on the page store 2,601 → 1,950.
- Moving through the full yeast cell off the page store: 109 to 251 → 38 ms a frame.
- Very large Gaussian surfaces on the GPU are made in the bricks their atoms touch, not over their whole grid: one of
  1.7M atoms takes 2.8 → 0.4 GB while it is made.
- Highlights and selections of particle targets take memory once something is marked, not before.

## Model

- Particle packs hold their targets' bonds (`ParticleSites.bonds`, `ParticlePackedBonds`; about 1.5 bytes a bond, the
  option `bonds: false` of the writer leaves them out), so that no search is needed. On WebGPU the sticks are unpacked
  from them on the GPU.
- `getParticleSiteBonds`, `prepareParticleSiteBonds` (`@molstar/model/model/particles/particle-site-bonds`): the bonds
  of a target's atoms, the pack's or, where it has none, found from how close the atoms are. The search uses the
  distance limits structures use for each pair of elements; unlike theirs it knows no residue's bonds, alternate
  locations or bond orders.
- Particle packs and particle lists from mmCIF keep the names of their atoms' residues (`ParticleSites.residues`), and
  of their traces' points; and their atoms' secondary structure where traced (`ParticleSites.kinds`). A pack with traces
  written before is refused: write it again.
- `Particle.getKey`: a particle's key; a list whose keys count on from a number has that number alone
  (`ParticleList.firstKey`), no `keys`.

## Apps: Viewer

- Particle packs open with the canvas set for them: occlusion at many scales, no far clipping, no gaps through dense
  layers.
