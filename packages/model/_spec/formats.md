# Formats

`src/formats/`: readers into models, coordinates, topologies, volumes and particle lists; writers.

## 1. Structures

- `ModelFormat<T> = { kind, name, data }`; each format has a namespace with `is()` (by `kind`). PDB models are
  `MmcifFormat` with the PDB kept in `data.source`.
- Every structure reader builds `BasicData` (`basic/schema.ts`, a subset of mmCIF tables; `createBasic` fills missing
  tables and, normalizing, substitutes `label_*`/`auth_*` columns for each other) and calls
  `createModels(basic, format, ctx)` (`basic/parser.ts`), which returns an `ArrayTrajectory`:
  - standard: `atom_site` split by `pdbx_PDB_model_num`, each run sorted (`sortAtomSite`) and made a model; a model
    whose tables equal the previous one's shares its topology (model.md §3);
  - integrative (`ihm_model_list` present): atomic plus coarse spheres and gaussians.
- Readers: mmCIF/BinaryCIF (`mmcif.ts`; `MmcifFormat` sits apart in `mmcif-format.ts` so code can recognize mmCIF models
  without loading the parser), CCD (ideal and model coordinates), PDB/PQR/PDBQT (via `pdbToMmCif`), GRO, MOL, SDF, MOL2,
  XYZ, CIF core, cube, LAMMPS data and trajectory.
- Coordinates only: DCD, XTC, TRR, NetCDF, LAMMPS trajectory. Topologies only: PSF, PRMTOP, TOP (bonds as 0-based index
  pairs).

## 2. Format properties

`FormatPropertyProvider.create(descriptor, { asDynamic?, perModel?, cachePerFormat? })`
(`structure/common/property.ts`): a registry from `ModelFormat.kind` to an `obtain(model)`.

- `get` stores the result, `undefined` included, in the static, dynamic or per-model bag (model.md §3) under the
  descriptor's name and checks that bag, not `customProperties`: same-topology models share `customProperties` but not
  dynamic data, so the descriptor's presence would hide the value of every model after the first one asked.
- `cachePerFormat` memoizes per `model.sourceData` (a `WeakMap`): one value for every model of a file.
- Registration is an import side effect of the reader module (`mmcif.ts`, `cif-core.ts`; `pdb.ts` imports `mmcif.ts` for
  it).

| Provider                  | Bag                 | From                                                                                                 |
| ------------------------- | ------------------- | ---------------------------------------------------------------------------------------------------- |
| `ModelSymmetry`           | dynamic, per format | mmCIF (assemblies, spacegroup, NCS); `fromCell` by other readers, frames                             |
| `Model.PeriodicBox`       | dynamic             | frames with a cell or `Frame.box`; GRO; LAMMPS; NAMD `.xsc` (`namd-xsc.ts`)                          |
| `ModelSecondaryStructure` | static              | mmCIF `struct_conf`, `struct_sheet_range`                                                            |
| `StructConn`              | static              | mmCIF `struct_conn`                                                                                  |
| `ComponentBond`           | static, per format  | mmCIF `chem_comp_bond`; set by CCD                                                                   |
| `IndexPairBonds`          | dynamic             | mmCIF `molstar_bond_site`; set by MOL/SDF/MOL2, CIF core, LAMMPS, topologies                         |
| `AtomSiteAnisotrop`       | dynamic             | mmCIF (by each model's atom ids; of a PDB file also by the model's number), CIF core (by atom label) |
| `AtomPartialCharge`       | per model           | set by PDBQT, PQR, MOL2, LAMMPS                                                                      |

`IndexPairBonds` index atoms by their rows in the model (`Model.getAtomRows`, model.md §2), whoever sets them;
`maxDistance` (default -1: an element-based threshold; `Infinity`: trust the table; a per-bond `distance` takes
precedence), `cacheable`, and operators per bond (assemblies written with operator ids). The frames of
`trajectoryFromModelAndCoordinates` share the model's value: no format provider gives a value a reader set.

**Bonds by id.** Where a file's bonds name atoms by ids, these are any numbers or labels in any order (MOL2, LAMMPS
data, V3000 MOL, CIF core): a reader gets rows from `common/atom-rows.ts` (`bondAtomRows`, `atomRowsById`), never by
subtracting 1, and a bond to an atom the file does not give is dropped with its values. PSF, PRMTOP and TOP number atoms
by position, as V2000 MOL: there the number less 1 is the row. `structure/_test/atom-order.test.ts` has each reader on
one molecule in several orders, ids and models: a new reader joins it.

**LAMMPS atoms** are in id order, whatever order a data file or a dump's frame lists them in (`getCanonicalOrder`; the
file's order where ids repeat): each processor writes its own, so no two files agree, and a frame's coordinates go by
the order alone.

**Elements** are the file's where it states them (LAMMPS data's mass comments and dumps' `element` column, PRMTOP's
`ATOMIC_NUMBER`), else guessed: from atom names (PSF, PRMTOP, TOP, GRO, CIF core), or in LAMMPS data from masses that
are an element's atomic weight as files write it (`common/element-mass.ts`: CH2 is not N), in units of amu and not all 1
(a bead model's). Else the atom has its type's number and no element: a wrong element gives wrong radii, bonds and
colors without a message.

## 3. Volumes and particles

- Volumes: CCP4/MRC, DSN6, DX, cube, density server, segmentation, structure factors and MTZ (through
  `shared/reflections.ts`). Each gives a `Volume` with one identity instance. CCP4 header stats are trusted unless they
  are all zero or NaN.
- A density server's block is read to plain data first: `getDensityServerGrid` gives the samples' dimensions along a, b
  and c, the values and the axes they run along (fastest first), the cell, the fractional box and whether it repeats;
  `volumeFromDensityServerData` is written on it. Why: a consumer that draws or samples a block itself needs no
  `Volume`, and the reordering of the axes is written once.
- A volume server is addressed here (`formats/volume/volume-server.ts`): its header's type (`VolumeServerHeader`) and
  the URLs of a map's header, its whole cell and a Cartesian box in it, at a detail level. Why here: they are of a box
  in a cell, beside the reading of what the server answers, and no plugin is needed to ask; the plugin's streaming uses
  them and re-exports the type. The sampling a detail level is answered at is the server's choice, read from the answer:
  its header does not say it.
- A CryoET Data Portal record is taken by its `type`, every type named (`assertUnreachable`): an oriented point with its
  rotation, a point and an instance point with none. Why: a type the reader gains must not read as another.
- Particles: Artiatomi, Dynamo, RELION STAR, CryoET Data Portal NDJSON, Simularium (a lazy `ParticleTrajectory`), mmCIF
  assemblies (`createParticleListFromMmcifAssembly`), particle packs (`pack.ts`).
- A particle pack holds what a `ParticleList` and its `sites` targets use, nothing else: positions, and rotations and
  radii where the list has them; fibers, numeric attributes, the cell; a row a target (its id, name, entity,
  compartment, particle range, radius, its sites and their chains as runs; the sites quantized: int16 positions by the
  target's origin and scale, 8 bytes a site with a type indexing a table of radii and, where every target's sites have
  them, elements (atomic numbers, version 5; a type a distinct radius, element and residue's name: S and P share a
  radius); the rotations snorm16, 8 bytes a particle within about 1e-4 rad, read as they are: `ParticleRotations`; the
  positions on a 21-bit grid of the list's box, 8 bytes a particle within half a step, the yeast cell's 0.011 Å:
  `GridPositions`). Why: it is the list's storage, read as views, not a document for other tools (mmCIF stays the
  exchange format).
  - The particles sorted by target, a target's particles a range: its id, entity and compartment stored once, not per
    particle; no keys (a particle's key is its index in the pack). The writer refuses a target whose particles differ in
    what it stores once. A target's particles' radius is one by definition: stored once (the largest where a list's
    differ: an operator's scale read from its quantized matrix, 0.15% in MG_1184).
  - Templates (version 7, written only where the list has them; 6 otherwise, so older readers keep reading the rest): a
    target of kind `particles` a row's `template` (an index of `templates`, the center it is placed about), a template a
    document of its own (`templates`: its targets, tables and blocks, the blocks in the same file after the top list's),
    written by target once for every target placing it, read once into one list (views of the same bytes);
    `ParticleNesting.check` on read. A template has no templates (two levels, model.md §5), and a list with templates is
    not tile-ordered (refused: a tile set's ranges are of its own particles, not a copy's) and has no density grid of
    its own (a copy's volume is its template's particles'). Why in one file: the template's bytes once, a copy 8 bytes
    of position and 8 of rotation (the isg cell 2×2×2: 17.2 MB nested, 68.7 MB flat). `scripts/particle-grid-pack.mjs`
    writes its grids nested (`--nz` a third axis; `--flat` the copies written out, tile-ordered where asked). A template
    written by target, each target's particles in its levels' sample order (`sampleOrdered`: `Particle.getSampleOrder`
    its own order, no sort), with its boundary of the positions as written, rounded outward (`boundary`); both optional,
    without them computed where read (older packs, older readers ignore them: no version of their own). Why: the yeast
    cell's template's levels sorted its 31.5 M particles at each load, its sphere a pass over them (the nested 2×2's
    representation 3.2 s, 1.1 s with them). A flat list keeps its order (by target, by tile where tile-ordered). A
    template larger than a store page's particles a tile tile-ordered (`templateTiles`, by default a tile about a store
    page's 8,192 particles: the yeast cell 16 an axis), a tile's by target, each target's in its sample order (the
    levels' pick by its runs across the tiles), its density grid kept (no tiles' opacities: what places its copies'
    occlusion). Why: a store page of a target spread over the template reached by every near view; by tile near each
    other (the yeast 2×2's leaf values inside a copy 448 to 214 MB, its load 0.7 s more: thousands of targets a tile,
    their runs 2.3 M).
  - A 64-byte header (`MSPK`, version, byte order mark, the JSON's offset and length), the blocks at multiples of 256
    bytes (WebGPU's copy alignment), then the JSON of the small tables and the blocks' directory: raw little-endian
    arrays, no encoding, so they are views of the file (a compressed block cannot be viewed; transport compression is
    the server's). The JSON after the blocks: their offsets known when it is written.
  - A target's sites written in a spatial order (`ParticleSites.inSpatialOrder`: Morton order of a fine grid over their
    box, each chain's among its own), as the mmCIF reader orders them at load where asked (`spatialOrder`, off by
    default: its cost at load). Why: a level of detail keeps every stride-th site, and a pack's sites are read as views,
    no order made at load (graphics' `levels-of-detail.md` §7).
  - The reader's list holds the targets, entities, compartments and radii as runs (`ParticleValues`), a value a target,
    and no keys.
  - A target's bounds (`bounds`, optional in its row: its positions' box and largest distance from its center, rounded
    outward to 0.001 Å), what its placement needs of its positions without a pass over them (`Particle.getRangeBounds`:
    the grid's cell size); a pack without them (older, the same version) has them computed at the first use, one pass
    for all targets. Not a format version: an optional field, read where present.
  - Tile-ordered (version 6, the writer's `tiles`, opt-in): the particles by tile of a grid of n³ cells over their box
    (n a power of two, as `ParticleTiles` makes it), the tiles in Morton order of their cells, a tile's particles by
    target; a target's particles runs, one a tile it is in (`target.runs`: first particle, target id), its row's
    `particleOffset` -1; the tiles a directory (`tile.ranges`: cell id, first particle, count; `tile.boxes`: the
    centers' box, float32 rounded outward) given to the list (`ParticleTiles.setDirectory`). A tile set of that grid or
    a power of two coarser (a coarse cell's cells consecutive in Morton order) is made from it, no pass over the
    particles, a tile a range of every block; another grid orders the list again. Why the written tile size, not a finer
    grid: a fine cell's targets are runs of their own, and the yeast's runs at 16³ are 2.29 M, at 32³ 5.9 M, at 64³ 11.6
    M (a run a store record). No bounds a run (2.29 M rows): computed where asked. The keys are the pack's indices, as
    any pack's. Its list drawn whole: where culled on the GPU by its tiles (`ParticleTileView.ofWhole`: a tile a range,
    the page store's object), the yeast's 3.0 s against 2.2 s by target; else a target an index set, not a range (its
    poses gathered, its bounds its runs' united, `Particle.getIndicesBounds`), 5.3 s.
  - A tile-ordered pack's tiles' opacities (`tile.opacity`, `tiles.opacityBlocks`: 4 by default, 0 none): a tile's
    blocks' optical densities (`ParticleTileOpaque.computeOpacity` of its particles as written, its targets' volumes;
    256 B a tile at 4³), what the camera's occlusion needs without a compute pass over the particles (the yeast's
    written in 2.8 s more); a coarser set's tile its cells' blocks side by side ((2b)³: a molecule spread over its own
    cell's blocks, so not the coarse tile's own computation block by block, the same cross-sections).
  - A pack by target's density grid (`density`, `densityBlocks`: 64 along the box's longest side by default, 0 none; a
    tile-ordered pack none, its tiles' opacities are): its particles' optical densities on near-cubic blocks over their
    centers' box (`ParticleTileOpaque.computeDensity`, as `computeOpacity`; about 1 MB, the yeast's written in 1.3 s
    more), read onto the list (`ParticleDensityGrid`): what the GPU's occlusion is primed from as the list is drawn
    whole, without a pass over the particles at load (computed there, opt-in: `ParticleDensityGrid.computeTask`, in
    chunks, the yeast's 2.6 s).
  - A tile-ordered pack read by range (`pack-stream.ts`): a source of byte ranges (`ParticlePackSource`: bytes, a `Blob`
    by `slice`, a URL by HTTP ranges in the plugin; `batched`: a few reads in flight, ranges near each other one read),
    its header and document, then the tile set (`createParticleTileSetFromPack`, on its written grid): the directory,
    the opacities and the targets' runs read at once (the yeast's 22 MB of 731 in 0.16 s), a tile's range of the
    position, rotation and attribute blocks when its tile is asked, a target's sites when it is (once). A tile's list as
    a whole list's tile is (its keys the pack's indices, runs, its bounds by its box); the catalog from the targets'
    rows (their reach as written: required). Its fibers not read (a tile's list has none, as a whole list's tiles). Why:
    a pack larger than an `ArrayBuffer`, and the first tiles drawn before the rest is read. A target's sites every
    `siteStride`-th where asked (`ParticleSites.coarsen`: read, the kept ones copied; drawn as that stride's level of
    detail, `ParticleSites.stride`): a view's targets a tenth of the memory at 10, its floor on a phone.
  - A URL read by range needs its server to answer `Range` requests (206) and to tell the file's size: the answer's
    `Content-Range`, which another origin reads only where the server sends
    `Access-Control-Expose-Headers: Content-Range` (and allows the `Range` request header), else a `HEAD`'s
    `Content-Length` (CORS-safelisted), else the pack's own: its document's end or its last block's (the header read
    first, the document's range then served to the reader once). Why: a presigned URL is signed for `GET` alone (its
    `HEAD` refused) and its bucket exposes no headers by default. Where none gives it (or the server ignores ranges):
    the pack read whole, the plugin's log saying why (`getUrlRangeSource`).
  - A block's sizes agree (`parseParticlePackDocument`): its `byteLength` its `count` × `components` values of its type,
    a block of a value a particle (`position`, `rotation`, `attribute.*`) of the pack's `count`, else it is not read,
    named. Why: a view of it reads `count` × `components`, into the next block where they disagree.

  - Coarse levels of a tile-ordered pack (`tiles.levels`, `WriteParticlePackOptions.levels`, the CLI's `--levels`): an
    octree over the tiles' grid, level `L` (1 to `log2(dimensions)`) a node a cell of the grid of `dimensions >> L`
    cells an axis, of each target every `8^L`-th of its particles in the node's tiles (at least one; in Morton order of
    a 512³ grid over the box: spread over it), copies in blocks of their own (`node.position`, `node.rotation`,
    `node.attribute.<name>`; `node.keys` a copy's index in the pack, `node.runs` its targets' runs, `node.scales` a
    run's scale: the cube root of its target's particles there over those kept, `node.ranges` a node's level, cell,
    first and count, `node.boxes` its centers' box). Read by range a node is a tile of the set (`ParticleTileLevels`:
    its slots after the particles', a run's particles drawn larger by its scale, `ParticleList.scales`; a pack of no
    `node.scales` by `2^L`, `ParticleList.scale`); a reader of none, and the whole read, ignore them. By target, each
    its own scale: each target's volume in a node kept, a target rarer than `8^L` there kept (a sample by count keeps
    the volume only on average, its large molecules sampled more or less than its small). Why: a far region drawn as a
    few thousand particles read as one range (the yeast's root 7.7 k of 31.5 M), a whole cell within a phone's memory;
    copies, not the tiles' prefixes (a node's sample of 512 tiles one read, not 512). About a seventh more particles
    written (the yeast's 731 -> 825 MB, 17 s).
  - A target's reach and volume (`reach`, `volume`, version 6: `ParticleTileCatalog.getTargetRadius` and
    `getTargetVolume` of its sites as written, what a reader computes): a tile set's catalog without a pass over the
    sites (the yeast's 0.8 s); computed where absent.
  - The sites' residues' names (`label_comp_id`): `siteResidueNames`, the first empty (not known: not given, or `UNK`),
    and `siteResidues`, an index of them a type, so a type is a distinct radius, element and name (the yeast cell's 7
    types 170). Why: the type is a uint16 a site already, so no byte more a site, and spheres and surfaces color by it
    through the table they look up. Names alone, no sequence index (2 to 4 bytes a site): a color by a residue's place
    in its chain needs one.
  - The sites' kinds (`siteKinds`, a type apart by them too, optional): `ParticleSiteTrace.Kind` and one more, 0 not
    known: what a site's residue is of by its trace's point, its secondary structure (`withStructureSiteTrace`: the atom
    of the structure at its place). Why by site, the trace's points having them: a site does not tell its point, and
    spheres and surfaces color as the cartoon they hand over to. No byte more a site.
  - A target's bonds (`bonds`, optional in its `sites`: a range of words of the `site.bonds` block and how many bonds;
    `particle-packed-bonds.ts`), by distance, written by default where all targets of sites have elements, none of a
    coarse target or read. Each bond once, at its lower site, its partner by its offset (places further along): the
    sites lie in Morton order, so most offsets take one byte. Two bits a site of how many bonds go up (3: three or more,
    the rest before its offsets), then the offsets as varints; and a start a block of 64 sites, so that a GPU unpacks
    the blocks side by side. About 1.5 bytes a bond, 8 to 15 % of a pack. Why: no search as a view comes near (0.75 s
    for 1.7 million atoms). They hold for the order written: sites ordered again or coarsened drop them. A target of no
    bonds says so (`count` 0), one without `bonds` is searched.
  - A target's sites' trace (`trace`, optional in its `sites`: a range of the `site.trace` block, int16, 6 a point,
    `ParticleSiteTrace.pack`): its polymers' control points as they are drawn, a residue each: the position as the
    sites' (their origin and scale), the direction across octahedral (2 B), kind (as the secondary structure theme tells
    apart, drawn as fewer: `getShapes`), caps and chain neighbors as bits, and its residue's name (an index of
    `siteResidueNames`). A block of another width is refused: written again. Final frames, not the atoms to make them
    from: sites keep no sequence or atom names, and coarsened sites (`ParticleSites.coarsen`) have lost the atoms.
    PetWorld's: 188 k points, 2.3 MB on 38 MB. Made from a structure (`createStructureSiteTrace`,
    `formats/particles/site-trace`: its units' frames, `props/computed/polymer-trace/`, a part of a chain closed at its
    ends); the mmCIF particle reader's targets get theirs with `traces` (a model built of the file for it, the module
    loaded only then: the reader builds none otherwise).
  - A target's sites' extremes (`extremes`, optional in its `sites`: the quantized positions' min and max of each chain,
    of all sites without chains; `ParticleSitesQuantized.extremes`): a chain's box, its boundary's, decoded as the sites
    are with no pass over them (the yeast cell's 20 M sites: 113 ms at load); computed where absent. An optional field
    as the bounds are.
  - A target's sites' dimension (`dimension`, optional in its `sites`: `ParticleSites.dimension`, its layout's, what its
    levels' strides are by): estimated as written, where absent as the spheres load, which waits for it with thousands
    of targets. An optional field as the extremes are.
- A list's per-particle values (`ParticleList.targets`, `entities`, `compartments`, `radii`) are `ParticleValues`: an
  array, or runs (a value a run of consecutive particles). Why: a list sorted by target holds a target's values once,
  not a particle (the yeast cell: 0.63 GB). Readers take either: `ParticleValues.get` for a particle (a binary search,
  the run found last tried first), `forEachRun` (`forEachRun2` for two) to visit all, `map` to derive per-particle
  values in the same form (a theme's color index: a value a run), `toArray` only where a whole array is needed. `keys`
  is optional: without, a particle's key is its index past `firstKey` (a tile's list: its first particle's index in the
  whole, not 4 B a particle), read by `Particle.getKey`.

## 4. Writers and export

- `writer/`: MOL, SDF and MOL2 encoders over `atom_site` (component atoms and bonds supplied by the caller), and
  `CCP4Writer.writeMrc`.
- `model/structure/export/mmcif.ts`: `to_mmCIF`, `encode_mmCIF_categories` for structures of one model. Categories are
  copied from the source or generated (`_entity`, `_atom_site`, secondary structure, `_struct_asym`, `_entity_poly*`,
  `_chem_comp*`, `_pdbx_nonpoly_scheme`), plus custom properties with `cifExport`. Mol\* extensions:
  `molstar_atom_site_operator_mapping` (read back by the parser) and, if asked, `molstar_bond_site`.
