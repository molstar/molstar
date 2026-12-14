# Draft: shared geometry, the signatures

Pure code on typed arrays in `@molstar/core`. The conventions of every export: an `out` comes first and is returned or
filled; a query allocates nothing; coordinates are doubles, kept as given; a ray's distance `t` is in lengths of its
direction, which need not be a unit vector (a point of it is `origin + t * direction`). Every export is additive.

Callers are the code in this repository that could call the export as it is, or none.

## Keyed draws (`data/util/hash-functions`, `math/linear-algebra/3d/quat`)

```ts
/** A uniform number in [0, 1) that depends on its arguments only */
export function keyedUniform(seed: number, key: number, draw?: number): number;

namespace Quat {
  /** A uniformly distributed unit quaternion from three keyed draws, `draw` to `draw + 2` */
  export function fromKeyedUniform(out: Quat, seed: number, key: number, draw?: number): Quat;
}
```

- **The value** is `pcgHash(draw + pcgHash(key + pcgHash(seed))) / 2^32`: no state, so the draw of a key is the same
  in any order and an edit of one key leaves the others' draws. `pcgHash` is a bijection of 32 bits, so under one seed
  and draw two keys never share a value.
- **The rotation** is Shoemake's subgroup method ("Uniform random rotations", Graphics Gems III, 1992): uniform over
  the rotations, which normalized uniform components are not.
- **Edge cases**: the arguments are taken as 32-bit unsigned integers, so `-1` is `0xffffffff` and a fraction is
  dropped.
- **Callers**: none. `eMeansBatch` (`math/geometry/kmeans.ts`) is the same nesting kept in integers for its GPU port.

## A grid of spheres (`math/geometry/lookup3d/sphere-grid`)

```ts
export class SphereGrid {
  constructor(cellSize: number, capacity?: number);
  readonly count: number;
  /** Adds a sphere; its index, counted from 0 in the order added */
  add(x: number, y: number, z: number, radius: number): number;
  /** Whether a sphere of the grid is nearer than `gap` to this one, surface to surface */
  overlaps(x: number, y: number, z: number, radius: number, gap?: number): boolean;
  /** Removes every sphere, keeping the memory */
  clear(): void;
}
```

- **No box**: the cells are hashed, so a sphere goes anywhere and the extent is not known up front.
- **Mixed radii**: a sphere lies in the level whose cell, `cellSize * 2^level`, holds its diameter. One large sphere
  then widens no search among the small ones.
- **Overlap is strict**: spheres that touch, or are exactly `gap` apart, do not overlap. A negative gap lets spheres
  sink into one another by that much.
- **Edge cases**: an empty grid; a radius of 0 (a point); a query wider than the grid reads every sphere once instead
  of every cell; a coordinate that is not finite, a negative radius or a cell size or a capacity that is not positive throws a
  `RangeError` where it is added.
- **Callers**: none. `GridLookup3D` and `NearestGrid3D` are built over all their positions at once.

## Polylines (`math/geometry/polyline`)

```ts
/** The points of a polyline are flat: x, y(, z) for each */
export type PolylineDimension = 2 | 3;
export function polylineLength(points: ArrayLike<number>, dimension: PolylineDimension): number;
/** The indices of the points kept, ascending */
export function simplifyPolyline(
  points: ArrayLike<number>,
  dimension: PolylineDimension,
  tolerance: number,
): Uint32Array;
/** Fills `out` with points equally spaced by arc length, as many as it holds */
export function resamplePolyline<T extends NumberArray>(
  out: T,
  points: ArrayLike<number>,
  dimension: PolylineDimension,
): T;
```

- **Simplified** by Ramer, Douglas and Peucker: the points kept are the line's own, given as indices, so what is stored
  for each point can be taken by them too. Distances are to the segment, not to its line, so a line that turns back on
  itself, or a closed one, stays within the tolerance.
- **Resampled** along the line as given: the first and the last point are kept exactly; the spacing is the arc length
  over the intervals. A caller with a spacing in mind sizes `out` from `polylineLength`.
- **Edge cases**: no points give no indices and leave `out` unwritten; one point, or a line of no length, fills `out`
  with the first point; an `out` of one point takes the first; repeated points are passed over. A tolerance that is negative or not a number throws a `RangeError`; the `out` of a
  resampling is never its `points`. Simplifying is quadratic at worst.
- **Callers**: none.

## A ray against a mesh (`math/geometry/mesh-ray`)

```ts
export interface TriangleMesh {
  readonly vertices: ArrayLike<number>;
  readonly indices: ArrayLike<number>;
  /** The buffers may hold more */
  readonly triangleCount: number;
}
export interface MeshRayHit {
  distance: number;
  triangle: number;
  position: Vec3;
  /** Unit, by the triangle's winding */
  normal: Vec3;
}
export function MeshRayHit(): MeshRayHit;
/** The nearest hit by a pass over every triangle */
export function intersectMesh(out: MeshRayHit, ray: Ray3D, mesh: TriangleMesh): boolean;
/** The same hit through a tree of boxes over the mesh as it is when made */
export class MeshRayLookup {
  constructor(mesh: TriangleMesh);
  intersect(out: MeshRayHit, ray: Ray3D): boolean;
}
```

- **Watertight** (Woop, Benthin and Wald, JCGT 2013): the edge tests of two triangles that share an edge are exact
  negatives, so a ray on the edge hits one of them.
- **One answer**: of triangles hit at one distance the first by index wins, so the pass and the lookup agree.
- **Edge-on** to within a rounding, a triangle may be hit at any distance between its corners', where the pass and the
  lookup may differ.
- **Both sides are hit**; a caller reads the side from the normal and the direction.
- **Edge cases**: a triangle of no area, measured by its longest side, is never hit (it has no normal); a hit at the origin counts (`t` is 0)
  where the arithmetic is exact, so a ray that leaves a surface starts off it; a
  direction of no length, an empty mesh: no hit. `out` is written only on a hit.
- **Callers**: none.

## A ray on a distance grid (`math/geometry/distance-field-ray`)

```ts
export interface DistanceGrid {
  /** Samples per axis, two or more */
  readonly size: ArrayLike<number>;
  /** The position of the first sample, and the spacing per axis */
  readonly origin: ArrayLike<number>;
  readonly spacing: ArrayLike<number>;
  /** x fastest: `x + y * size[0] + z * size[0] * size[1]` */
  readonly values: ArrayLike<number>;
}
export interface DistanceFieldRayHit {
  distance: number;
  position: Vec3;
  /** Of the interpolated field, not normalized */
  gradient: Vec3;
}
export function DistanceFieldRayHit(): DistanceFieldRayHit;
export function intersectDistanceField(out: DistanceFieldRayHit, ray: Ray3D, grid: DistanceGrid): boolean;
```

- **The surface** is the zero set of the trilinear interpolation of the samples. In a cell the field along the ray is a
  cubic, whose first root is solved for, so no crossing is stepped over however thin the part crossed.
- **The march** skips `distance / √3`: samples of a distance differ by at most their spacing, so each partial derivative
  of the interpolation is at most 1 and its gradient at most √3.
- **A crossing either way**: from inside, the hit is where the ray leaves; the gradient points out of the surface, along
  the ray there.
- **Edge cases**: the grid's own faces are no surface (nothing is known beyond them); a ray that misses the grid or
  starts past it; a start where the field is 0 is a hit at 0, and one a rounding off it is on one side; fewer than two samples on an axis, a direction of no length: no
  hit. The samples are finite and no farther apart in value than in space, or the skip may pass a crossing.
- **Callers**: none. The order of the samples is `squaredDistanceTransform3D`'s.
