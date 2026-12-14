/**
 * Copyright (c) 2017-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Mat4 } from './3d/mat4.js';
import type { Vec3 } from './3d/vec3.js';
import type { Vec4 } from './3d/vec4.js';
import { Mat3 } from './3d/mat3.js';

export interface Tensor {
  data: Tensor.Data;
  space: Tensor.Space;
}

export namespace Tensor {
  export type ArrayCtor = { new (size: number): ArrayLike<number> };

  export interface Data extends Array<number> {
    '@type': 'tensor';
  }

  export interface Space {
    readonly rank: number;
    readonly dimensions: ReadonlyArray<number>;
    readonly axisOrderSlowToFast: ReadonlyArray<number>;
    create(array?: ArrayCtor): Tensor.Data;
    get(data: Tensor.Data, ...coords: number[]): number;
    set(data: Tensor.Data, ...coordsAndValue: number[]): number;
    add(data: Tensor.Data, ...coordsAndValue: number[]): number;
    dataOffset(...coords: number[]): number;
    getCoords(dataOffset: number, coords: { [i: number]: number }): number[];
  }

  interface Layout {
    dimensions: number[];
    axisOrderSlowToFast: number[];
    axisOrderFastToSlow: number[];
    accessDimensions: number[];
    // if not specified, use Float64Array
    defaultCtor: ArrayCtor;
  }

  function Layout(dimensions: number[], axisOrderSlowToFast: number[], ctor?: ArrayCtor): Layout {
    // need to reverse the axis order for better access.
    const axisOrderFastToSlow: number[] = [];
    for (let i = 0; i < axisOrderSlowToFast.length; i++)
      axisOrderFastToSlow[i] = axisOrderSlowToFast[axisOrderSlowToFast.length - i - 1];

    const accessDimensions = [1];
    for (let i = 1; i < dimensions.length; i++) accessDimensions[i] = dimensions[axisOrderFastToSlow[i - 1]];
    return {
      dimensions,
      axisOrderFastToSlow,
      axisOrderSlowToFast,
      accessDimensions,
      defaultCtor: ctor || Float64Array,
    };
  }

  export function create(space: Space, data: Data): Tensor {
    return { space, data };
  }

  export function Space(dimensions: number[], axisOrderSlowToFast: number[], ctor?: ArrayCtor): Space {
    const layout = Layout(dimensions, axisOrderSlowToFast, ctor);
    const { get, set, add, dataOffset, getCoords } = accessors(layout);
    const space: Space = {
      rank: dimensions.length,
      dimensions,
      axisOrderSlowToFast,
      create: creator(layout),
      get,
      set,
      add,
      dataOffset,
      getCoords,
    };
    spaceStrides.set(space, { strides: layoutStrides(layout), get, dataOffset });
    return space;
  }

  /** Strides of the spaces made by `Space`, keyed by the object so that a copy never has them, with their accessors */
  const spaceStrides = new WeakMap<
    Space,
    { strides: ReadonlyArray<number>; get: Space['get']; dataOffset: Space['dataOffset'] }
  >();

  /**
   * The strides of a space whose `get` and `dataOffset` are plain strided reads,
   * `dataOffset(c0, c1, …) === c0 * s[0] + c1 * s[1] + …` and `get(data, c0, c1, …) === data[dataOffset(c0, c1, …)]`,
   * for reading the data directly in hot loops; `undefined` for any other space, which must be read through its
   * accessors.
   *
   * Only a space made by `Space` has strides. They are keyed by the object, not a property, because spaces are copied
   * with their accessors overridden (`{ ...space, get }`: `createFloodfilled`, wrapped and periodic volumes), and a copied
   * property would make a direct read skip the override. A `get` or `dataOffset` replaced in place drops them too.
   */
  export function strides(space: Space): ReadonlyArray<number> | undefined {
    const entry = spaceStrides.get(space);
    return entry && entry.get === space.get && entry.dataOffset === space.dataOffset ? entry.strides : undefined;
  }

  function layoutStrides(layout: Layout): number[] {
    const { dimensions, axisOrderFastToSlow: ao } = layout;
    const strides: number[] = new Array(ao.length).fill(0);
    let stride = 1;
    for (let i = 0; i < ao.length; i++) {
      strides[ao[i]] = stride;
      stride *= dimensions[ao[i]];
    }
    return strides;
  }

  export function Data1(values: ArrayLike<number>): Data {
    return values as Data;
  }

  export function Vector(d: number, ctor?: ArrayCtor) {
    return Space([d], [0], ctor);
  }
  export function ColumnMajorMatrix(rows: number, cols: number, ctor?: ArrayCtor) {
    return Space([rows, cols], [1, 0], ctor);
  }
  export function RowMajorMatrix(rows: number, cols: number, ctor?: ArrayCtor) {
    return Space([rows, cols], [0, 1], ctor);
  }

  export function toMat4(out: Mat4, space: Space, data: Tensor.Data): Mat4 {
    if (space.rank !== 2) throw new Error('Invalid tensor rank');
    const d0 = Math.min(4, space.dimensions[0]),
      d1 = Math.min(4, space.dimensions[1]);
    for (let i = 0; i < d0; i++) {
      for (let j = 0; j < d1; j++) Mat4.setValue(out, i, j, space.get(data, i, j));
    }
    return out;
  }

  export function toMat3(out: Mat3, space: Space, data: Tensor.Data): Mat3 {
    if (space.rank !== 2) throw new Error('Invalid tensor rank');
    const d0 = Math.min(3, space.dimensions[0]),
      d1 = Math.min(3, space.dimensions[1]);
    for (let i = 0; i < d0; i++) {
      for (let j = 0; j < d1; j++) Mat3.setValue(out, i, j, space.get(data, i, j));
    }
    return out;
  }

  export function toVec3(out: Vec3, space: Space, data: Tensor.Data): Vec3 {
    if (space.rank !== 1) throw new Error('Invalid tensor rank');
    const d0 = Math.min(3, space.dimensions[0]);
    for (let i = 0; i < d0; i++) out[i] = data[i];
    return out;
  }

  export function toVec4(out: Vec4, space: Space, data: Tensor.Data): Vec4 {
    if (space.rank !== 1) throw new Error('Invalid tensor rank');
    const d0 = Math.min(4, space.dimensions[0]);
    for (let i = 0; i < d0; i++) out[i] = data[i];
    return out;
  }

  export function areEqualExact(a: Tensor.Data, b: Tensor.Data) {
    const len = a.length;
    if (len !== b.length) return false;
    for (let i = 0; i < len; i++) if (a[i] !== b[i]) return false;
    return true;
  }

  function accessors(layout: Layout): {
    get: Space['get'];
    set: Space['set'];
    add: Space['add'];
    dataOffset: Space['dataOffset'];
    getCoords: Space['getCoords'];
  } {
    const { dimensions, axisOrderFastToSlow: ao } = layout;
    switch (dimensions.length) {
      case 1:
        return {
          get: (t, d) => t[d],
          set: (t, d, x) => (t[d] = x),
          add: (t, d, x) => (t[d] += x),
          dataOffset: (d) => d,
          getCoords: (o, c) => {
            c[0] = o;
            return c as number[];
          },
        };
      case 2: {
        // column major
        if (ao[0] === 0 && ao[1] === 1) {
          const rows = dimensions[0];
          return {
            get: (t, i, j) => t[j * rows + i],
            set: (t, i, j, x) => (t[j * rows + i] = x),
            add: (t, i, j, x) => (t[j * rows + i] += x),
            dataOffset: (i, j) => j * rows + i,
            getCoords: (o, c) => {
              c[0] = o % rows;
              c[1] = Math.floor(o / rows);
              return c as number[];
            },
          };
        }
        if (ao[0] === 1 && ao[1] === 0) {
          const cols = dimensions[1];
          return {
            get: (t, i, j) => t[i * cols + j],
            set: (t, i, j, x) => (t[i * cols + j] = x),
            add: (t, i, j, x) => (t[i * cols + j] += x),
            dataOffset: (i, j) => i * cols + j,
            getCoords: (o, c) => {
              c[0] = Math.floor(o / cols);
              c[1] = o % cols;
              return c as number[];
            },
          };
        }
        throw new Error('bad axis order');
      }
      case 3: {
        if (ao[0] === 0 && ao[1] === 1 && ao[2] === 2) {
          // 012 ijk
          const u = dimensions[0],
            v = dimensions[1],
            uv = u * v;
          return {
            get: (t, i, j, k) => t[i + j * u + k * uv],
            set: (t, i, j, k, x) => (t[i + j * u + k * uv] = x),
            add: (t, i, j, k, x) => (t[i + j * u + k * uv] += x),
            dataOffset: (i, j, k) => i + j * u + k * uv,
            getCoords: (o, c) => {
              const p = Math.floor(o / u);
              c[0] = o % u;
              c[1] = p % v;
              c[2] = Math.floor(p / v);
              return c as number[];
            },
          };
        }
        if (ao[0] === 0 && ao[1] === 2 && ao[2] === 1) {
          // 021 ikj
          const u = dimensions[0],
            v = dimensions[2],
            uv = u * v;
          return {
            get: (t, i, j, k) => t[i + k * u + j * uv],
            set: (t, i, j, k, x) => (t[i + k * u + j * uv] = x),
            add: (t, i, j, k, x) => (t[i + k * u + j * uv] += x),
            dataOffset: (i, j, k) => i + k * u + j * uv,
            getCoords: (o, c) => {
              const p = Math.floor(o / u);
              c[0] = o % u;
              c[1] = Math.floor(p / v);
              c[2] = p % v;
              return c as number[];
            },
          };
        }
        if (ao[0] === 1 && ao[1] === 0 && ao[2] === 2) {
          // 102 jik
          const u = dimensions[1],
            v = dimensions[0],
            uv = u * v;
          return {
            get: (t, i, j, k) => t[j + i * u + k * uv],
            set: (t, i, j, k, x) => (t[j + i * u + k * uv] = x),
            add: (t, i, j, k, x) => (t[j + i * u + k * uv] += x),
            dataOffset: (i, j, k) => j + i * u + k * uv,
            getCoords: (o, c) => {
              const p = Math.floor(o / u);
              c[0] = p % v;
              c[1] = o % u;
              c[2] = Math.floor(p / v);
              return c as number[];
            },
          };
        }
        if (ao[0] === 1 && ao[1] === 2 && ao[2] === 0) {
          // 120 jki
          const u = dimensions[1],
            v = dimensions[2],
            uv = u * v;
          return {
            get: (t, i, j, k) => t[j + k * u + i * uv],
            set: (t, i, j, k, x) => (t[j + k * u + i * uv] = x),
            add: (t, i, j, k, x) => (t[j + k * u + i * uv] += x),
            dataOffset: (i, j, k) => j + k * u + i * uv,
            getCoords: (o, c) => {
              const p = Math.floor(o / u);
              c[0] = Math.floor(p / v);
              c[1] = o % u;
              c[2] = p % v;
              return c as number[];
            },
          };
        }
        if (ao[0] === 2 && ao[1] === 0 && ao[2] === 1) {
          // 201 kij
          const u = dimensions[2],
            v = dimensions[0],
            uv = u * v;
          return {
            get: (t, i, j, k) => t[k + i * u + j * uv],
            set: (t, i, j, k, x) => (t[k + i * u + j * uv] = x),
            add: (t, i, j, k, x) => (t[k + i * u + j * uv] += x),
            dataOffset: (i, j, k) => k + i * u + j * uv,
            getCoords: (o, c) => {
              const p = Math.floor(o / u);
              c[0] = p % v;
              c[1] = Math.floor(p / v);
              c[2] = o % u;
              return c as number[];
            },
          };
        }
        if (ao[0] === 2 && ao[1] === 1 && ao[2] === 0) {
          // 210 kji
          const u = dimensions[2],
            v = dimensions[1],
            uv = u * v;
          return {
            get: (t, i, j, k) => t[k + j * u + i * uv],
            set: (t, i, j, k, x) => (t[k + j * u + i * uv] = x),
            add: (t, i, j, k, x) => (t[k + j * u + i * uv] += x),
            dataOffset: (i, j, k) => k + j * u + i * uv,
            getCoords: (o, c) => {
              const p = Math.floor(o / u);
              c[0] = Math.floor(p / v);
              c[1] = p % v;
              c[2] = o % u;
              return c as number[];
            },
          };
        }
        throw new Error('bad axis order');
      }
      default:
        return {
          get: (t, ...c) => t[dataOffset(layout, c)],
          set: (t, ...c) => (t[dataOffset(layout, c)] = c[c.length - 1]),
          add: (t, ...c) => (t[dataOffset(layout, c)] += c[c.length - 1]),
          dataOffset: (...c) => dataOffset(layout, c),
          getCoords: (o, c) => getCoords(layout, o, c as number[]),
        };
    }
  }

  function creator(layout: Layout): Space['create'] {
    const { dimensions: ds } = layout;
    let size = 1;
    for (let i = 0, _i = ds.length; i < _i; i++) size *= ds[i];
    return (ctor) => new (ctor || layout.defaultCtor)(size) as Tensor.Data;
  }

  function dataOffset(layout: Layout, coord: number[]) {
    const { accessDimensions: acc, axisOrderFastToSlow: ao } = layout;
    const d = acc.length - 1;
    let o = acc[d] * coord[ao[d]];
    for (let i = d - 1; i >= 0; i--) {
      o = (o + coord[ao[i]]) * acc[i];
    }
    return o;
  }

  function getCoords(layout: Layout, o: number, coords: number[]) {
    const { dimensions: dim, axisOrderFastToSlow: ao } = layout;
    const d = dim.length;

    let c = o;
    for (let i = 0; i < d; i++) {
      const d = dim[ao[i]];
      coords[ao[i]] = c % d;
      c = Math.floor(c / d);
    }

    return coords;
  }

  // Convers "slow to fast" axis order to "fast to slow" and vice versa.
  export function invertAxisOrder(v: number[]) {
    const ret: number[] = [];
    for (let i = 0; i < v.length; i++) {
      ret[i] = v[v.length - i - 1];
    }
    return ret;
  }

  function reorder(xs: number[], indices: number[]) {
    const ret: number[] = [];
    for (let i = 0; i < xs.length; i++) ret[i] = xs[indices[i]];
    return ret;
  }

  export function convertToCanonicalAxisIndicesFastToSlow(order: number[]) {
    const indices = new Int32Array(order.length) as any as number[];
    for (let i = 0; i < order.length; i++) indices[order[i]] = i;
    return (xs: number[]) => reorder(xs, indices);
  }

  export function convertToCanonicalAxisIndicesSlowToFast(order: number[]) {
    const indices = new Int32Array(order.length) as any as number[];
    for (let i = 0; i < order.length; i++) indices[order[order.length - i - 1]] = i;
    return (xs: number[]) => reorder(xs, indices);
  }

  function floodfill1(tensor: Tensor, threshold: number): Uint8Array {
    const [xn] = tensor.space.dimensions;
    const { data } = tensor;
    const visited = new Uint8Array(data.length);

    // Scan from left boundary
    let leftEnd = -1;
    if (data[0] < threshold) {
      for (let x = 0; x < xn && data[x] < threshold; x++) {
        visited[x] = 1;
        leftEnd = x;
      }
    }

    // Scan from right boundary, stop where left scan ended
    if (data[xn - 1] < threshold) {
      for (let x = xn - 1; x > leftEnd && data[x] < threshold; x--) {
        visited[x] = 1;
      }
    }

    return visited;
  }

  function floodfill2(tensor: Tensor, threshold: number): Uint8Array {
    const [xn, yn] = tensor.space.dimensions;
    const { dataOffset: o, getCoords } = tensor.space;
    const { data } = tensor;
    const visited = new Uint8Array(data.length);
    const stack: number[] = [];
    const coords = [0, 0] as number[];

    const xn1 = xn - 1;
    const yn1 = yn - 1;
    const isBoundary = (x: number, y: number) => x === 0 || y === 0 || x === xn1 || y === yn1;

    // Start flood fill from boundary pixels below threshold
    for (let y = 0; y < yn; y++) {
      for (let x = 0; x < xn; x++) {
        const offset = o(x, y);
        if (!visited[offset] && data[offset] < threshold && isBoundary(x, y)) {
          stack.push(offset);
          while (stack.length > 0) {
            const voffset = stack.pop()!;
            if (visited[voffset]) continue;

            visited[voffset] = 1;
            getCoords(voffset, coords);
            const [vx, vy] = coords;

            // Check 4-connected neighbors
            if (vx > 0) {
              const noffset = o(vx - 1, vy);
              if (!visited[noffset] && data[noffset] < threshold) {
                stack.push(noffset);
              }
            }
            if (vx < xn1) {
              const noffset = o(vx + 1, vy);
              if (!visited[noffset] && data[noffset] < threshold) {
                stack.push(noffset);
              }
            }
            if (vy > 0) {
              const noffset = o(vx, vy - 1);
              if (!visited[noffset] && data[noffset] < threshold) {
                stack.push(noffset);
              }
            }
            if (vy < yn1) {
              const noffset = o(vx, vy + 1);
              if (!visited[noffset] && data[noffset] < threshold) {
                stack.push(noffset);
              }
            }
          }
        }
      }
    }

    return visited;
  }

  /**
   * `floodfill3` for a space with strides: seeded from the six faces only, offsets by strides and coordinates carried
   * on a typed stack, so no `dataOffset`/`getCoords` call per voxel and neighbour (perf-audit-2 02/12/F1). A voxel is
   * marked when pushed, so each is pushed once. The same voxels are visited.
   */
  function floodfill3Strided(tensor: Tensor, threshold: number, strides: ReadonlyArray<number>): Uint8Array {
    const [xn, yn, zn] = tensor.space.dimensions as Vec3;
    const [sx, sy, sz] = strides;
    const xn1 = xn - 1,
      yn1 = yn - 1,
      zn1 = zn - 1;
    const { data } = tensor;
    const visited = new Uint8Array(data.length);
    // offset and x, y, z of each voxel to visit, grown by doubling
    let stack = new Int32Array(4 * 1024);
    let top = 0;

    const fill = (x0: number, y0: number, z0: number) => {
      const o0 = x0 * sx + y0 * sy + z0 * sz;
      if (visited[o0] || !(data[o0] < threshold)) return;
      visited[o0] = 1;
      stack[0] = o0;
      stack[1] = x0;
      stack[2] = y0;
      stack[3] = z0;
      top = 4;
      while (top > 0) {
        top -= 4;
        const o = stack[top],
          x = stack[top + 1],
          y = stack[top + 2],
          z = stack[top + 3];
        if (top + 24 > stack.length) {
          const grown = new Int32Array(stack.length * 2);
          grown.set(stack);
          stack = grown;
        }
        let n: number;
        if (x > 0 && !visited[(n = o - sx)] && data[n] < threshold) {
          visited[n] = 1;
          stack[top++] = n;
          stack[top++] = x - 1;
          stack[top++] = y;
          stack[top++] = z;
        }
        if (x < xn1 && !visited[(n = o + sx)] && data[n] < threshold) {
          visited[n] = 1;
          stack[top++] = n;
          stack[top++] = x + 1;
          stack[top++] = y;
          stack[top++] = z;
        }
        if (y > 0 && !visited[(n = o - sy)] && data[n] < threshold) {
          visited[n] = 1;
          stack[top++] = n;
          stack[top++] = x;
          stack[top++] = y - 1;
          stack[top++] = z;
        }
        if (y < yn1 && !visited[(n = o + sy)] && data[n] < threshold) {
          visited[n] = 1;
          stack[top++] = n;
          stack[top++] = x;
          stack[top++] = y + 1;
          stack[top++] = z;
        }
        if (z > 0 && !visited[(n = o - sz)] && data[n] < threshold) {
          visited[n] = 1;
          stack[top++] = n;
          stack[top++] = x;
          stack[top++] = y;
          stack[top++] = z - 1;
        }
        if (z < zn1 && !visited[(n = o + sz)] && data[n] < threshold) {
          visited[n] = 1;
          stack[top++] = n;
          stack[top++] = x;
          stack[top++] = y;
          stack[top++] = z + 1;
        }
      }
    };

    // the boundary voxels: the two z faces whole, then the y and x faces of the slices between
    for (let z = 0; z < zn; z++) {
      const zFace = z === 0 || z === zn1;
      for (let y = 0; y < yn; y++) {
        if (zFace || y === 0 || y === yn1) {
          for (let x = 0; x < xn; x++) fill(x, y, z);
        } else {
          fill(0, y, z);
          fill(xn1, y, z);
        }
      }
    }

    return visited;
  }

  function floodfill3(tensor: Tensor, threshold: number): Uint8Array {
    const strides = Tensor.strides(tensor.space);
    if (strides) return floodfill3Strided(tensor, threshold, strides);

    const [xn, yn, zn] = tensor.space.dimensions as Vec3;
    const { dataOffset: o, getCoords } = tensor.space;

    const stack: number[] = [];
    const coords = [0, 0, 0] as number[]; // reused coordinates array

    const xn1 = xn - 1;
    const yn1 = yn - 1;
    const zn1 = zn - 1;
    const isBoundary = (x: number, y: number, z: number) =>
      x === 0 || y === 0 || z === 0 || x === xn1 || y === yn1 || z === zn1;

    const { data } = tensor;
    const visited = new Uint8Array(data.length);

    // Start flood fill from boundary voxels below threshold
    for (let z = 0; z < zn; z++) {
      for (let y = 0; y < yn; y++) {
        for (let x = 0; x < xn; x++) {
          const offset = o(x, y, z);
          if (data[offset] < threshold && isBoundary(x, y, z) && !visited[offset]) {
            stack.push(offset);
            while (stack.length > 0) {
              const voffset = stack.pop()!;
              if (visited[voffset]) continue;

              visited[voffset] = 1;
              getCoords(voffset, coords);
              const [vx, vy, vz] = coords;

              // check neighbors
              if (vx > 0) {
                const noffset = o(vx - 1, vy, vz);
                if (!visited[noffset] && data[noffset] < threshold) {
                  stack.push(noffset);
                }
              }
              if (vx < xn1) {
                const noffset = o(vx + 1, vy, vz);
                if (!visited[noffset] && data[noffset] < threshold) {
                  stack.push(noffset);
                }
              }
              if (vy > 0) {
                const noffset = o(vx, vy - 1, vz);
                if (!visited[noffset] && data[noffset] < threshold) {
                  stack.push(noffset);
                }
              }
              if (vy < yn1) {
                const noffset = o(vx, vy + 1, vz);
                if (!visited[noffset] && data[noffset] < threshold) {
                  stack.push(noffset);
                }
              }
              if (vz > 0) {
                const noffset = o(vx, vy, vz - 1);
                if (!visited[noffset] && data[noffset] < threshold) {
                  stack.push(noffset);
                }
              }
              if (vz < zn1) {
                const noffset = o(vx, vy, vz + 1);
                if (!visited[noffset] && data[noffset] < threshold) {
                  stack.push(noffset);
                }
              }
            }
          }
        }
      }
    }

    return visited;
  }

  /**
   * Floodfill from boundary voxels below the given threshold.
   * Only for rank-1, rank-2, and rank-3 tensors.
   */
  export function floodfill(tensor: Tensor, threshold: number): Uint8Array {
    switch (tensor.space.dimensions.length) {
      case 1:
        return floodfill1(tensor, threshold);
      case 2:
        return floodfill2(tensor, threshold);
      case 3:
        return floodfill3(tensor, threshold);
      default:
        throw new Error('Floodfill only implemented for rank-1, rank-2 and rank-3 tensors.');
    }
  }

  function floodfilledGet(
    mode: 'inside' | 'outside',
    threshold: number,
    visited: Uint8Array,
    tensor: Tensor,
  ): Space['get'] {
    const { dataOffset: o } = tensor.space;
    const fillValue = threshold * 2;

    switch (tensor.space.dimensions.length) {
      case 1:
        return mode === 'outside'
          ? (data, i) => {
              const v = data[i];
              return v < threshold && visited[i] ? fillValue : v;
            }
          : (data, i) => {
              const v = data[i];
              return v < threshold && !visited[i] ? fillValue : v;
            };
      case 2:
        return mode === 'outside'
          ? (data, i, j) => {
              const e = o(i, j);
              const v = data[e];
              return v < threshold && visited[e] ? fillValue : v;
            }
          : (data, i, j) => {
              const e = o(i, j);
              const v = data[e];
              return v < threshold && !visited[e] ? fillValue : v;
            };
      case 3:
        return mode === 'outside'
          ? (data, i, j, k) => {
              const e = o(i, j, k);
              const v = data[e];
              return v < threshold && visited[e] ? fillValue : v;
            }
          : (data, i, j, k) => {
              const e = o(i, j, k);
              const v = data[e];
              return v < threshold && !visited[e] ? fillValue : v;
            };
      default:
        throw new Error('Floodfill only implemented for rank-1, rank-2 and rank-3 tensors.');
    }
  }

  /**
   * Floodfill from boundary voxels below the given threshold.
   * Only for rank-1, rank-2, and rank-3 tensors.
   */
  export function createFloodfilled(tensor: Tensor, threshold: number, mode: 'inside' | 'outside'): Tensor {
    const visited = floodfill(tensor, threshold);

    // a new object, so it has no `strides`: readers go through the filled `get`
    const newSpace: Tensor.Space = {
      ...tensor.space,
      get: floodfilledGet(mode, threshold, visited, tensor),
    };

    return Tensor.create(newSpace, tensor.data);
  }

  /**
   * A rank-3 tensor one cell longer along each axis, its last cells the first ones again: the same data through other
   * accessors (no `strides`)
   */
  export function createWrapped(tensor: Tensor): Tensor {
    const { space, data } = tensor;
    const { get, set, add, dataOffset } = space;
    const [xn, yn, zn] = space.dimensions;
    const wrapped: Space = {
      ...space,
      dimensions: [xn + 1, yn + 1, zn + 1],
      get: (data, x, y, z) => get(data, x % xn, y % yn, z % zn),
      set: (data, x, y, z, d) => set(data, x % xn, y % yn, z % zn, d),
      add: (data, x, y, z, d) => add(data, x % xn, y % yn, z % zn, d),
      dataOffset: (x, y, z) => dataOffset(x % xn, y % yn, z % zn),
    };
    return { space: wrapped, data };
  }
}
