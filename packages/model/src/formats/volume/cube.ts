/**
 * Copyright (c) 2020-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Andrej Lisal <211375156+andrejlisal@users.noreply.github.com>
 */

import type { CubeFile } from '@molstar/io/reader/cube/parser';
import { Mat4, Tensor } from '@molstar/core/math/linear-algebra';
import type { Volume } from '@molstar/model/model/volume';
import { Task } from '@molstar/core/task';
import { arrayStats } from '@molstar/core/util/array';
import type { ModelFormat } from '../format.js';
import { CustomProperties } from '@molstar/model/model/custom-property';

export function volumeFromCube(
  source: CubeFile,
  params?: { dataIndex?: number; label?: string; entryId?: string },
): Task<Volume> {
  return Task.create<Volume>('Create Volume', async () => {
    const { header, values: sourceValues } = source;
    const space = Tensor.Space(header.dim, [0, 1, 2], Float64Array);

    let values: Float64Array;
    if (header.dataSetIds.length === 0) {
      values = sourceValues;
    } else {
      // the values of a grid point are next to each other, one per data set: get those at `dataIndex`
      const [h, k, l] = header.dim;
      const nth = header.dataSetIds.length;

      let o = 0,
        s = params?.dataIndex || 0;

      values = new Float64Array(h * k * l);
      for (let u = 0; u < h; u++) {
        for (let v = 0; v < k; v++) {
          for (let w = 0; w < l; w++) {
            values[o++] = sourceValues[s];
            s += nth;
          }
        }
      }
    }

    const data = Tensor.create(space, Tensor.Data1(values));
    const stats = arrayStats(values);

    const matrix = Mat4.fromTranslation(Mat4(), header.origin);
    const basis = Mat4.fromBasis(Mat4(), header.basisX, header.basisY, header.basisZ);
    Mat4.mul(matrix, matrix, basis);

    return {
      label: params?.label,
      entryId: params?.entryId,
      grid: {
        transform: { kind: 'matrix', matrix },
        cells: data,
        stats: { min: stats.min, max: stats.max, mean: stats.mean, sigma: stats.rms },
      },
      instances: [{ transform: Mat4.identity() }],
      sourceData: CubeFormat.create(source),
      customProperties: new CustomProperties(),
      _propertyData: Object.create(null),
      _localPropertyData: Object.create(null),
    };
  });
}

//

export { CubeFormat };

type CubeFormat = ModelFormat<CubeFile>;

namespace CubeFormat {
  export function is(x?: ModelFormat): x is CubeFormat {
    return x?.kind === 'cube';
  }

  export function create(cube: CubeFile): CubeFormat {
    return { kind: 'cube', name: cube.name, data: cube };
  }
}
