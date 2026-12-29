/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import type { ValueCell } from '@molstar/core/util';
import { ColorNames } from '@molstar/core/util/color/names';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { BaseGeometry } from '../base.js';
import { LocationIterator } from '../../util/location-iterator.js';
import { NullLocation } from '@molstar/model/model/location';
import type { GeometryUtils } from '../geometry.js';
import { Mesh } from '../mesh/mesh.js';
import { TextureMesh } from '../texture-mesh/texture-mesh.js';
import { Spheres } from '../spheres/spheres.js';
import { SpheresBuilder } from '../spheres/spheres-builder.js';
import { Cylinders } from '../cylinders/cylinders.js';
import { CylindersBuilder } from '../cylinders/cylinders-builder.js';
import { Lines } from '../lines/lines.js';
import { LinesBuilder } from '../lines/lines-builder.js';
import { Points } from '../points/points.js';
import { PointsBuilder } from '../points/points-builder.js';
import { isNullTexture, type Texture } from '@molstar/graphics/gl/texture';
import { getMergeSegmentKeys, type MergeableValues, type MergedType } from '@molstar/graphics/gl/renderable/merged';

type Cells = { [k: string]: ValueCell<unknown> };

/** The kinds whose values split into member and template values (`GeometryUtils.createMemberValues`) */
const Kinds: [MergedType, GeometryUtils<any, any>, () => any][] = [
  ['mesh', Mesh.Utils, () => Mesh.createEmpty()],
  ['texture-mesh', TextureMesh.Utils, () => TextureMesh.createEmpty()],
  ['spheres', Spheres.Utils, () => one(SpheresBuilder.create(1, 1), (b) => b.add(1, 2, 3, 0)).getSpheres()],
  [
    'cylinders',
    Cylinders.Utils,
    () => one(CylindersBuilder.create(1, 1), (b) => b.add(0, 0, 0, 1, 2, 3, 1, true, true, 0, 0)).getCylinders(),
  ],
  ['lines', Lines.Utils, () => one(LinesBuilder.create(1, 1), (b) => b.add(0, 0, 0, 1, 2, 3, 0)).getLines()],
  ['points', Points.Utils, () => one(PointsBuilder.create(1, 1), (b) => b.add(1, 2, 3, 0)).getPoints()],
];

/** `builder` with one item added: the cells by the items' sizes (padding, bounds, levels) read only where there are */
function one<B>(builder: B, add: (b: B) => void) {
  add(builder);
  return builder;
}

/** Every prop of `params` changed (numbers, booleans, selects, colors, vectors; groups by their params) */
function perturb(params: PD.Params, values: any, skipped: string[], path = ''): any {
  const out: any = { ...values };
  for (const [k, p] of Object.entries(params)) {
    const v = values[k];
    const name = `${path}${k}`;
    switch (p.type) {
      case 'number':
      case 'converted':
        if (typeof v === 'number') out[k] = v + 0.5;
        else skipped.push(name);
        break;
      case 'boolean':
        out[k] = !v;
        break;
      case 'select': {
        const other = (p as PD.Select<any>).options.find(([o]) => o !== v);
        if (other) out[k] = other[0];
        else skipped.push(name);
        break;
      }
      case 'color':
        out[k] = (v as number) ^ 0xffffff;
        break;
      case 'vec3':
        out[k] = Array.from(v as number[], (x) => x + 1);
        break;
      case 'group':
        out[k] = perturb((p as PD.Group<any>).params, v, skipped, `${name}.`);
        break;
      default:
        skipped.push(name);
    }
  }
  return out;
}

function same(a: unknown, b: unknown): boolean {
  if (a === b) return true;
  // a geometry's placeholders (a texture mesh's before its textures are made): alike, not by content
  if (isNullTexture(a as Texture) && isNullTexture(b as Texture)) return true;
  if (ArrayBuffer.isView(a) && ArrayBuffer.isView(b)) {
    const x = a as unknown as ArrayLike<number>,
      y = b as unknown as ArrayLike<number>;
    if (x.length !== y.length) return false;
    for (let i = 0; i < x.length; ++i) if (x[i] !== y[i] && !(Number.isNaN(x[i]) && Number.isNaN(y[i]))) return false;
    return true;
  }
  if (a && b && typeof a === 'object' && typeof b === 'object') {
    const ka = Object.keys(a),
      kb = Object.keys(b);
    if (ka.length !== kb.length) return false;
    return ka.every((k) => same((a as any)[k], (b as any)[k]));
  }
  return false;
}

describe('member and template values', () => {
  for (const [type, utils, create] of Kinds) {
    // a geometry each: the props it holds cells of written apart (a sphere's size factor and levels)
    const make = (props: any) => {
      const s = BaseGeometry.createSimple(ColorNames.orange, 1);
      // two groups: the markers sized by the instance granularity (one group's alike either way)
      const it = LocationIterator(2, 1, 1, () => NullLocation);
      const geometry = create();
      return {
        whole: utils.createValues(geometry, s.transform, it, s.theme, props) as unknown as Cells,
        member: utils.createMemberValues!(geometry, s.transform, it, s.theme, props) as Cells,
        template: utils.createTemplateValues!(props) as Cells,
      };
    };
    const defaults = PD.getDefaultValues(utils.Params);

    it(`${type}: the whole values, member and template apart, the record's cells all the member's`, () => {
      const { whole, member, template } = make(defaults);
      const memberKeys = Object.keys(member),
        templateKeys = Object.keys(template);
      expect(memberKeys.filter((k) => k in template)).toEqual([]);
      expect([...memberKeys, ...templateKeys].sort()).toEqual(Object.keys(whole).sort());
      for (const k of Object.keys(whole)) {
        expect(same(whole[k].ref.value, (member[k] ?? template[k]).ref.value), k).toBe(true);
      }
      const recordKeys = getMergeSegmentKeys(type, whole as unknown as MergeableValues);
      expect(recordKeys.filter((k) => !(k in member))).toEqual([]);
    });

    it(`${type}: every prop changed changes the member cells tagged only (MemberPropKeys)`, () => {
      const skipped: string[] = [];
      const changed = perturb(utils.Params, defaults, skipped);
      // what is no param: a ball & stick's owner sets it (`Cylinders.LodSticksProps`)
      if (type === 'cylinders') Object.assign(changed, { lodPixelSize: 3, lodSticksUntil: 1, stickMinPixels: 1 });
      const a = make(defaults).member,
        b = make(changed).member,
        again = make(defaults).member;
      // those that differ by the geometry alone (a texture mesh's `meta`) not by the props
      const differ = Object.keys(a).filter(
        (k) => !same(a[k].ref.value, b[k].ref.value) && same(a[k].ref.value, again[k].ref.value),
      );
      expect(differ.filter((k) => !utils.MemberPropKeys!.includes(k))).toEqual([]);
      // the tags read props indeed (none stale)
      expect(utils.MemberPropKeys!.filter((k) => !differ.includes(k))).toEqual([]);
      // the props not changed here, by their kind: a member cell reading them is missed
      expect(skipped).toMatchSnapshot();
    });
  }
});
