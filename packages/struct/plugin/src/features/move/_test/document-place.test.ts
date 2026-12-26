/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import { Zip } from '@molstar/core/util/zip/zip';
import type { Structure } from '@molstar/model/model/structure';
import { Grid, type Volume } from '@molstar/model/model/volume';
import { afterEach, describe, expect, it } from 'vitest';
import { Bcif, Crn, cuedPlugin, mvsj, structureNode } from '../../../_test/cued-assets.js';
import { decoratedParent } from '../../../engine/decorators.js';
import type { StructPluginInternals } from '../../../plugin.js';
import type { MovePlacement } from '../index.js';

// A model a MolViewSpec document placed (plugin › Tools › Move, Placement): the document's transforms are where it was
// loaded, a move or a superposition goes on from there and leaves them.

const Unturned = [1, 0, 0, 0, 1, 0, 0, 0, 1];
const QuarterZ = [0, 1, 0, -1, 0, 0, 0, 0, 1];
const by = (x: number, y = 0, z = 0) => ({
  kind: 'transform',
  params: { rotation: Unturned, translation: [x, y, z] },
});
const turned = (params: object = {}) => ({ kind: 'transform', params: { rotation: QuarterZ, ...params } });
const placed = (url: string, ...transforms: object[]) => {
  const node = structureNode(url);
  (node.children[0].children[0].children as object[]).unshift(...transforms);
  return node;
};

let p: StructPluginInternals;
afterEach(() => p.dispose());

const say = async (json: string, app = true) => {
  const r = await p.api.data.loadMvs({ data: json, ...(app ? { document: 'main', readAs: 'host' } : {}) } as never);
  if (!r.ok) throw new Error(r.message);
  await p.settle();
};
const shows = async (json: string, app?: boolean) => {
  ({ p } = await cuedPlugin({ file: ['files.test'] }));
  await say(json, app);
};
const run = async (id: string, args: object = {}) => {
  const r = await p.commands.run(id, args);
  if (!r.ok) throw new Error(r.message);
  await p.settle();
  return r;
};
const undo = () => run('history.undo');
const roots = (kind = 'structure') => p.models.scene.roots.value.filter((n) => n.kind === kind).map((n) => n.id);
const dataOf = <T>(ref: string) => p.host.engine.state.data.cells.get(ref)!.obj!.data as T;
/** Where it is drawn, and as in its file. */
const drawn = (ref: string) => dataOf<Structure>(decoratedParent(p.host.engine, ref)).boundary.sphere.center;
const inFile = (ref: string) => dataOf<Structure>(ref).boundary.sphere.center;
const movedBy = (ref: string) => Array.from(Vec3.sub(Vec3(), drawn(ref), inFile(ref)));
const poseOf = async (ref: string) => (await run('move.pose', { ref })).value as MovePlacement;
const near = (a: ArrayLike<number>, b: ArrayLike<number>, digits = 4) => {
  expect(a.length).toBe(b.length);
  for (let i = 0; i < a.length; i++) expect(a[i]).toBeCloseTo(b[i], digits);
};
const offset = (x: number, y = 0, z = 0) => Array.from(Mat4.fromTranslation(Mat4(), Vec3.create(x, y, z)));

describe('move, on what a document placed', () => {
  it.each([
    ['an app’s document', true],
    ['a file', false],
  ])('%s: its pose is where it is; set, nudge, reset and undo', async (_, app) => {
    await shows(mvsj(placed(Crn, by(40))), app);
    const [ref] = roots();
    near((await poseOf(ref)).matrix, offset(40));

    await run('move.set', { ref, matrix: offset(0, 30) });
    near(movedBy(ref), [0, 30, 0]);
    near((await poseOf(ref)).matrix, offset(0, 30));
    await run('move.nudge', { ref, by: [5, 0, 0] });
    near(movedBy(ref), [5, 30, 0]);
    await run('move.reset', { ref });
    near(movedBy(ref), [40, 0, 0]);
    expect((await run('move.reset', { ref })).message).toMatch('is where it was loaded');

    await undo();
    near(movedBy(ref), [5, 30, 0]);
    await undo();
    await undo();
    near(movedBy(ref), [40, 0, 0]);
    // the kind's own commands: from the file's coordinates, and back to the document's place
    await run('structure.transform', { structure: ref, matrix: Mat4.identity() });
    near(movedBy(ref), [0, 0, 0]);
    await run('structure.reset-transform', { structure: ref });
    near(movedBy(ref), [40, 0, 0]);
  });

  it('a turn about the centroid, and one of several transforms, are read and kept', async () => {
    await shows(mvsj(placed(Crn, turned({ rotation_center: 'centroid' }))));
    let [ref] = roots();
    const pose = await poseOf(ref);
    expect(pose.rotation.angle).toBeCloseTo(90, 4);
    near(pose.position, inFile(ref));
    await run('move.nudge', { ref, by: [0, 0, 7] });
    near(movedBy(ref), [0, 0, 7], 3);
    expect((await poseOf(ref)).rotation.angle).toBeCloseTo(90, 4);
    await run('move.reset', { ref });
    near((await poseOf(ref)).matrix, pose.matrix);

    await say(mvsj(placed(Crn, turned(), by(100))));
    [ref] = roots();
    const [x, y, z] = inFile(ref);
    near((await poseOf(ref)).position, [100 - y, x, z]);
    await run('move.set', { ref, position: [0, 0, 0] });
    near((await poseOf(ref)).position, [0, 0, 0]);
    near(drawn(ref), [0, 0, 0], 2);
  });

  it('said again, a move stays; said elsewhere, it goes on from there; reset is the place said last', async () => {
    await shows(mvsj(placed(Crn, by(40))));
    const [ref] = roots();
    await run('move.nudge', { ref, by: [0, 30, 0] });
    await say(mvsj(placed(Crn, by(40))));
    near(movedBy(ref), [40, 30, 0]);
    await say(mvsj(placed(Crn, by(50))));
    near(movedBy(ref), [50, 30, 0]);
    // a transform more, and none: the move is not lost with the cell it was after
    await say(mvsj(placed(Crn, by(50), by(1))));
    near(movedBy(ref), [51, 30, 0]);
    await say(mvsj(placed(Crn)));
    near(movedBy(ref), [0, 30, 0]);
    await say(mvsj(placed(Crn, turned({ rotation_center: 'centroid' }), by(60))));
    await run('move.nudge', { ref, by: [0, 0, 1] });
    await run('move.reset', { ref });
    near(movedBy(ref), [60, 0, 0], 3);
  });

  it('a component', async () => {
    const node = structureNode(Crn);
    (node.children[0].children[0].children[0].children as object[]).unshift(by(12));
    await shows(mvsj(node));
    const [structure] = roots();
    const ref = p.models.scene.children(structure).value.find((n) => n.kind === 'component')!.id;
    near((await poseOf(ref)).matrix, offset(12));
    await run('move.nudge', { ref, by: [0, 3, 0] });
    near(movedBy(ref), [12, 3, 0]);
    await run('move.reset', { ref });
    near(movedBy(ref), [12, 0, 0]);
    await undo();
    near(movedBy(ref), [12, 3, 0]);
  });

  it('a volume', async () => {
    const volume = (...transforms: object[]) =>
      mvsj({
        kind: 'download',
        params: { url: 'https://files.test/volume-blob.ccp4' },
        children: [
          {
            kind: 'parse',
            params: { format: 'map' },
            children: [
              {
                kind: 'volume',
                params: {},
                children: [
                  ...transforms,
                  { kind: 'volume_representation', params: { type: 'isosurface', relative_isovalue: 1 } },
                ],
              },
            ],
          },
        ],
      });
    await shows(volume(turned({ rotation_center: 'centroid' }), by(20)));
    const [ref] = roots('volume');
    const center = (r: string) => Grid.getBoundingSphere(dataOf<Volume>(r).grid).center;
    const moved = () => Array.from(Vec3.sub(Vec3(), center(decoratedParent(p.host.engine, ref)), center(ref)));
    const pose = await poseOf(ref);
    expect(pose.rotation.angle).toBeCloseTo(90, 4);
    near(moved(), [20, 0, 0]);
    await run('move.nudge', { ref, by: [0, 3, 0] });
    near(moved(), [20, 3, 0]);
    await run('move.reset', { ref });
    near(moved(), [20, 0, 0]);
    near((await poseOf(ref)).matrix, pose.matrix);
    await undo();
    near(moved(), [20, 3, 0]);
  });

  it('a shape: its document’s transform is in it, so a move starts from there', async () => {
    const ply = `ply
format ascii 1.0
element vertex 3
property float x
property float y
property float z
element face 1
property list uchar int vertex_indices
end_header
0 0 0
3 0 0
0 3 0
3 0 1 2
`;
    const index = mvsj({
      kind: 'download',
      params: { url: 'a.ply' },
      children: [
        { kind: 'parse', params: { format: 'ply' }, children: [{ kind: 'shape', params: {}, children: [by(20)] }] },
      ],
    });
    const bytes = (text: string) => new TextEncoder().encode(text) as Uint8Array<ArrayBuffer>;
    const zip = await Zip({ 'index.mvsj': bytes(index), 'a.ply': bytes(ply) } as never).run();
    ({ p } = await cuedPlugin());
    const r = await p.api.data.loadMvs({ data: new Uint8Array(zip) } as never);
    expect(r.ok, r.message).toBe(true);
    await p.settle();
    const [ref] = roots('shape');
    const { position } = await poseOf(ref);
    expect(position[0]).toBeGreaterThan(20);
    await run('move.nudge', { ref, by: [0, 3, 0] });
    await run('move.reset', { ref });
    near((await poseOf(ref)).position, position);
  });
});

describe('superposition, on what a document placed', () => {
  const Copy = 'https://files.test/1cbs_updated.cif';
  it('onto a copy it moved, and that copy onto the other; remove and undo put it where the document did', async () => {
    await shows(mvsj(placed(Bcif), placed(Copy, by(40))));
    const [a, b] = roots();
    expect((await run('superposition.by-chains', { reference: a })).message).toMatch(/^Superposed/);
    near((await poseOf(b)).matrix, offset(0), 2);
    expect((await run('superposition.list')).value).toMatchObject([{ structure: b, reference: a }]);
    expect((await run('superposition.by-chains', { reference: a })).message).toMatch(/^Already superposed/);
    await run('superposition.remove');
    near(movedBy(b), [40, 0, 0]);
    expect((await run('superposition.list')).value).toEqual([]);
    await undo();
    near((await poseOf(b)).matrix, offset(0), 2);
    await undo();
    near(movedBy(b), [40, 0, 0]);

    await run('superposition.by-chains', { reference: b });
    near((await poseOf(a)).matrix, offset(40), 2);
    near(movedBy(b), [40, 0, 0]);
  });

  it('its document moves it, or the reference, on: still listed, no longer fitting, and put back', async () => {
    const both = (a: number, b: number) => mvsj(placed(Bcif, by(a)), placed(Copy, by(b)));
    await shows(both(0, 40));
    const [a, b] = roots();
    await run('superposition.by-chains', { reference: a });
    const fits = async () => ((await run('superposition.list')).value as { fits: boolean }[]).map((s) => s.fits);
    expect(await fits()).toEqual([true]);
    await say(both(0, 50));
    expect(await fits()).toEqual([false]);
    await say(both(10, 50));
    expect(await fits()).toEqual([true]);
    await say(both(20, 50));
    expect(await fits()).toEqual([false]);
    expect((await run('superposition.remove', { structure: b })).message).toMatch(/^Put #2 1CBS back/);
    near(movedBy(b), [50, 0, 0]);
    expect(await fits()).toEqual([]);
  });
});
