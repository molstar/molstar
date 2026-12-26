/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { OrderedSet } from '@molstar/core/data/int/ordered-set';
import { Mat4, Tensor, Vec3 } from '@molstar/core/math/linear-algebra';
import { ModifiersKeys } from '@molstar/core/util/input/input-observer';
import { MarkerAction } from '@molstar/core/util/marker-action';
import type { Representation } from '@molstar/graphics/repr/representation';
import { DataLoci, type Loci } from '@molstar/model/model/loci';
import type { Shape } from '@molstar/model/model/shape/shape';
import { Volume } from '@molstar/model/model/volume/volume';
import { afterAll, afterEach, beforeAll, describe, expect, it } from 'vitest';
import type { ClickEvent } from '../../../events/types.js';
import type { HoverModel } from '../../../models/hover.js';
import { standInCanvasHost } from '../../canvas/_test/stand-in.js';
import { hover, Leave, type PointerTestPlugin, pointerTestPlugin } from './pointer-fixture.js';

// Every kind of pick hovers (plugin › Interaction, Other picks): a volume's, a shape's or any other kind's pick is
// carried as the engine gave it, lit on the canvas and labelled in the engine's words (v5's label manager's default),
// a volume with its value at the point; a click on it runs nothing and never errs (v5's).
let p: PointerTestPlugin;
let standIn: ReturnType<typeof standInCanvasHost>;
const marks: [Representation.Loci, MarkerAction][] = [];
const clicks: ClickEvent[] = [];
const errors: string[] = [];
beforeAll(async () => {
  p = await pointerTestPlugin();
  standIn = standInCanvasHost();
  (standIn.canvas3d as { mark: unknown }).mark = (l: Representation.Loci, a: MarkerAction) => marks.push([l, a]);
  await p.plugin.attachCanvas(standIn.host);
  p.plugin.on('click', (e) => clicks.push(e));
  p.plugin.events.log.subscribe((e) => {
    if (e.level === 'error') errors.push(e.text);
  });
});
afterAll(() => p.dispose());
afterEach(async () => {
  hover(p.engine, Leave);
  await p.settle();
  marks.length = 0;
  clicks.length = 0;
  errors.length = 0;
  standIn.moves.length = 0;
});

const blob: Volume = { ...Volume.One, label: 'Blob', instances: [{ transform: Volume.One.grid.transform as never }] };
const iso = Volume.Isosurface.Loci(blob, Volume.IsoValue.absolute(0.5), OrderedSet.ofSingleton(0 as never));
const shape = { kind: 'shape-loci', shape: { name: 'Arrow' } as unknown as Shape } as Loci;
const custom = DataLoci('custom', {}, [1], undefined, () => 'A custom thing');

const at = (loci: Loci, position?: Vec3) =>
  hover(p.engine, {
    current: { loci },
    buttons: 0,
    button: 0,
    modifiers: ModifiersKeys.None,
    ...(position ? { position } : {}),
  });

describe('a pick that is not atoms', () => {
  for (const [what, loci, title, more] of [
    ['a volume', iso, 'Blob', ['Isosurface at 0.50', 'Value']],
    ['a shape', shape, 'Arrow', []],
    ['another kind (the fallback)', custom, 'A custom thing', []],
  ] as const) {
    it(`${what}: hovered, lit and labelled`, async () => {
      at(loci, Vec3.create(0, 0, 0));
      await p.settle();
      const h = p.models.hover.current.value!;
      expect(h.engineLoci).toBe(loci);
      expect(h.target).toBeUndefined();
      expect(h.lines[0].text).toBe(title);
      for (const m of more) expect(h.label).toContain(m);
      expect((p.models.hover as HoverModel).engineLoci).toBe(loci);
      expect(marks.filter(([, a]) => a === MarkerAction.Highlight).at(-1)?.[0].loci).toBe(loci);
      // the same again changes nothing; leaving clears
      const v = (p.models.hover as HoverModel).version;
      at(loci);
      expect((p.models.hover as HoverModel).version).toBe(v);
      hover(p.engine, Leave);
      expect(p.models.hover.current.value).toBeUndefined();
    });
  }

  it("a data loci's own markup (DNATCO's steps): its breaks parts, its tags dropped, never shown as markup", async () => {
    const step = DataLoci(
      'step',
      {},
      [0],
      undefined,
      () => '<b>B</b> | <b>DC 23 DG 24</b><br /><i>NtC:</i> BA05 &amp; more',
    );
    at(step);
    await p.settle();
    expect(p.models.hover.current.value!.lines.map((l) => l.text)).toEqual(['B', 'DC 23 DG 24', 'NtC: BA05 & more']);
  });

  it("a maker's text that breaks or turns its line keeps to it", async () => {
    at(DataLoci('step', {}, [0], undefined, () => 'A\u2028problem: \u202elost<br/>two'));
    await p.settle();
    expect(p.models.hover.current.value!.lines.map((l) => l.text)).toEqual(['A problem: lost', 'two']);
  });

  it("a shape's group label (assembly symmetry's axes): plain text, never its maker's markup", async () => {
    const groupShape = {
      name: 'Axes',
      getLabel: () => '<small>1ABC</small> | <small>Assembly 1</small> | Axis 1 with Order 2 of &lt;C2&gt;',
    } as unknown as Shape;
    at({ kind: 'group-loci', shape: groupShape, groups: [{ ids: OrderedSet.ofSingleton(0), instance: 0 }] } as Loci);
    await p.settle();
    expect(p.models.hover.current.value!.lines.map((l) => l.text)).toEqual([
      '1ABC',
      'Assembly 1',
      'Axis 1 with Order 2 of <C2>',
    ]);
  });

  it('a volume’s value follows the point over the same isosurface, in the picked instance’s frame', async () => {
    // a 2×2×2 grid whose value is its x index, the instance moved 10 Å along x
    const space = Tensor.Space([2, 2, 2], [0, 1, 2]);
    const data = Tensor.Data1(new Float32Array(8));
    for (let i = 0; i < 2; i++) for (let j = 0; j < 2; j++) for (let k = 0; k < 2; k++) space.set(data, i, j, k, i);
    const ramp: Volume = {
      ...Volume.One,
      label: 'Ramp',
      grid: {
        transform: { kind: 'matrix', matrix: Mat4.identity() },
        cells: Tensor.create(space, data),
        stats: { min: 0, max: 1, mean: 0.5, sigma: 0.5 },
      },
      instances: [{ transform: Mat4.fromTranslation(Mat4(), Vec3.create(10, 0, 0)) as never }],
    };
    const loci = Volume.Isosurface.Loci(ramp, Volume.IsoValue.absolute(0.5), OrderedSet.ofSingleton(0 as never));
    const value = () => p.models.hover.current.value!.lines.find((l) => l.text.startsWith('Value'))?.text;
    at(loci, Vec3.create(10.25, 0, 0));
    expect(value()).toBe('Value 0.2500 (-0.50 σ)');
    at(loci, Vec3.create(10.75, 0, 0));
    expect(value()).toBe('Value 0.7500 (0.50 σ)');
    // the same point again changes nothing
    const v = (p.models.hover as HoverModel).version;
    at(loci, Vec3.create(10.75, 0, 0));
    expect((p.models.hover as HoverModel).version).toBe(v);
  });

  it('a click on it runs nothing (no camera reset, no focus), never an error', async () => {
    p.engine.behaviors.interaction.click.next({
      current: { loci: iso },
      buttons: 1,
      button: 1,
      modifiers: ModifiersKeys.None,
    });
    await p.settle();
    expect(clicks.at(-1)?.command).toBeUndefined();
    expect(standIn.moves).toHaveLength(0);
    expect(errors).toEqual([]);
  });
});
