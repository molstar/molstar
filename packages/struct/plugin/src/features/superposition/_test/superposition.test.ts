/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, afterEach, beforeAll, beforeEach, describe, expect, it } from 'vitest';
import { Mat4 } from '@molstar/core/math/linear-algebra';
import { checkConformance } from '../../../commands/conformance.js';
import {
  clearScene,
  exampleCif,
  load1cbs,
  type SceneTestPlugin,
  sceneFeatures,
  sceneTestPlugin,
} from '../../../models/_test/scene-fixture.js';
import { QueryLanguages } from '../../../selection/languages.js';
import { Selection } from '../../selection/index.js';
import { Superposition, type SuperposeResult } from '../index.js';

let p: SceneTestPlugin;
let a: Awaited<ReturnType<typeof load1cbs>>;
let b: Awaited<ReturnType<typeof load1cbs>>;
beforeAll(async () => {
  p = await sceneTestPlugin({ features: [...sceneFeatures(), QueryLanguages, Selection, Superposition] });
});
afterAll(() => p.dispose());
// the second copy is moved away first: what is superposed is where it is
beforeEach(async () => {
  a = await load1cbs(p.engine, '1cbs-a');
  b = await load1cbs(p.engine, '1cbs-b');
  const away = Mat4.mul(
    Mat4(),
    Mat4.fromTranslation(Mat4(), [30, -10, 5]),
    Mat4.fromRotation(Mat4(), 1.1, [0, 1, 0]) as never,
  );
  await p.settle();
  await p.run('structure.transform', { structure: b.structure, matrix: away });
});
afterEach(() => clearScene(p.engine));

const list = async () =>
  (
    await p.run<readonly { structure: string; rmsd: number; reference?: string; method?: string }[]>(
      'superposition.list',
    )
  ).data!;

describe('superposition (F-SUP-1, F-SUP-2)', () => {
  // the positions are the structures as loaded: the copies are the same, so what a superposition writes is where the
  // reference is (its own transform leads); the reference here is the moved copy
  it('by chains: onto the reference, recorded on the transform; again changes nothing', async () => {
    const r = await p.run<SuperposeResult>('superposition.by-chains', { reference: b.structure });
    expect(r.changed).toBe(true);
    expect(r.data).toMatchObject({
      method: 'chains',
      reference: b.structure,
      results: [{ structure: a.structure, moved: true }],
    });
    expect(r.data!.results[0].rmsd).toBeLessThan(0.05);
    expect(await list()).toMatchObject([{ structure: a.structure, reference: b.structure, method: 'chains' }]);
    const again = await p.run<SuperposeResult>('superposition.by-chains', { reference: b.structure });
    expect(again.changed).toBe(false);
    expect(again.data!.results[0].moved).toBe(false);
  });

  it('the reference is the first loaded unless named: the moved copy goes back onto it', async () => {
    const r = await p.run<SuperposeResult>('superposition.by-chains');
    expect(r.data).toMatchObject({ reference: a.structure, results: [{ structure: b.structure, moved: true }] });
    // nothing is superposed away from where it was loaded: the list is empty
    expect(await list()).toEqual([]);
  });

  it('TM-align and atoms (the same atoms of both, in order) superpose too', async () => {
    const tm = await p.run<SuperposeResult>('superposition.by-tm-align', { reference: b.structure });
    expect(tm.data!.results[0]).toMatchObject({ structure: a.structure, moved: true });
    expect(tm.data!.results[0].tmScore).toBeGreaterThan(0.9);
    await p.run('superposition.remove');
    const atoms = await p.run<SuperposeResult>('superposition.by-atoms', { reference: b.structure, target: 'A:10-20' });
    expect(atoms.data).toMatchObject({ method: 'atoms', results: [{ structure: a.structure, moved: true }] });
    expect(atoms.data!.results[0].paired).toBeGreaterThan(50);
    expect(atoms.data!.results[0].rmsd).toBeLessThan(0.05);
  });

  it('atoms given per structure pair in the order given (the picks), not in the order of the structure', async () => {
    const CAs = ['A:10.CA', 'A:12.CA', 'A:14.CA', 'A:16.CA'];
    const same = await p.run<SuperposeResult>('superposition.by-atoms', {
      reference: b.structure,
      atoms: { [a.structure]: CAs, [b.structure]: CAs },
    });
    expect(same.data).toMatchObject({ method: 'atoms', reference: b.structure, results: [{ structure: a.structure }] });
    expect(same.data!.results[0].paired).toBe(4);
    expect(same.data!.results[0].rmsd).toBeLessThan(0.05);
    await p.run('superposition.remove');
    // the same atoms paired in another order are another pairing: a worse fit
    const swapped = await p.run<SuperposeResult>('superposition.by-atoms', {
      reference: b.structure,
      atoms: { [a.structure]: CAs, [b.structure]: [...CAs].reverse() },
    });
    expect(swapped.data!.results[0].rmsd).toBeGreaterThan(1);
    // a count that differs is refused (the view says it first)
    await expect(
      p.run('superposition.by-atoms', { atoms: { [a.structure]: CAs, [b.structure]: CAs.slice(0, 3) } }),
    ).rejects.toMatchObject({ code: 'struct.superposition.unusable' });
    await expect(p.run('superposition.by-atoms', { atoms: { [a.structure]: CAs } })).rejects.toMatchObject({
      code: 'struct.superposition.too-few',
    });
    await expect(p.run('superposition.by-atoms', { atoms: { [a.structure]: CAs, nope: CAs } })).rejects.toMatchObject({
      code: 'struct.scene.not-found',
    });
  });

  it('ligands: one ligand residue in each structure, matched by atom names', async () => {
    const r = await p.run<SuperposeResult>('superposition.by-ligands', {
      reference: b.structure,
      targets: { [a.structure]: 'ligand', [b.structure]: 'ligand' },
    });
    expect(r.data).toMatchObject({ method: 'ligands', results: [{ structure: a.structure, matched: 'atom-name' }] });
    // a polymer chain is no ligand: said why
    await expect(
      p.run('superposition.by-ligands', { targets: { [a.structure]: 'polymer', [b.structure]: 'ligand' } }),
    ).rejects.toMatchObject({ code: 'struct.superposition.unusable' });
  });

  it('says why a structure cannot contribute: a count that differs, too few atoms, no UniProt mapping', async () => {
    await expect(p.run('superposition.by-atoms', { target: 'selection' })).rejects.toMatchObject({
      code: 'struct.superposition.too-few',
    });
    // a ligand in the first and the polymer in the second: the counts differ
    await p.run('selection.set', { target: { structures: [a.structure], select: { keyword: 'ligand' } } });
    await p.run('selection.add', { target: { structures: [b.structure], select: { keyword: 'polymer' } } });
    await expect(p.run('superposition.by-atoms', {})).rejects.toMatchObject({ code: 'struct.superposition.unusable' });
    await expect(p.run('superposition.by-atoms', { target: 'A:10.CA' })).rejects.toMatchObject({
      code: 'struct.superposition.unusable',
    });
    await expect(p.run('superposition.by-database', { structures: [a.structure, b.structure] })).rejects.toMatchObject({
      code: 'struct.superposition.unusable',
    });
    await expect(p.run('superposition.by-chains', { structures: [a.structure] })).rejects.toMatchObject({
      code: 'struct.superposition.too-few',
    });
    await expect(p.run('superposition.by-chains', { structures: [a.structure, 'nope'] })).rejects.toMatchObject({
      code: 'struct.scene.not-found',
    });
  });

  it('a different protein with nothing in common fails with the engine’s reason, nothing left half done', async () => {
    const small = await load1cbs(p.engine, '1grm', exampleCif('1grm_updated.cif'));
    await p.settle();
    const before = p.models.history.steps.value.length;
    const r = await p.run('superposition.by-tm-align', { structures: [a.structure, small.structure] }).catch((e) => e);
    // either it finds a (poor) alignment or it fails: never a partial write
    if (r instanceof Error) expect((r as Error & { code: string }).code).toBe('struct.superposition.failed');
    else expect(p.models.history.steps.value.length).toBe(before + 1);
  });

  it('remove puts one structure back (or all): the transform is the identity and the record goes', async () => {
    await p.run('superposition.by-chains', { reference: b.structure });
    expect((await p.run('superposition.remove', { structure: a.structure })).changed).toBe(true);
    expect(await list()).toEqual([]);
    expect((await p.run('superposition.remove')).changed).toBe(false);
    expect((await p.run('superposition.remove', { structure: a.structure })).changed).toBe(false);
    await expect(p.run('superposition.remove', { structure: 'nope' })).rejects.toMatchObject({
      code: 'struct.scene.not-found',
    });
  });

  it('a structure moved by hand afterwards is no longer superposed: not listed, and remove leaves the hand move', async () => {
    await p.run('superposition.by-chains', { reference: b.structure });
    expect(await list()).toHaveLength(1);
    const nudged = Mat4.fromTranslation(Mat4(), [3, 0, 0]);
    await p.run('structure.transform', { structure: a.structure, matrix: nudged });
    expect(await list()).toEqual([]);
    expect((await p.run('superposition.remove', { structure: a.structure })).changed).toBe(false);
    // superposing again puts it back and records it again
    await p.run('superposition.by-chains', { reference: b.structure });
    expect(await list()).toMatchObject([{ structure: a.structure, reference: b.structure }]);
  });

  it('is one step, and its undo puts the structure back where it was', async () => {
    const before = p.models.history.steps.value.length;
    await p.run('superposition.by-chains', { reference: b.structure });
    expect(p.models.history.steps.value.length).toBe(before + 1);
    await p.run('history.undo');
    expect(await list()).toEqual([]);
  });

  it('conforms: params, results, effect, undo', async () => {
    const skip = Object.fromEntries(
      p.plugin.commands.commands.value
        .filter((c) => !c.id.startsWith('superposition.'))
        .map((c) => [c.id, 'not superposition']),
    );
    // a database superposition needs SIFTS data these files do not carry: left to its own test above
    skip['superposition.by-database'] = 'needs a SIFTS mapping';
    const findings = await checkConformance(p.plugin, {
      cases: {
        'superposition.by-chains': { reference: b.structure },
        'superposition.by-tm-align': { reference: b.structure },
        'superposition.by-ligands': {
          reference: b.structure,
          targets: { [a.structure]: 'ligand', [b.structure]: 'ligand' },
        },
        'superposition.by-atoms': { reference: b.structure, target: 'A:10-20' },
        'superposition.remove': {},
      },
      skip,
    });
    expect(findings).toEqual([]);
  });
});
