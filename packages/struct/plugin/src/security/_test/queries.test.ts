/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { visitTree } from '@molstar/core/repr/tree';
import { StructureComponent } from '@molstar/engine/state/transforms/structure/selection';
import { MolScriptBuilder as MS } from '@molstar/struct-query-language/language/builder';
import { isTooMuchTogether, StructureSelection } from '@molstar/model/model/structure';
import { Script } from '@molstar/model/script/script';
import { PluginStateObject as SO, PluginStateTransform } from '@molstar/engine/state/objects';
import { Task } from '@molstar/core/task';
import { afterAll, beforeAll, describe, expect, it, vi } from 'vitest';
import { readLink } from '../../features/snapshots/links.js';
import { clearScene, load1cbs, type SceneTestPlugin } from '../../models/_test/scene-fixture.js';
import type { SavedFile, SessionOpenReport } from '../../session/index.js';
import type { StructFeature } from '../../spec.js';
import { DefaultStructPluginSpec } from '../../spec-default.js';
import { sessionFeatures, sessionTestPlugin, treeOf } from '../../session/_test/fixture.js';

// (plugin › Security › Bounds) the patterns a document or a link brings: run within bounds, never in JavaScript's engine

const matches = (pattern: string, text: any = MS.ammp('label_atom_id')) =>
  MS.struct.generator.atomGroups({ 'atom-test': MS.core.str.match([MS.re(pattern), text]) });
/** As a document has it. */
const copyOf = <T>(of: T): T => JSON.parse(JSON.stringify(of));
/** With `Steps` too much for a document's, and nothing for `RegExp` to go back over. */
const Long = 'x'.repeat(5000);
const Steps = '[^x]q|[^x]p|[^x]r';

describe('the patterns of a document', () => {
  let p: SceneTestPlugin;
  beforeAll(async () => {
    p = await sessionTestPlugin({ features: sessionFeatures(DefaultStructPluginSpec().features as StructFeature[]) });
  });
  afterAll(() => p.dispose());

  const save = async () => (await p.run<SavedFile>('session.save', {})).data!;
  const open = async (file: SavedFile) => {
    await p.run('session.clear', { confirm: true });
    await clearScene(p.engine);
    const r = await p.run<SessionOpenReport>('session.open', { file: { name: file.name, bytes: file.bytes } });
    expect(r.data!.opened).toBe(true);
    return r.data!.issues.map(({ code, message }) => ({ code, message }));
  };
  const cellOf = (label: string) =>
    [...p.engine.state.data.cells.values()].find(
      (c) => (c.transform.params as { label?: string } | undefined)?.label === label,
    );
  const nodesIn = async (file: SavedFile, labels: readonly string[]) => {
    const found: unknown[] = [];
    visitTree(await treeOf(file.bytes), (n) => {
      if (labels.includes(n.params?.label as string)) found.push(n);
    });
    return found;
  };

  it('run, or their part is told and left out: the rest opens, and all is saved as it was', async () => {
    const one = await load1cbs(p.engine);
    const b = p.engine.build().to(one.structure);
    const parts = {
      Carbons: { name: 'expression', params: matches('^(C+)+$') },
      Text: {
        name: 'script',
        params: { language: 'mol-script', expression: '(sel.atom.atoms (= atom.label_atom_id CA))' },
      },
      Ahead: { name: 'expression', params: matches('^(?!CA$)C') },
      // (another text for each atom)
      Many: {
        name: 'expression',
        params: matches(Steps, MS.core.str.concat([Long, MS.core.type.str([MS.ammp('id')])])),
      },
    };
    for (const [label, type] of Object.entries(parts))
      b.apply(StructureComponent, { type: type as never, nullIfEmpty: true, label });
    await b.commit();
    // the page's own code may use all JavaScript has, for as long as it takes
    const atoms = (label: string) => cellOf(label)?.obj?.data?.elementCount;
    expect(atoms('Ahead')).toBeGreaterThan(100);
    expect(cellOf('Many')?.status).toBe('ok');
    await p.run('snapshot.add', { title: 'One' });

    const first = await save();
    const issues = await open(first);
    expect(issues.map((i) => i.code)).toEqual(['struct.session.cell-failed', 'struct.session.cell-failed']);
    expect(issues[0].message).toMatch(
      /^'Ahead' could not be made: .*'\^\(\?!CA\$\)C' is not taken: it has a look ahead/,
    );
    expect(issues[1].message).toMatch(/^'Many' could not be made: .*asks and compares too much/);
    expect(atoms('Carbons')).toBeGreaterThan(0);
    expect(atoms('Text')).toBe(137);
    expect([atoms('Ahead'), atoms('Many')]).toEqual([undefined, undefined]);

    const second = await save();
    const labels = Object.keys(parts);
    const were = await nodesIn(first, labels);
    expect(were.length).toBeGreaterThanOrEqual(4);
    const are = await nodesIn(second, labels);
    const inOrder = (nodes: unknown[]) => nodes.map((n) => JSON.stringify(n)).sort();
    expect(inOrder(are)).toEqual(inOrder(were));
    expect(await open(second)).toEqual(issues);
  });

  it('many that are too much together: some are run, the others said once', async () => {
    await p.run('session.clear', { confirm: true });
    await clearScene(p.engine);
    const one = await load1cbs(p.engine);
    const b = p.engine.build().to(one.structure);
    // (made by code here, so in JavaScript's engine: nothing for it to go back over)
    const text = MS.core.str.concat(['x'.repeat(300), MS.core.type.str([MS.ammp('id')])]);
    for (let i = 0; i < 60; i++) {
      const test = MS.core.logic.or([
        MS.core.str.match([MS.re(`${Steps}${i}`), text]),
        MS.core.rel.eq([MS.ammp('id'), 5]),
      ]);
      const params = MS.struct.generator.atomGroups({ 'atom-test': test });
      b.apply(StructureComponent, { type: { name: 'expression', params }, nullIfEmpty: true, label: `Part ${i}` });
    }
    await b.commit();
    const [issue, ...more] = await open(await save());
    expect(more).toEqual([]);
    expect(issue.message).toMatch(/^'"?Part \d+"?' and \d\d others could not be made: .*Together the queries here/);
    expect(cellOf('Part 0')?.obj?.data?.elementCount).toBe(1);
    // one left out is there with why, saved as it was, and Retry runs it alone
    const last = cellOf('Part 59')!;
    expect([last.status, isTooMuchTogether(last.errorText)]).toEqual(['error', true]);
    expect(await nodesIn(await save(), ['Part 59'])).toHaveLength(1);
    await p.run('state.update', { ref: last.transform.ref, params: {}, force: true });
    expect(cellOf('Part 59')?.obj?.data?.elementCount).toBe(1);
  });

  it('a load that waits for a file holds the bound of no other plugin, nor of a query beside it', async () => {
    const heavy = (i: number) =>
      copyOf(
        MS.struct.generator.atomGroups({
          'atom-test': MS.core.logic.and(
            Array.from({ length: 1000 }, (_, k) => MS.core.rel.neq([MS.ammp('id'), 1e7 + i * 1000 + k])),
          ),
        }),
      );
    const add = (q: SceneTestPlugin, structure: string, count: number) => {
      const b = q.engine.build().to(structure);
      for (let i = 0; i < count; i++)
        b.apply(StructureComponent, { type: { name: 'expression', params: heavy(i) }, label: `Heavy ${i}` });
      return b;
    };
    const made = (q: SceneTestPlugin) =>
      [...q.engine.state.data.cells.values()].filter(
        (c) => c.status === 'ok' && /^Heavy/.test((c.transform.params as { label?: string } | undefined)?.label ?? ''),
      ).length;
    const waiting = await sessionTestPlugin();
    let answer = () => {};
    const file = new Promise<void>((resolve) => (answer = resolve));
    const Waits = PluginStateTransform.BuiltIn({
      name: 'test-waits-for-a-file',
      display: 'Waits',
      from: SO.Root,
      to: SO.Group,
    })({ apply: () => Task.create('Wait', () => file.then(() => new SO.Group({}, { label: 'File' }))) });
    const one = await load1cbs(waiting.engine);
    const b = add(waiting, one.structure, 60);
    b.toRoot().apply(Waits, {});
    const change = b.commit();
    await vi.waitFor(() => expect(waiting.engine.queryWork.current?.steps).toBeGreaterThan(40_000_000), 60_000);
    expect(made(waiting)).toBeLessThan(55);

    await clearScene(p.engine);
    const other = await load1cbs(p.engine);
    await add(p, other.structure, 3).commit();
    expect(made(p)).toBe(3);
    const { data } = waiting.engine.state.data.cells.get(one.structure)!.obj!;
    expect(StructureSelection.unionStructure(Script.getStructureSelection(heavy(0), data)).elementCount).toBe(
      data.elementCount,
    );
    answer();
    await change;
    // the next change has its own
    const before = made(waiting);
    await add(waiting, one.structure, 3).commit();
    expect(made(waiting)).toBe(before + 3);
    waiting.engine.queryWork.set(true);
    await waiting.dispose();
    expect(waiting.engine.queryWork.current).toBeUndefined();
  }, 90_000);

  it('a link brings one, run as any', async () => {
    await p.run('session.clear', { confirm: true });
    await load1cbs(p.engine);
    await p.settle();
    const text = 'molscript: (sel.atom.atoms (core.str.match (regex `^(C+)+$`) atom.label_atom_id))';
    const link = readLink(`!cmd=camera.frame&target=${encodeURIComponent(text)}`, { commands: p.plugin.commands });
    expect(link.kind).toBe('command');
    expect(p.plugin.targets.resolve(text).count.atoms).toBeGreaterThan(100);
    expect(() => p.plugin.targets.resolve(text.replace('^(C+)+$', '^(?!CA)C'))).toThrow('a look ahead');
  });
});
