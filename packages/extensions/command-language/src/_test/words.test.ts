/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import type { AddedWord, StructPlugin } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { testStructPlugin } from '@molstar/struct-plugin/testing';
import { afterAll, beforeAll, beforeEach, describe, expect, it, vi } from 'vitest';
import { applyCompletion, complete } from '../language/completion.js';
import type { Dialect } from '../language/ir.js';
import { CommandLanguage } from '../struct-plugin.js';
import { commandLanguageModels } from '../struct/plugin.js';

// Words added to the plugin, in the commands (_spec §4.5): selections and values in a command's selection, commands
// written as text and as functions, on 1CBS.

const file = new URL('../../../../../data/examples/1cbs_updated.cif', import.meta.url);

let p: StructPlugin;
beforeAll(async () => {
  p = await testStructPlugin({
    features: DefaultStructPluginSpec().features,
    replace: true,
    extensions: [CommandLanguage],
  });
  expect(await p.extensions.load('command-language')).toEqual({ ok: true });
  await p.commands.run('data.load-files', { files: [{ name: '1cbs.cif', bytes: new Uint8Array(readFileSync(file)) }] });
  await p.settle();
});
afterAll(() => p.dispose());

let remove: () => void = () => {};
beforeEach(() => {
  remove();
  remove = () => {};
});
const add = async (...words: AddedWord[]) => {
  const before = remove;
  const own = await p.targets.addWords('page', words);
  remove = () => {
    own();
    before();
  };
};

type Outcome = { ok: boolean; message: string; hint?: string; value?: { outputs: { text: string; kind: string }[] } };
const run = (source: string, dialect: Dialect = 'pymol', options: object = {}): Promise<Outcome> =>
  (p.commands as any).run('script.run', { dialect, source, files: [] }, { origin: 'person', ...options });
const selected = () => p.targets.resolve('selection').count;
const refused = async (source: string, dialect: Dialect = 'pymol') => {
  const r = await run(source, dialect);
  expect(r.ok).toBe(false);
  return `${r.message} ${r.hint ?? ''}`;
};

const Pocket: AddedWord = {
  name: 'pocket',
  about: 'Residues around the ligand',
  select: 'byres (polymer within 5 of organic)',
};
const Conservation: AddedWord = {
  name: 'conservation',
  about: 'Conservation, 0 to 1',
  values: [
    { chain: 'A', residue: 10, value: 0.2 },
    { chain: 'A', residue: 11, value: 0.9 },
    { chain: 'A', residue: 12, value: 0.95 },
  ],
};
const Pick: AddedWord = {
  name: 'pickaround',
  about: 'Selects what is around a selection',
  args: { around: 'selection', radius: 5 },
  run: 'select byres (polymer within $radius of $around)',
  examples: ['pickaround organic, 6'],
};

describe("an added selection's word, in commands", () => {
  it('in PyMOL and in VMD', async () => {
    await add(Pocket, Conservation);
    const wanted = p.targets.resolve('pocket').count.residues;
    expect((await run('select pocket')).message).toContain('Selected');
    expect(selected().residues).toBe(wanted);
    expect((await run('count_atoms conservation > 0.8 and name CA')).message).toMatch(/\b2\b/);
    const before = p.models.scene.children(p.models.scene.roots.value[0].id).value.length;
    const r = await run('mol selection {conservation > 0.8}\nmol addrep top', 'vmd');
    expect(r.message).toContain("'conservation > 0.8'");
    expect(p.models.scene.children(p.models.scene.roots.value[0].id).value.length).toBe(before + 1);
    // a rep's selection is what it was when it was given: the word may go
    remove();
    expect((await run('mol addrep top', 'vmd')).ok).toBe(true);
  });

  it("Mol*'s keywords too, in PyMOL's", async () => {
    await run('select protein');
    expect(selected().residues).toBe(p.targets.resolve('protein').count.residues);
  });

  it('is not the name of a selection', async () => {
    await add(Pocket);
    expect(await refused('select pocket, organic')).toContain('cannot name a selection');
  });
});

describe('an added command', () => {
  it('written as text, its arguments in either dialect', async () => {
    await add(Pick);
    const around = (r: number) => p.targets.resolve(`byres (polymer within ${r} of organic)`).count.residues;
    await run('pickaround organic');
    expect(selected().residues).toBe(around(5));
    await run('pickaround organic, 8');
    expect(selected().residues).toBe(around(8));
    await run('pickaround organic, radius=6');
    expect(selected().residues).toBe(around(6));
    await run('pickaround {resname REA} 6', 'vmd');
    expect(selected().residues).toBe(around(6));
    // named objects and selections go with it
    await run('select lig, organic; pickaround lig, 6');
    expect(selected().residues).toBe(around(6));
    // one step
    expect(p.models.history.steps.value[0].label).toContain('PyMOL: select lig');
  });

  it("written in VMD's, with VMD's own variables beside its arguments", async () => {
    await add({
      name: 'addaround',
      about: 'A rep of what is around',
      args: { around: 'selection' },
      language: 'vmd',
      run: 'set r 5\nmol selection {same residue as (protein and within $r of $around)}\nmol addrep top',
    });
    const r = await run('addaround resn REA');
    // `$r` inside braces is text to Tcl, so to the word's selection too: said, with the text as typed
    expect(r.ok).toBe(false);
    expect(`${r.message} ${r.hint}`).not.toContain('_arg_');
    await add({
      name: 'addaround',
      about: 'A rep of what is around',
      args: { around: 'selection' },
      language: 'vmd',
      run: 'mol selection {same residue as (protein and within 5 of $around)}\nmol addrep top',
    });
    const ok = await run('addaround resn REA');
    expect(ok.message).toContain('within 5 of (resn REA)');
  });

  it('never reads an argument as a command', async () => {
    await add(
      {
        name: 'say',
        about: 'Labels',
        args: { text: { text: 'hi' }, on: 'selection' },
        run: 'label $on and name CA, "$text"',
      },
      { name: 'loud', about: 'Text outside quotes', args: { text: 'text' }, run: 'select $text' },
    );
    expect(await refused('say \'a"; delete all; "\', resi 45')).toContain('inside quotes');
    expect(await refused('loud all')).toContain('outside quotes');
    expect(p.models.scene.roots.value.length).toBe(1);
    expect(await refused('pickaround')).toContain("PyMOL has no command 'pickaround'");
  });

  it('refuses an argument of another kind before anything runs', async () => {
    await add(Pick, { name: 'itself', about: 'x', run: 'itself' }, { name: 'typo', about: 'x', run: 'zoom $arond' });
    expect(await refused('select all; pickaround organic, far')).toContain("radius is a number, not 'far'");
    expect(await refused('pickaround')).toContain('needs around');
    expect(await refused('pickaround organic, 5, 6')).toContain('at most 2');
    expect(await refused('itself')).toContain('runs itself');
    expect(await refused('typo')).toContain("no argument 'arond'");
  });

  it('written as a function: its commands are the script’s one step', async () => {
    let given: Record<string, unknown> = {};
    await add({
      name: 'pick_ca',
      about: 'Selects the alpha carbons of a selection',
      args: { of: 'selection', color: 'color', strong: false },
      async run(args, plugin) {
        given = args;
        const { count } = plugin.targets.resolve(args.of);
        await plugin.commands.run('representation.color', { target: args.of, color: args.color });
        return `Colored ${count.residues} residues`;
      },
    });
    const r = await run('pick_ca resi 45-50, red');
    expect(r.message).toBe('Colored 6 residues');
    expect(given).toMatchObject({ color: '#ff0000', strong: false });
    expect(p.models.history.steps.value[0].label).toContain('pick_ca');
    await add({
      name: 'broken',
      about: 'x',
      run: () => {
        throw new Error('no such table');
      },
    });
    expect(await refused('deselect; broken')).toContain('no such table');
  });

  it("a function's commands have the rights of the run they are in", async () => {
    const got: { ok: boolean }[] = [];
    await add({
      name: 'fetchit',
      about: 'Loads a file',
      async run(_, plugin) {
        got.push(await plugin.commands.run('data.load-url', { url: 'https://example.org/x.cif' } as never));
      },
    });
    const r = await run('fetchit', 'pymol', { origin: 'url' });
    // the link's own load is asked about or refused; so is the function's
    const own = await (p.commands as any).run('data.load-url', { url: 'https://example.org/x.cif' }, { origin: 'url' });
    expect(own.ok).toBe(false);
    expect(got.every((x) => !x.ok)).toBe(true);
    expect(r.ok && !r.value?.outputs.some((o) => o.kind === 'warning')).toBe(false);
  });
});

describe('a function that would keep the others waiting', () => {
  const color = (target: string) => p.commands.run('representation.color', { target, color: '#00ff00' });

  it('ends with a stop, whatever it does, and the next command runs', async () => {
    let late: Promise<{ ok: boolean; message?: string }> | undefined;
    await add({
      name: 'forever',
      about: 'x',
      run: (_, plugin) =>
        new Promise(() => {
          plugin.signal.addEventListener('abort', () =>
            setTimeout(() => {
              late = plugin.commands.run('representation.color', { target: 'polymer', color: '#ff0000' });
            }),
          );
        }),
    });
    const abort = new AbortController();
    const running = run('forever', 'pymol', { signal: abort.signal });
    await new Promise((r) => setTimeout(r, 20));
    abort.abort();
    expect((await running).ok).toBe(false);
    expect((await color('ligand')).ok).toBe(true);
    await vi.waitFor(() => expect(late).toBeDefined());
    // what it runs after its end is refused
    expect((await late!).ok).toBe(false);
  });

  it("the page's own plugin in it is refused at once, a press meanwhile is not", async () => {
    let press: Promise<{ ok: boolean }> | undefined;
    await add({
      name: 'outer',
      about: 'x',
      async run(_, plugin) {
        const r = await p.commands.run('representation.color', { target: 'ligand', color: '#ff0000' });
        if (r.ok) throw new Error('it ran');
        expect(r).toMatchObject({ code: 'blocked', detail: { code: 'struct.command.outer-run' } });
        const own = await plugin.commands.run('representation.color', { target: 'ligand', color: '#ff0000' });
        press = color('polymer');
        return `${r.message} ${own.ok}`;
      },
    });
    const r = await run('outer');
    expect(r.message).toMatch(/use the `plugin` it is given true$/);
    expect((await press!).ok).toBe(true);
  });

  it('the log says which one the others wait for', async () => {
    vi.useFakeTimers({ toFake: ['setTimeout', 'clearTimeout'] });
    try {
      let end = () => {};
      await add({ name: 'long_one', about: 'x', run: () => new Promise<void>((r) => (end = r)) });
      const running = run('long_one');
      const said = () => p.models.log.entries.value.filter((e) => e.text.includes("'long_one' still runs")).length;
      await vi.waitFor(async () => {
        await vi.advanceTimersByTimeAsync(5_000);
        expect(said()).toBe(1);
      });
      end();
      await vi.advanceTimersByTimeAsync(100);
      expect((await running).ok).toBe(true);
    } finally {
      vi.useRealTimers();
    }
  });

  it('while it runs its task names it: what a person waits for', async () => {
    let end = () => {};
    await add({ name: 'later', about: 'x', run: () => new Promise<void>((r) => (end = r)) });
    const running = run('later');
    const waits = () =>
      p.models.tasks.list.value.some((t) => typeof t.progress === 'object' && t.progress.label === 'waits for later');
    await vi.waitFor(() => expect(waits()).toBe(true));
    end();
    await running;
    expect(waits()).toBe(false);
  });

  it('one that changed nothing is no undo step', async () => {
    const steps = () => p.models.history.steps.value.length;
    await add({
      name: 'say_hi',
      about: 'x',
      run: async (_, plugin) => ((await plugin.commands.run('scene.describe', {})).ok ? 'hi' : 'no'),
    });
    await add({
      name: 'paint_it',
      about: 'x',
      run: async (_, plugin) => {
        await plugin.commands.run('representation.color', { target: 'ligand', color: '#12ab34' });
      },
    });
    const before = steps();
    expect(await run('say_hi')).toMatchObject({ ok: true, message: 'hi' });
    expect(steps()).toBe(before);
    expect((await run('paint_it')).ok).toBe(true);
    expect(steps()).toBe(before + 1);
  });

  it('one that runs itself ends', async () => {
    await add({
      name: 'again',
      about: 'x',
      async run(_, plugin) {
        const r = await plugin.commands.run('script.run', { dialect: 'pymol', source: 'again', files: [] } as never);
        if (!r.ok) throw new Error(r.message);
      },
    });
    expect(await refused('again')).toContain('runs itself');
    expect((await color('ligand')).ok).toBe(true);
  });
});

describe('a function’s values, in commands', () => {
  it('of what the script loaded before them', async () => {
    const q = await testStructPlugin({
      features: DefaultStructPluginSpec().features,
      replace: true,
      extensions: [CommandLanguage],
    });
    try {
      await q.extensions.load('command-language');
      await q.targets.addWords('page', [
        { name: 'height', about: 'x', value: (r) => (r.label_seq_id === undefined ? undefined : r.auth_seq_id) },
      ]);
      const r = (await (q.commands as any).run('script.run', {
        dialect: 'pymol',
        source:
          'load a.cif\nload b.cif\nselect high, height > 130\ncount_atoms high and name CA\ncount_atoms height > 135 and name CA and a',
        files: ['a.cif', 'b.cif'].map((name) => ({ name, bytes: new Uint8Array(readFileSync(file)) })),
      })) as Outcome;
      expect(r.message).toContain('14');
      expect(r.value!.outputs.map((o) => o.text).at(-1)).toMatch(/\b2\b/);
    } finally {
      await q.dispose();
    }
  });
});

describe('what is said of words', () => {
  it('a command in a selection, a selection as a command', async () => {
    await add(Pocket, Pick);
    expect(await refused('select pickaround')).toContain("'pickaround' is a command, not a selection");
    expect(await refused('color red, zoom')).toContain("'zoom' is a command, not a selection");
    expect(await refused('mol selection {pickaround}', 'vmd')).toContain('is a command, not a selection');
    expect(await refused('pocket')).toContain('select pocket');
    expect(await refused('polymer')).toContain('select polymer');
    expect(await refused('pocket', 'vmd')).toContain('mol selection {pocket}');
    expect(await refused('select A:30-40')).toContain('chain A and resi 30-40');
  });

  it('an unknown one: the nearest, else how to add it', async () => {
    await add(Pocket, Pick);
    expect(await refused('pickaruond organic')).toMatch(/Did you mean pickaround\?$/);
    expect(await refused('select pockt and name CA')).toMatch(/Did you mean pocket\?$/);
    expect(await refused('frobnicate organic')).toContain("addWords('page', [{ name: 'frobnicate'");
    expect(await refused('select tunnel and name CA')).toContain("name: 'tunnel', about: '…', select:");
    expect(await refused('select conserved > 0.8')).toContain("name: 'conserved', about: '…', values:");
    expect(await refused('mol selection {conserved > 0.8}', 'vmd')).toContain("name: 'conserved', about: '…', values:");
    expect(await refused('conserve all', 'vmd')).toContain("addWords('page', [{ name: 'conserve'");
  });

  it('help and completion have them', async () => {
    await add(Pocket, Pick);
    const help = (await run('help')).message;
    expect(help.slice(help.indexOf('Added'))).toContain('Added: pickaround, pocket');
    expect((await run('help pickaround')).message).toContain('pickaround around, [radius]: Selects what is around');
    expect((await run('help pocket', 'vmd')).message).toContain('Residues around the ligand');
    const env = commandLanguageModels(p.models)!.console.env();
    const labels = (text: string, d: Dialect = 'pymol') => complete(text, d, env).items.map((i) => i.label);
    expect(labels('picka')).toEqual(['pickaround']);
    expect(labels('show sticks, poc')).toContain('pocket');
    expect(labels('pickaround poc')).toContain('pocket');
    expect(labels('mol selection {poc', 'vmd')).toContain('pocket');
    expect(labels('picka', 'vmd')).toEqual(['pickaround']);
    const c = complete('picka', 'pymol', env);
    expect(applyCompletion('picka', c, c.items[0])).toBe('pickaround ');
  });
});
