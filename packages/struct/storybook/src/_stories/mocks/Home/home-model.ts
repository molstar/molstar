/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The state behind the Home mock: what is loaded, each action's form values, wait and field check, and
// the stand-in loading commands (named as commands.md names them: `data.load-entry`, `data.load-files`,
// `session.open`, `session.save`, `session.clear`). Fake data, timers for the waits. The fake plugin has no Home
// models: the session summary, the formats and the registry of load actions live here (the notes say so).

import { derive, State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { StatusPostOptions } from '@molstar/ui/status/status-model';
import type { CommandResult } from '../../support/fake-plugin.js';
import { FakeStructPlugin } from '../../support/fake-plugin.js';

// --- What the format registry would hold (`plugin.models.formats`, formats.md): a stand-in list ---

export interface FormatGroup {
  category: string;
  /** Extensions, without the dot. */
  extensions: readonly string[];
  /** Owned by a lazy extension: the extension loads first (EC-54). */
  owner?: string;
}

export const formatGroups: readonly FormatGroup[] = [
  { category: 'Structures', extensions: ['cif', 'bcif', 'pdb', 'ent', 'gro', 'mol2', 'sdf'] },
  { category: 'Volumes', extensions: ['ccp4', 'map', 'mrc', 'dx', 'cube'] },
  { category: 'Trajectories', extensions: ['xtc', 'dcd', 'trr', 'nctraj'] },
  { category: 'Sessions', extensions: ['molsj', 'molsx'] },
  { category: 'MolViewSpec', extensions: ['mvsj', 'mvsx'] },
  { category: 'SeqViewSpec', extensions: ['seqx'] },
  { category: 'G3D', extensions: ['g3d'], owner: 'G3D' },
];

/** The overlay's and the picker's tooltip text: categories with their extensions. */
export function formatList(withExtensions: boolean): string {
  return formatGroups
    .map((g) => (withExtensions ? `${g.category}: ${g.extensions.map((e) => `.${e}`).join(' ')}` : g.category))
    .join(' · ');
}

const extensionOf = (name: string) => name.slice(name.lastIndexOf('.') + 1).toLowerCase();
const stemOf = (name: string) => (name.includes('.') ? name.slice(0, name.lastIndexOf('.')) : name);
const groupOf = (name: string) => formatGroups.find((g) => g.extensions.includes(extensionOf(name)));

// --- Sources and entries ---

export const sources = [
  ['pdb', 'PDB'],
  ['pdb-ihm', 'PDB-IHM'],
  ['afdb', 'AlphaFold DB'],
  ['model-archive', 'Model Archive'],
  ['emdb', 'EMDB'],
] as const satisfies readonly (readonly [string, string])[];
export type SourceId = (typeof sources)[number][0];
export const sourceLabel = (id: string) => sources.find((s) => s[0] === id)?.[1] ?? id;

export interface Structure {
  id: string;
  label: string;
  atoms: number;
}

/** Atom counts of the entries the fake knows; others get a count from their letters. */
const known: Record<string, number> = { '1CBS': 3624, '4HHB': 4779, '2HHB': 4779, '1TQN': 8812 };
const atomsOf = (id: string) => known[id] ?? 1200 + [...id].reduce((a, c) => a + c.charCodeAt(0) * 7, 0);

/** A load's outcome, as a result's value (formats.md: what it made, what it skipped, its issues). */
export interface LoadOutcome {
  made: Structure[];
  skipped: string[];
  issues: { name: string; message: string; hint: string; code: string }[];
  replaced?: boolean;
}

type Errored = { message: string; hint: string } | undefined;

/** One load action of the composition: a registry entry (`data.load-*` and the extensions' import entries). */
export interface ActionDef {
  id: string;
  title: string;
  /** One line, muted after the title. */
  description: string;
  /** The command the action runs. */
  command: string;
  /** The footer's action. */
  label: string;
  params: PD.Params;
  /** Who owns it: built in, or an extension's id. */
  owner?: string;
}

const providers: [string, string][] = [
  ['pdbe', 'PDBe'],
  ['rcsb', 'RCSB PDB'],
  ['pdbj', 'PDBj'],
];
const formatSelect = (extra: [string, string][] = []) =>
  PD.Select(
    'auto',
    [
      ['auto', 'Automatic'],
      ...extra,
      ['mmcif', 'mmCIF'],
      ['pdb', 'PDB'],
      ['ccp4', 'CCP4'],
      // MolViewSpec and SeqViewSpec are formats of the file actions, not actions of their own (`data.load-mvs`,
      // `data.load-svs` stay for a host and the command menu).
      ['mvsj', 'MolViewSpec (.mvsj)'],
      ['mvsx', 'MolViewSpec archive (.mvsx)'],
      ['seqx', 'SeqViewSpec'],
    ] as [string, string][],
    { label: 'Format' },
  );

/** The registry the view lists: stand-ins for the `data.load-*` commands and the extensions' import entries (F-LOAD-9). */
export const actionRegistry: readonly ActionDef[] = [
  {
    id: 'download-structure',
    title: 'Download structure',
    description: 'By id',
    command: 'data.load-entry',
    label: 'Download',
    params: {
      source: PD.Select(
        'pdb',
        sources.map((s) => [s[0], s[1]] as [string, string]),
        { label: 'Source' },
      ),
      ids: PD.Text('', { label: 'Ids', description: 'One or several ids, separated by commas or spaces.' }),
      provider: PD.Group({ server: PD.Select('pdbe', providers, { label: 'Server' }) }, { label: 'Provider' }),
      options: PD.Group(
        {
          assembly: PD.Text('', { label: 'Assembly', description: 'An assembly id; empty for the first.' }),
          preset: PD.Select(
            'auto',
            [
              ['auto', 'Automatic'],
              ['atomic-detail', 'Atomic detail'],
              ['polymer-cartoon', 'Polymer cartoon'],
              ['polymer-and-ligand', 'Polymer and ligand'],
              ['illustrative', 'Illustrative'],
            ],
            { label: 'Preset' },
          ),
        },
        { label: 'Options' },
      ),
    },
  },
  {
    id: 'open-files',
    title: 'Open files',
    description: 'Any format the viewer reads',
    command: 'data.load-files',
    label: 'Choose files…',
    params: {},
  },
  {
    id: 'download-density',
    title: 'Download density',
    description: 'Load a map by id',
    command: 'data.load-volume',
    label: 'Download',
    params: {
      source: PD.Select(
        'emdb',
        [
          ['emdb', 'EMDB'],
          ['pdb', 'PDB density'],
        ] as [string, string][],
        { label: 'Source' },
      ),
      id: PD.Text('', { label: 'Id' }),
      provider: PD.Group({ server: PD.Select('pdbe', providers, { label: 'Server' }) }, { label: 'Provider' }),
    },
  },
  {
    id: 'download-file',
    title: 'Download file',
    description: 'Load from a URL',
    command: 'data.load-url',
    label: 'Load',
    params: {
      url: PD.Text('', { label: 'URL' }),
      format: formatSelect(),
      binary: PD.Boolean(false, { label: 'Binary' }),
    },
  },
  {
    id: 'load-trajectory',
    title: 'Load trajectory',
    description: 'A model and its coordinates',
    command: 'data.load-trajectory',
    label: 'Load',
    params: { model: PD.Text('', { label: 'Model URL' }), coordinates: PD.Text('', { label: 'Coordinates URL' }) },
  },
  {
    id: 'download-data',
    title: 'Download',
    description: 'Text or binary data',
    command: 'data.load-data',
    label: 'Load',
    params: {
      data: PD.Text('', { label: 'Data' }),
      format: formatSelect(),
      binary: PD.Boolean(false, { label: 'Binary' }),
    },
  },
  {
    id: 'g3d',
    title: 'Load Genome 3D (G3D)',
    description: 'Genome models',
    command: 'g3d.load',
    label: 'Load',
    owner: 'G3D',
    params: { url: PD.Text('', { label: 'URL' }) },
  },
  {
    id: 'zenodo',
    title: 'Zenodo',
    description: 'Files of a record',
    command: 'zenodo.list',
    label: 'List files',
    owner: 'Zenodo',
    params: { record: PD.Text('', { label: 'Record', description: 'A record id, a DOI or a link.' }) },
  },
  {
    id: 'remote',
    title: 'Remote states',
    description: 'States on a state server',
    command: 'session.remote.list',
    label: 'List states',
    params: { server: PD.Text('https://states.example.org', { label: 'Server' }) },
  },
];

/**
 * One action's form values, wait and field check. A check on what is typed, before anything runs, stays at the field
 * (`invalid`); a failed run is posted to the stage's status line (visual-language.md B9), never under the form.
 */
export class ActionState {
  readonly values: State<Record<string, any>>;
  readonly busy = new State(false);
  readonly invalid = new State<Errored>(undefined);
  constructor(readonly def: ActionDef) {
    this.values = new State(PD.getDefaultValues(def.params) as Record<string, any>);
  }
}

export interface HomeOptions {
  loaded?: readonly Structure[];
  /** Download structure starts with this text and its failure (posted to the status line, with Retry). */
  entry?: { ids: string; error?: { message: string; hint: string } };
}

/** The wait before a load answers, and before a task shows (reporting.md: `config.reporting.tasks.showAfterMs`). */
export const LoadMs = 1600;
export const TaskShowMs = 500;

export class HomeMock {
  readonly plugin = new FakeStructPlugin({ scene: [] });
  readonly structures = new State<readonly Structure[]>([]);
  readonly actions = new Map(actionRegistry.map((d) => [d.id, new ActionState(d)]));
  /** What the stand-in file picker (and a drop button) hands over: the mock's control. */
  readonly pickedFile = new State('1cbs.cif');
  readonly summary = derive(this.structures, (s) => ({
    empty: s.length === 0,
    label: s.length === 1 ? s[0].label : `${s.length} structures`,
    atoms: s.reduce((a, x) => a + x.atoms, 0),
  }));

  onPersonLoad: (() => void) | undefined;
  say: (text: string, kind?: 'info' | 'success' | 'warning' | 'error', options?: StatusPostOptions) => void = () => {};
  task: (id: string, label: string, abort?: () => void) => () => void = () => () => {};
  homeShows: () => boolean = () => true;
  setStageEmpty: (empty: boolean) => void = () => {};
  /** A chip in the status line with an action (Undo after a Clear). */
  offerUndo: (run: () => void) => void = () => {};
  #cancelled = false;
  #cleared: readonly Structure[] | undefined;
  #timers = new Set<ReturnType<typeof setTimeout>>();
  #nextId = 1;
  /** The failures the story opens with, posted once the status line is wired (`postOpening`). */
  #opening: (() => void)[] = [];

  constructor(options: HomeOptions = {}) {
    this.structures.set(options.loaded ?? []);
    if (options.entry) {
      const a = this.actions.get('download-structure')!;
      a.values.set({ ...a.values.value, ids: options.entry.ids });
      const e = options.entry.error;
      if (e) this.#opening.push(() => this.#failed('download-structure', 'person', e));
    }
    this.#register();
  }

  action(id: string) {
    return this.actions.get(id)!;
  }

  /** Posts the failures the story opens with: call once `say` is wired. */
  postOpening() {
    for (const post of this.#opening.splice(0)) post();
  }

  /**
   * A failed run (visual-language.md B9): posted to the status line with its hint as the detail and Retry (it stays
   * until dismissed); the form keeps its values and its height.
   */
  #failed(id: string, origin: 'person' | 'url', e: { message: string; hint?: string }) {
    this.say(e.message, 'error', {
      detail: e.hint || undefined,
      actions: [{ label: 'Retry', run: () => this.run(id, origin) }],
    });
  }

  dispose() {
    for (const t of this.#timers) clearTimeout(t);
    this.#timers.clear();
  }

  #later(fn: () => void, ms: number) {
    const t = setTimeout(() => {
      this.#timers.delete(t);
      fn();
    }, ms);
    this.#timers.add(t);
    return t;
  }

  #made(label: string, atoms = atomsOf(label.toUpperCase())): Structure {
    return { id: `s${this.#nextId++}`, label, atoms };
  }

  #register() {
    const p = this.plugin;
    p.register('data.load-entry', (a: { source: SourceId; ids: string[] }): CommandResult => {
      if (this.#cancelled) return { ok: false, class: 'aborted', message: 'Cancelled.' };
      const out: LoadOutcome = { made: [], skipped: [], issues: [] };
      for (const raw of a.ids) {
        const id = raw.toUpperCase();
        if (this.structures.value.some((s) => s.label === id) || out.made.some((s) => s.label === id)) {
          out.skipped.push(id);
        } else if (/^(9|X)/.test(id)) {
          out.issues.push({
            name: id,
            code: 'struct.data.entry-not-found',
            message: `No entry ${id} in ${sourceLabel(a.source)}.`,
            hint: 'Check the id, or try another source.',
          });
        } else out.made.push(this.#made(id));
      }
      if (!out.made.length && out.issues.length) {
        const i = out.issues[0];
        return { ok: false, class: 'not-found', message: i.message, hint: i.hint, detail: { code: i.code } };
      }
      if (out.made.length) this.structures.set([...this.structures.value, ...out.made]);
      return { ok: true, changed: out.made.length > 0, value: out };
    });
    // The other actions: one stand-in each, checking the first text field and reading a URL.
    for (const def of actionRegistry) {
      if (def.command === 'data.load-entry' || def.command === 'data.load-files') continue;
      p.register(def.command, (a: Record<string, any>): CommandResult => {
        if (this.#cancelled) return { ok: false, class: 'aborted', message: 'Cancelled.' };
        const main = Object.entries(def.params).find(([, v]) => v.type === 'text');
        const text = String(main ? (a[main[0]] ?? '') : '').trim();
        if (main && !text) {
          return {
            ok: false,
            class: 'invalid',
            message: `Enter ${String(main[1].label ?? main[0]).toLowerCase()}.`,
            hint: '',
          };
        }
        const isUrl = main?.[0] === 'url' || main?.[0] === 'model';
        if (isUrl && !/^https?:\/\/\S+$/.test(text)) {
          return { ok: false, class: 'invalid', message: `${text} is not a URL.`, hint: 'Start it with https://.' };
        }
        if (/404|missing/.test(text)) {
          return { ok: false, class: 'not-found', message: 'The server answered 404.', hint: 'Check the address.' };
        }
        const out: LoadOutcome = { made: [], skipped: [], issues: [] };
        if (def.command === 'zenodo.list' || def.command === 'session.remote.list') {
          return { ok: true, changed: false, value: out };
        }
        const label = isUrl
          ? text
              .split('/')
              .pop()!
              .replace(/\.[a-z0-9]+$/i, '') || def.title
          : def.title;
        out.made.push(this.#made(label));
        this.structures.set([...this.structures.value, ...out.made]);
        return { ok: true, changed: true, value: out };
      });
    }
    p.register('data.load-files', (a: { names: string[] }): CommandResult => {
      const out: LoadOutcome = { made: [], skipped: [], issues: [] };
      let replaced = false;
      for (const name of a.names) {
        const g = groupOf(name);
        if (!g) {
          out.issues.push({
            name,
            code: 'struct.data.unknown-format',
            message: `${name}: Struct* does not read this kind of file.`,
            hint: `Known formats: ${formatList(true)}.`,
          });
        } else if (g.category === 'Sessions') {
          replaced = true;
          out.made.push(this.#made('1CBS'), this.#made('4HHB'));
        } else {
          const label = stemOf(name);
          if (this.structures.value.some((s) => s.label === label)) out.skipped.push(label);
          else out.made.push(this.#made(label));
        }
      }
      if (!out.made.length && out.issues.length) {
        const i = out.issues[0];
        return { ok: false, class: 'invalid', message: i.message, hint: i.hint, detail: { code: i.code } };
      }
      if (replaced) this.structures.set(out.made);
      else if (out.made.length) this.structures.set([...this.structures.value, ...out.made]);
      out.replaced = replaced;
      return { ok: true, changed: out.made.length > 0, value: out };
    });
    p.register('session.clear', () => {
      if (this.structures.value.length === 0) return { ok: true, changed: false } satisfies CommandResult;
      this.structures.set([]);
      return { ok: true, changed: true } satisfies CommandResult;
    });
    p.register('history.undo', () => {
      if (!this.#cleared)
        return { ok: false, class: 'unavailable', message: 'Nothing to undo.' } satisfies CommandResult;
      this.structures.set(this.#cleared);
      this.#cleared = undefined;
      this.setStageEmpty(false);
      return { ok: true, changed: true } satisfies CommandResult;
    });
    p.register('files.pick', () => ({ ok: true, changed: false }));
  }

  /** The values of a form change: the field check it showed no longer applies. */
  setValues(id: string, values: Record<string, any>) {
    const a = this.action(id);
    a.values.set(values);
    if (a.invalid.value) a.invalid.set(undefined);
  }

  parseIds(text: string): string[] {
    return text
      .split(/[\s,]+/)
      .map((s) => s.trim())
      .filter(Boolean);
  }

  /** An action's footer: a wait (a task past the delay, with Cancel), then the command answers (the fake's are synchronous). */
  run(id: string, origin: 'person' | 'url' = 'person') {
    const a = this.action(id);
    if (a.busy.value) return;
    const v = a.values.value;
    a.invalid.set(undefined);
    let args: Record<string, any> = v;
    let label = `${a.def.title}`;
    if (a.def.command === 'data.load-entry') {
      const ids = this.parseIds(String(v.ids ?? ''));
      if (!ids.length) {
        // A check on what is typed, before anything runs: at the field (B9).
        a.invalid.set({ message: 'Enter an entry id.', hint: 'For example 1cbs, or several: 1cbs 4hhb.' });
        return;
      }
      args = { source: v.source, ids, assembly: v.options?.assembly || undefined, preset: v.options?.preset };
      label = `Loading ${ids.map((i) => i.toUpperCase()).join(', ')}`;
    }
    this.#cancelled = false;
    a.busy.set(true);
    let end = () => {};
    const show = this.#later(() => {
      end = this.task(`home-${id}`, label, () => {
        this.#cancelled = true;
      });
    }, TaskShowMs);
    const done = this.#later(() => finish(), LoadMs);
    const poll = setInterval(() => {
      if (this.#cancelled) finish();
    }, 100);
    this.#timers.add(poll as unknown as ReturnType<typeof setTimeout>);
    const finish = () => {
      clearInterval(poll);
      clearTimeout(show);
      clearTimeout(done);
      end();
      a.busy.set(false);
      const res = this.plugin.commands.run(a.def.command, args);
      if (!res.ok) {
        if (res.class === 'aborted') this.say('Cancelled. Nothing was loaded.', 'info');
        else this.#failed(id, origin, res);
        return;
      }
      const out = res.value as LoadOutcome;
      if (a.def.command === 'zenodo.list' || a.def.command === 'session.remote.list') {
        this.say(`${a.def.title}: 3 found. The list is not drawn in this mock.`, 'info');
        return;
      }
      this.#announce(out, origin);
    };
  }

  /** The toast for a load's outcome (a finished action), and the Scene view after a person's load (F-HOME-3). */
  #announce(out: LoadOutcome, origin: 'person' | 'url' | 'file') {
    const issue = out.issues[0];
    if (out.made.length) {
      const names = out.made.map((s) => s.label).join(', ');
      this.setStageEmpty(false);
      this.say(
        issue
          ? `Loaded ${names}. ${issue.message}`
          : out.replaced
            ? `Opened the session · ${out.made.length} structures`
            : `Loaded ${names} · ${out.made.reduce((a, s) => a + s.atoms, 0).toLocaleString('en-US')} atoms`,
        issue ? 'warning' : 'success',
        issue ? { detail: issue.hint } : undefined,
      );
      if (origin !== 'url') this.onPersonLoad?.();
    } else if (out.skipped.length) {
      // EC-50: said, nothing loaded, no step.
      this.say(
        `${out.skipped.join(', ')} ${out.skipped.length > 1 ? 'are' : 'is'} already loaded. Nothing changed.`,
        'info',
      );
    }
  }

  /** The page opened with ?pdb=<id>: Download structure with origin `url`. */
  openFromUrl(id: string) {
    const a = this.action('download-structure');
    a.values.set({ ...a.values.value, source: 'pdb', ids: id });
    this.run('download-structure', 'url');
  }

  /** Files from the picker or a drop: the dispatcher (formats.md), a lazy owner's extension first (EC-54). */
  openFiles(names: readonly string[]) {
    if (!names.length) return;
    const lazy = names.map(groupOf).find((g) => g?.owner);
    const run = () => {
      const res = this.plugin.commands.run('data.load-files', { names: [...names], origin: 'person' });
      const issue = res.ok ? (res.value as LoadOutcome).issues[0] : { message: res.message, hint: res.hint ?? '' };
      // A file it cannot read: posted to the status line wherever the person is (B9), the formats as its detail;
      // with other files loaded, the load's own message names it (a warning, one message).
      if (res.ok && (res.value as LoadOutcome).made.length) this.#announce(res.value as LoadOutcome, 'file');
      else if (issue) this.say(issue.message, 'error', { detail: issue.hint });
      else if (res.ok) this.#announce(res.value as LoadOutcome, 'file');
    };
    if (lazy) {
      const end = this.task('home-ext', `Loading the ${lazy.owner} extension`);
      this.#later(() => {
        end();
        run();
      }, 1200);
    } else run();
  }

  pickFiles() {
    this.plugin.commands.run('files.pick', {});
    this.openFiles(this.pickedFile.value.split(' + '));
  }

  clear() {
    const before = this.structures.value;
    const res = this.plugin.commands.run('session.clear', {});
    if (res.ok && res.changed) {
      this.#cleared = before;
      this.setStageEmpty(true);
      this.say('Cleared the session', 'info');
      this.offerUndo(() => this.plugin.commands.run('history.undo', {}));
    }
  }
}
