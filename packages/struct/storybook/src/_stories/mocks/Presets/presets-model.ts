/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Presets mock's model (presets.md): the structure's components, the catalog of presets as data (a preset is pure:
// facts in, nodes out), the modes of applying one, the transient preview, saved looks, one undo step per apply. The
// stand-in commands are named as commands.md names them (`structure.apply-preset`, `preset.save-current`,
// `history.undo`). Fake data, no engine; deleted when the built view lands.

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { CommandManager } from '@molstar/ui/commands/manager';
import type { CommandDefinition } from '@molstar/ui/commands/types';
import type { IconName } from '@molstar/ui/components/icon/icon';
import { StatusModel } from '@molstar/ui/status/status-model';
import { type CommandResult, FakeStructPlugin } from '../../support/fake-plugin.js';

export type Look = 'cartoon' | 'ball-and-stick' | 'spacefill' | 'surface' | 'outline';
export type Mode = 'replace' | 'keep-mine' | 'add';

/** One component a preset makes: a query (never a ref), and its representation. */
export interface PresetNode {
  /** What the fake picture draws it as: the polymer, the ligand, a stretch the person made. */
  key: 'polymer' | 'ligand' | 'mine';
  label: string;
  query: string;
  look: Look;
  theme: string;
}

export interface PresetDef {
  id: string;
  title: string;
  /** The menu's grouping (presets.md: Basic, Surfaces, Quality, Extensions). */
  group: string;
  description: string;
  /** An engine preset, wrapped: applies for real, no preview and no dry run (presets.md, wrapped). */
  wrapped?: boolean;
  /** Why it does not apply to this structure: listed greyed with it (EC-253). */
  unavailable?: string;
  /** A look the person saved (a data preset). */
  saved?: boolean;
  nodes: readonly PresetNode[];
}

/** A component of the structure, as the scene holds it. */
export interface Comp {
  id: string;
  key: 'polymer' | 'ligand' | 'mine';
  label: string;
  query: string;
  look: Look;
  theme: string;
  /** `preset:<id>` on what a preset made; none on the person's own (presets.md, Tags). */
  tag?: string;
}

const polymer = (look: Look, theme = 'Chain ID'): PresetNode => ({
  key: 'polymer',
  label: 'Polymer',
  query: 'polymer',
  look,
  theme,
});
const ligand = (look: Look = 'ball-and-stick'): PresetNode => ({
  key: 'ligand',
  label: 'Ligand',
  query: 'ligand',
  look,
  theme: 'Element',
});

export const catalog: readonly PresetDef[] = [
  {
    id: 'auto',
    title: 'Auto',
    group: 'Basic',
    description: 'By size: atomic detail, polymer and ligand, or a cartoon.',
    nodes: [polymer('cartoon'), ligand()],
  },
  {
    id: 'atomic-detail',
    title: 'Atomic detail',
    group: 'Basic',
    description: 'Every atom as ball and stick, carbohydrates as symbols.',
    nodes: [polymer('ball-and-stick', 'Element'), ligand()],
  },
  {
    id: 'polymer-cartoon',
    title: 'Polymer cartoon',
    group: 'Basic',
    description: 'The polymer as a cartoon; nothing else.',
    nodes: [polymer('cartoon')],
  },
  {
    id: 'polymer-and-ligand',
    title: 'Polymer and ligand',
    group: 'Basic',
    description: 'The polymer as a cartoon, ligands as ball and stick.',
    nodes: [polymer('cartoon'), ligand()],
  },
  {
    id: 'molecular-surface',
    title: 'Molecular surface',
    group: 'Surfaces',
    description: 'The solvent-excluded surface of the polymer, ligands inside.',
    nodes: [polymer('surface'), ligand()],
  },
  {
    id: 'illustrative',
    title: 'Illustrative',
    group: 'Quality',
    description: 'Flat colors and outlines.',
    wrapped: true,
    nodes: [polymer('outline'), ligand('outline')],
  },
  {
    id: 'level-of-detail',
    title: 'Level of detail',
    group: 'Quality',
    description: 'Detail by distance, for very large models.',
    wrapped: true,
    unavailable: 'Not a mesoscale model.',
    nodes: [polymer('surface')],
  },
  {
    id: 'ext:anvil-membrane',
    title: 'Membrane',
    group: 'Extensions',
    description: 'Places the membrane (ANVIL).',
    wrapped: true,
    unavailable: 'No transmembrane region found.',
    nodes: [polymer('cartoon', 'Hydrophobicity')],
  },
];

export const lookTitle: Record<Look, string> = {
  cartoon: 'Cartoon',
  'ball-and-stick': 'Ball & stick',
  spacefill: 'Spacefill',
  surface: 'Surface',
  outline: 'Outline',
};

export const lookIcon: Record<Look, IconName> = {
  cartoon: 'cartoon',
  'ball-and-stick': 'ball-and-stick',
  spacefill: 'spacefill',
  surface: 'surface',
  outline: 'cartoon',
};

export const modes: readonly (readonly [Mode, string])[] = [
  ['keep-mine', 'Keep mine'],
  ['replace', 'Replace'],
  ['add', 'Add'],
];

export interface MockOptions {
  /** The structure has a component the person made (Helix 1): the Mode toggle, keep-mine by default. */
  ownComponents?: boolean;
}

/** What the canvas draws over the picture while a pure preset rests on its row. */
export interface PreviewData {
  def: PresetDef;
  mode: Mode;
}

let ids = 0;
const comp = (n: PresetNode, tag?: string): Comp => ({
  id: `c${++ids}`,
  key: n.key,
  label: n.label,
  query: n.query,
  look: n.look,
  theme: n.theme,
  tag,
});

/** What applying a preset makes of the current components, by mode (presets.md, Applying a preset). Pure. */
export function resultOf(def: PresetDef, mode: Mode, current: readonly Comp[]): Comp[] {
  const made = def.nodes.map((n) => comp(n, `preset:${def.id}`));
  if (mode === 'replace') return made;
  if (mode === 'keep-mine') return [...made, ...current.filter((c) => !c.tag)];
  // add: beside what is there; a same-named component gets "(2)".
  const taken = new Set(current.map((c) => c.label));
  return [
    ...current,
    ...made.map((c) => {
      let label = c.label;
      for (let i = 2; taken.has(label); i++) label = `${c.label} (${i})`;
      taken.add(label);
      return { ...c, label };
    }),
  ];
}

interface Step {
  comps: readonly Comp[];
  applied: { id: string; title: string } | undefined;
}

/** The mock: the stand-in plugin, the structure's state and the command menu's manager. */
export class PresetsMock {
  readonly plugin = new FakeStructPlugin({ scene: [] });
  /** The stage's status line: a finished apply or save is a toast (visual-language.md, B9). */
  readonly status = new StatusModel();
  readonly #comps: State<readonly Comp[]>;
  readonly #applied = new State<{ id: string; title: string } | undefined>(undefined);
  readonly #history = new State<readonly Step[]>([]);
  readonly #saved = new State<readonly PresetDef[]>([]);
  readonly #preview = new State<PreviewData | undefined>(undefined);
  /** The command menu open now: its manager and the group it browses (a fresh manager per opening). */
  readonly #menu = new State<{ manager: CommandManager<object>; group?: string; direct?: boolean } | undefined>(
    undefined,
  );

  readonly comps: ReadonlyState<readonly Comp[]>;
  readonly applied: ReadonlyState<{ id: string; title: string } | undefined>;
  readonly canUndo: ReadonlyState<boolean>;
  readonly saved: ReadonlyState<readonly PresetDef[]>;
  readonly preview: ReadonlyState<PreviewData | undefined>;
  readonly menu = this.#menu.asReadonly;
  readonly hasOwn: ReadonlyState<boolean>;

  constructor(readonly options: MockOptions = {}) {
    const start = catalog[0];
    const made = resultOf(start, 'replace', []);
    this.#comps = new State<readonly Comp[]>(
      options.ownComponents
        ? [
            ...made,
            {
              id: `c${++ids}`,
              key: 'mine',
              label: 'Helix 1',
              query: 'A 12–19',
              look: 'spacefill',
              theme: 'Element',
            },
          ]
        : made,
    );
    this.#applied.set({ id: start.id, title: start.title });
    this.comps = this.#comps.asReadonly;
    this.applied = this.#applied.asReadonly;
    this.canUndo = derive(this.#history, (h) => h.length > 0);
    this.saved = this.#saved.asReadonly;
    this.preview = this.#preview.asReadonly;
    this.hasOwn = derive(this.#comps, (c) => c.some((x) => !x.tag));
    this.#register();
  }

  allPresets(): readonly PresetDef[] {
    return [...catalog, ...this.#saved.value];
  }

  def(id: string | undefined): PresetDef | undefined {
    return id ? this.allPresets().find((p) => p.id === id) : undefined;
  }

  /** The manager of one opening of the menu (presets.md: the menu's Preset group reads the registry). */
  #manager(): CommandManager<object> {
    const hasOwn = this.hasOwn.value;
    const manager = new CommandManager<object>({
      context: new State<object>({}).asReadonly,
      formats: { get: () => undefined },
      preview: {
        set: (p) => this.#preview.set(p as PreviewData),
        clear: () => this.#preview.set(undefined),
      },
      // The browse delay: a pure preset previews after the highlight rests this long (presets.md).
      browseDelay: 250,
    });
    manager.registerGroups([
      {
        id: 'preset',
        title: 'Preset',
        icon: 'sparkles',
        // The mode is asked once, only when the structure has components of the person's (EC-252).
        ...(hasOwn ? { shared: { name: 'mode', title: 'Mode', options: modes, default: 'keep-mine' } } : {}),
      },
    ]);
    const throwFailure = (r: CommandResult) => {
      if (!r.ok) throw Object.assign(new Error(r.message), { hint: r.hint });
    };
    const defs: CommandDefinition<object>[] = this.allPresets().map((p) => ({
      id: `structure.apply-preset:${p.id}`,
      title: p.title,
      category: p.saved ? 'Saved' : p.group,
      icon: p.saved ? 'palette' : lookIcon[p.nodes[0].look],
      group: 'preset',
      when: () => p.unavailable ?? true,
      // A pure preset previews on its row after the delay and counts what it would make; a wrapped one does neither.
      ...(p.wrapped
        ? {}
        : {
            preview: (args: Readonly<Record<string, unknown>>): PreviewData => ({
              def: p,
              mode: (args.mode as Mode | undefined) ?? 'replace',
            }),
            count: () => `${p.nodes.length} component${p.nodes.length === 1 ? '' : 's'}`,
          }),
      run: (args) => {
        throwFailure(
          this.plugin.commands.run('structure.apply-preset', {
            target: '@1cbs',
            preset: p.id,
            mode: (args.mode as Mode | undefined) ?? 'replace',
          }),
        );
        return { message: `Applied ${p.title}.`, undoable: true };
      },
    }));
    defs.push({
      id: 'preset.save-current',
      title: 'Save look as preset',
      category: 'Saved',
      icon: 'palette',
      group: 'preset',
      action: 'Save',
      params: () => ({ title: PD.Text('', { label: 'Name' }) }),
      defaults: () => ({ title: 'My look' }),
      run: (args) => {
        throwFailure(this.plugin.commands.run('preset.save-current', { target: '@1cbs', title: String(args.title) }));
        return { message: `Saved ${String(args.title)}.` };
      },
    });
    manager.register(defs);
    return manager;
  }

  /** Opens the command menu at a group (a button for a family of commands), or one command's sentence. */
  openMenu(group: string): void {
    this.#menu.set({ manager: this.#manager(), group });
  }

  openSave(title?: string): void {
    const manager = this.#manager();
    manager.open('preset.save-current', undefined, title === undefined ? undefined : { title });
    this.#menu.set({ manager, direct: true });
  }

  closeMenu(): void {
    this.#menu.set(undefined);
    this.#preview.set(undefined);
  }

  undo(): void {
    this.plugin.commands.run('history.undo');
  }

  #register(): void {
    const plugin = this.plugin;
    const ok = (changed = true): CommandResult => ({ ok: true, changed });
    plugin.register('structure.apply-preset', (a: { target: string; preset: string; mode: Mode }) => {
      const def = this.def(a.preset);
      if (!def) return { ok: false, class: 'not-found', message: `No preset '${a.preset}'.` };
      // EC-253: a preset that does not apply fails `unavailable` with its reason.
      if (def.unavailable) return { ok: false, class: 'unavailable', message: def.unavailable };
      // One transaction with a checkpoint: one commit, one undo step, one history label (presets.md).
      this.#history.set([...this.#history.value, { comps: this.#comps.value, applied: this.#applied.value }]);
      this.#comps.set(resultOf(def, a.mode, this.#comps.value));
      this.#applied.set({ id: def.id, title: def.title });
      this.status.post(`Applied ${def.title}${def.wrapped ? ' (engine preset)' : ''}`, 'success');
      return ok();
    });
    plugin.register('history.undo', () => {
      const h = this.#history.value;
      if (!h.length) return { ok: false, class: 'unavailable', message: 'Nothing to undo.' };
      const last = h[h.length - 1];
      this.#history.set(h.slice(0, -1));
      this.#comps.set(last.comps);
      this.#applied.set(last.applied);
      this.status.post('Undone: preset', 'info');
      return ok();
    });
    plugin.register('preset.save-current', (a: { target: string; title: string }) => {
      const title = a.title.trim();
      if (!title)
        return { ok: false, class: 'invalid', message: 'A saved look needs a name.', hint: 'Type a name for it.' };
      if (this.allPresets().some((p) => p.title.toLowerCase() === title.toLowerCase()))
        return {
          ok: false,
          class: 'invalid',
          message: `A preset called ${title} exists.`,
          hint: 'Pick another name.',
        };
      const comps = this.#comps.value;
      const def: PresetDef = {
        id: `saved:${title.toLowerCase().replace(/\s+/g, '-')}`,
        title,
        group: 'Saved',
        saved: true,
        description: `${comps.length} components: ${comps.map((c) => c.label).join(', ')}.`,
        nodes: comps.map((c) => ({
          key: c.key,
          label: c.label,
          query: c.query,
          look: c.look,
          theme: c.theme,
        })),
      };
      this.#saved.set([...this.#saved.value, def]);
      this.status.post(`Saved ${title} as a preset`, 'success');
      return ok();
    });
  }

  dispose(): void {
    this.#menu.set(undefined);
  }
}
