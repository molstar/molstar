/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The retired Scene mock's parts that the mocks not yet replaced still use (Particles, Sequence, State tree, Volume,
// Model Archive); they go with the last of them. The built view is `Viewer/Scene`.
//
// The Scene mock's plugin (the fake with the stand-in commands `commands.md` and `presets.md` name) and the context
// its views share: the scene's nodes, one node as a state, the picked row, the tree's view state.

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { type CommandResult, FakeStructPlugin, type SceneNode, themeLabel, typeLabel } from '../fake-plugin.js';
import { themes, type ThemeProvider } from './data.js';
import { registerLook } from './toolbar.js';

export interface Preset {
  id: string;
  title: string;
  group: string;
  description: string;
  /** Not a pure preset: no hover preview, applies on click (presets.md, the engine's presets, wrapped). */
  wrapped?: boolean;
  /** A reason it does not apply to this structure: listed greyed with it. */
  unavailable?: string;
  /** The representation type it shows the polymer as (the mock's whole effect). */
  type?: string;
}

export const presets: readonly Preset[] = [
  {
    id: 'auto',
    title: 'Auto',
    group: 'Basic',
    description: 'By size: atomic detail, or a polymer cartoon.',
    type: 'cartoon',
  },
  {
    id: 'atomic-detail',
    title: 'Atomic detail',
    group: 'Basic',
    description: 'Every atom, carbohydrates as symbols.',
    type: 'ball-and-stick',
  },
  {
    id: 'polymer-cartoon',
    title: 'Polymer cartoon',
    group: 'Basic',
    description: 'The polymer as a cartoon, ligands in ball & stick.',
    type: 'cartoon',
  },
  {
    id: 'molecular-surface',
    title: 'Molecular surface',
    group: 'Surfaces',
    description: 'The solvent-excluded surface.',
    type: 'molecular-surface',
  },
  {
    id: 'illustrative',
    title: 'Illustrative',
    group: 'Quality',
    description: 'Outlines and flat colors.',
    wrapped: true,
    type: 'cartoon',
  },
  {
    id: 'ext:anvil-membrane',
    title: 'Membrane',
    group: 'Extensions',
    description: 'Places the membrane (ANVIL).',
    wrapped: true,
    unavailable: 'No transmembrane region found.',
  },
];

/** What the mock's panel is given. */
export interface SceneMockOptions {
  scene: SceneNode[];
  /** `viewerSpec.scene.showAllAfter`. */
  showAllAfter?: number;
  /** Nodes open at the start. */
  open?: readonly string[];
  /** Lazy groups already computed at the start. */
  loaded?: readonly string[];
  /** The picked row at the start. */
  picked?: string;
  /** The extension's themes are offered. */
  extensions?: boolean;
  /** The Options fold open at the start. */
  optionsOpen?: boolean;
}

/** The stand-in plugin: the fake and the commands the Scene view runs that it lacks. */
export function scenePlugin(scene: SceneNode[]): FakeStructPlugin {
  const plugin = new FakeStructPlugin({ scene });
  const ok = (changed = true): CommandResult => ({ ok: true, changed });
  const polymerRepr = (structure: string) => {
    const nodes = plugin.models.scene.value;
    const comp = nodes.find(
      (n) => n.parent && nodes.find((p) => p.id === n.parent)?.parent === structure && n.label === 'Polymer',
    );
    return nodes.find((n) => n.kind === 'representation' && n.parent === comp?.id);
  };
  plugin.register('structure.apply-preset', (a: { node: string; preset: string; mode: string }) => {
    const preset = presets.find((p) => p.id === a.preset);
    if (!preset) return { ok: false, class: 'not-found', message: `No preset '${a.preset}'.` };
    if (preset.unavailable) return { ok: false, class: 'unavailable', message: preset.unavailable };
    const repr = polymerRepr(a.node);
    // One command, one undo step: the nested run is the mock's way to change the picture.
    if (repr && preset.type && repr.repr?.type !== preset.type) {
      return plugin.commands.run('representation.set', { node: repr.id, type: preset.type });
    }
    return ok(false);
  });
  plugin.register('structure.preview-preset', () => ok(false));
  plugin.register('view.open', () => ok(false));
  plugin.register('structure.set-assembly', () => ok());
  const standIn = (id: string, what: string) =>
    plugin.register(id, () => ({
      ok: false,
      class: 'unavailable',
      message: `${what}: the fake plugin has no way to write the scene.`,
      hint: 'A design gap of the stand-in, not of the draft.',
    }));
  standIn('scene.remove', 'Remove');
  standIn('component.rename', 'Rename');
  standIn('look.save-as-preset', 'Save look as preset');
  registerLook(plugin);
  return plugin;
}

/** What the views share. */
export class SceneCtx {
  readonly nodes: ReadonlyState<readonly SceneNode[]>;
  readonly picked: ReadonlyState<string | undefined>;
  readonly themes: readonly ThemeProvider[];
  readonly expanded: State<ReadonlySet<string>>;
  readonly loaded: State<ReadonlySet<string>>;
  readonly loading = new State<ReadonlySet<string>>(new Set());
  readonly showAll = new State<ReadonlySet<string>>(new Set());
  readonly query = new State('');
  /** Labels as the rows show them: same names told apart (EC-32). */
  readonly labels: ReadonlyState<ReadonlyMap<string, string>>;
  readonly #byId = new Map<string, ReadonlyState<SceneNode | undefined>>();

  constructor(
    readonly plugin: FakeStructPlugin,
    readonly options: SceneMockOptions,
  ) {
    this.nodes = plugin.models.scene;
    this.themes = themes.filter((t) => !t.ext || options.extensions);
    this.expanded = new State<ReadonlySet<string>>(new Set(options.open ?? []));
    this.loaded = new State<ReadonlySet<string>>(new Set(options.loaded ?? []));
    // The picked row, unless its node is gone (EC-37: its inspector closes).
    this.picked = derive([plugin.models.picked, plugin.models.scene], (p, nodes) =>
      p && nodes.some((n) => n.id === p) ? p : undefined,
    );
    this.labels = derive(this.nodes, (nodes) => {
      const seen = new Map<string, number>();
      const out = new Map<string, string>();
      for (const n of nodes) {
        const key = `${n.parent ?? ''}\u0000${n.label}`;
        const count = (seen.get(key) ?? 0) + 1;
        seen.set(key, count);
        out.set(n.id, count > 1 ? `${n.label} (${count})` : n.label);
      }
      return out;
    });
  }

  get showAllAfter() {
    return this.options.showAllAfter ?? 8;
  }

  node(id: string): ReadonlyState<SceneNode | undefined> {
    let s = this.#byId.get(id);
    if (!s) {
      s = derive(this.nodes, (nodes) => nodes.find((n) => n.id === id));
      this.#byId.set(id, s);
    }
    return s;
  }

  run(id: string, args: unknown = {}) {
    return this.plugin.commands.run(id, args);
  }

  toggle(set: State<ReadonlySet<string>>, id: string, on?: boolean) {
    const next = new Set(set.value);
    if (on ?? !next.has(id)) next.add(id);
    else next.delete(id);
    set.set(next);
  }

  /** Opens or closes a row; a lazy group computes its children on the first open (a Loading row meanwhile, EC-36). */
  setOpen(n: SceneNode, open: boolean) {
    this.toggle(this.expanded, n.id, open);
    if (open && n.lazy && !this.loaded.value.has(n.id) && !this.loading.value.has(n.id)) {
      this.toggle(this.loading, n.id, true);
      setTimeout(() => {
        this.toggle(this.loading, n.id, false);
        this.toggle(this.loaded, n.id, true);
      }, 700);
    }
  }

  /** The second line of a representation's facts, by its current type and theme. */
  facts(n: SceneNode) {
    return n.repr ? `${typeLabel(n.repr.type)} · ${themeLabel(n.repr.theme)}` : (n.facts ?? '');
  }
}
