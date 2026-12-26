/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// How each command is run on the scene of now (plugin › Reporting › Describing, From the text to a run): whole lines, of
// names, chains and refs that are there; where the scene lacks what a command needs, what to add first. Every one is
// run as it is printed in four scenes (`_test/runs.test.ts`).

import { ModelSymmetry } from '@molstar/model/formats/structure/property/symmetry';
import { Unit } from '@molstar/model/model/structure/structure/unit';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import { StructureProperties as P } from '@molstar/model/model/structure/structure/properties';
import type { Structure } from '@molstar/model/model/structure/structure/structure';
import type { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { SIFTSMapping } from '@molstar/model/props/sequence/sifts-mapping';
import { SpacegroupCell } from '@molstar/core/math/geometry';
import { type CommandInfo, neededBy, type RunWords, runLine } from '@molstar/core/util/commands-in-words';
import { inCode } from '@molstar/core/util/line-of-words';
import { namedStructures } from '../models/scene-labels.js';
import { ElementNames } from '@molstar/model/model/structure/model/properties/atomic/types';
import type { AreaEntry } from '@molstar/core/util/areas-in-words';
import type { SceneNode, SceneNodeKind } from '../models/scene-types.js';
import type { StructPlugin, StructPluginInternals } from '../plugin-types.js';
import { ownName, structuresCalled } from '../selection/where.js';

/** What is not there: thrown while a line is made, told instead of it. */
class Lacks {
  /** `by`: what adds it. */
  constructor(
    readonly what: string,
    readonly by?: readonly [id: string, args?: string],
  ) {}
}

/** A name that a text can start with (`1CBS: ligand`) and that reads as nothing else. */
const PlainName = /^[\w.-]*\d[\w.-]*( \(\d+\))?$/;
/** The most residues that are looked at for atoms to name. */
const MaxResidues = 2000;

/** What the scene has, each as it is written in a run; read once, when it is first wanted. */
class SceneNow {
  readonly #memo = new Map<string, unknown>();
  constructor(readonly plugin: StructPlugin) {}

  #once<T>(key: string, make: () => T): T {
    if (!this.#memo.has(key)) this.#memo.set(key, make());
    return this.#memo.get(key) as T;
  }

  get #structures() {
    return this.#once('structures', () => {
      const all = namedStructures(this.plugin.models.scene);
      return all.map((s) => {
        const isPlain =
          !!s.name && s.name.length <= 40 && PlainName.test(s.name) && structuresCalled(s.name, all).length === 1;
        return { ref: s.ref, called: isPlain ? s.name! : ownName(s, all) };
      });
    });
  }

  #structure(n: number) {
    const all = this.#structures;
    if (all[n]) return all[n];
    if (!all.length) throw new Lacks('load a structure', ['data.load-entry', "{ ids: '1cbs' }"]);
    const other = all.some((s) => /^1cbs/i.test(s.called)) ? '1crn' : '1cbs';
    throw new Lacks('load another structure', ['data.load-entry', `{ ids: '${other}' }`]);
  }

  /** The nth structure as a command names it. */
  structure = (n = 0): string => inCode(this.#structure(n).called);

  data(n = 0): Structure | undefined {
    return this.plugin.models.scene.structureData(this.#structure(n).ref);
  }

  /** How many atoms a target has now. */
  #count(target: string): number {
    try {
      return this.plugin.targets.resolve(target).count.atoms;
    } catch {
      return 0;
    }
  }

  /** A text of the nth structure, which says so where there are several. */
  #in(n: number, text: string): string {
    const { called } = this.#structure(n);
    return this.#structures.length > 1 ? `${called}: ${text}` : text;
  }

  /** `word` in the nth structure, or all of it. */
  targetIn(n: number, word: string): string {
    const text = this.#in(n, word);
    return inCode(this.#count(text) ? text : this.#in(n, 'all'));
  }

  /** The first of `words` that has atoms, in the first structure that has it; else all of the first structure. */
  target(...words: string[]): string {
    this.#structure(0);
    return this.#once(`target ${words}`, () => {
      for (const word of words)
        for (let n = 0; n < this.#structures.length; n++) {
          const text = this.#in(n, word === 'chain' ? (this.#chain(n) ?? '') : word);
          if (this.#count(text)) return inCode(text);
        }
      return inCode(this.#in(0, 'all'));
    });
  }

  /** The residues that are named by their number and an atom, of the nth structure's first chains. */
  #residues(n: number) {
    return this.#once(`residues ${n}`, () => {
      const out: { chain: string; number: string; atom: string }[] = [];
      const structure = this.data(n);
      const isLabel = this.plugin.config.targets.numbering === 'label';
      const units = (structure?.units ?? []).filter(Unit.isAtomic).filter((u) => u.conformation.operator.isIdentity);
      const polymers = units.filter((u) => u.polymerElements.length);
      for (const unit of polymers.length ? polymers : units) {
        let last = -1;
        for (let i = 0; i < unit.elements.length; i++) {
          const element = unit.elements[i];
          const l = StructureElement.Location.create(structure!, unit, element);
          const residue = unit.residueIndex[element];
          const atom = P.atom.label_atom_id(l);
          if (residue === last || (polymers.length && atom !== 'CA' && atom !== 'P')) continue;
          last = residue;
          const [chain, seq] = isLabel
            ? [P.chain.label_asym_id(l), P.residue.label_seq_id(l)]
            : [P.chain.auth_asym_id(l), P.residue.auth_seq_id(l)];
          out.push({ chain, number: `${seq}${isLabel ? '' : P.residue.pdbx_PDB_ins_code(l)}`, atom });
          if (out.length >= MaxResidues) return out;
        }
      }
      return out;
    });
  }

  #chain = (n: number): string | undefined => this.#residues(n)[0]?.chain;

  /** `count` atoms far from each other, of the nth structure; `isBare`: with no name of it. */
  atoms(count: number, n = 0, isBare = false): string[] {
    this.#structure(n);
    return this.#once(`atoms ${count} ${n} ${isBare}`, () => {
      const chain = this.#chain(n);
      const all = this.#residues(n).filter((r) => r.chain === chain);
      const out: string[] = [];
      const step = Math.max(1, Math.floor(all.length / (count + 1)));
      for (let i = step; i < all.length && out.length < count; i += step) {
        const { chain: c, number, atom } = all[i];
        const text = `${c}:${number}.${atom}`;
        if (this.#count(this.#in(n, text))) out.push(inCode(isBare ? text : this.#in(n, text)));
      }
      if (out.length < count) throw new Lacks(`load a structure with ${count} residues of a polymer`);
      return out;
    });
  }

  /** A stretch of a chain: `A:45-60`. */
  stretch(): string {
    this.#structure(0);
    return this.#once('stretch', () => {
      const chain = this.#chain(0);
      const all = this.#residues(0).filter((r) => r.chain === chain && /^\d+$/.test(r.number));
      const [from, to] = [all[Math.floor(all.length / 3)], all[Math.floor(all.length / 2)]];
      return this.target(
        ...(from && +to.number > +from.number ? [`${chain}:${from.number}-${to.number}`] : []),
        'chain',
      );
    });
  }

  /** The first structure that `is`; below 0: none. */
  which = (is: (ref: string) => boolean): number => this.#structures.findIndex((s) => is(s.ref));

  /** A unit cell that is drawn. */
  cell(): string | undefined {
    const { cells } = (this.plugin as StructPluginInternals).host.engine.state.data;
    for (const [ref, c] of cells) if (c.transform.transformer.id === 'ms-plugin.model-unitcell-3d') return ref;
    return undefined;
  }

  /** What hides all but the first chain of the first structure; none: there is nothing else. */
  allButChain(): { readonly chain: string; readonly target: string } | undefined {
    const chain = this.#structures.length ? this.#chain(0) : undefined;
    if (chain === undefined || !/^\w+$/.test(chain)) return undefined;
    // (a ligand and a water have a chain's name too)
    const hasMore = this.#count(this.#in(0, `chain ${chain} and not polymer`)) > 0;
    const target = this.#in(0, hasMore ? `not (chain ${chain} and polymer)` : `not chain ${chain}`);
    return this.#count(target) ? { chain, target: inCode(target) } : undefined;
  }

  isOneLigand(n: number): boolean {
    try {
      return this.plugin.targets.resolve(this.#in(n, 'ligand')).count.residues === 1;
    } catch {
      return false;
    }
  }

  /** The nth node of one of `kinds`, wherever in the scene it is. */
  find(kinds: readonly SceneNodeKind[], n = 0): SceneNode | undefined {
    const found: SceneNode[] = [];
    const { scene } = this.plugin.models;
    const visit = (nodes: readonly SceneNode[]) => {
      for (const node of nodes) {
        if (found.length > n) return;
        if (kinds.includes(node.kind) && node.state === 'ok') found.push(node);
        visit(scene.children(node.id).value);
      }
    };
    visit(scene.roots.value);
    return found[n];
  }

  /** The ref of a node of one of `kinds`; none: what adds one. */
  node(kinds: SceneNodeKind | readonly SceneNodeKind[], lacks: () => Lacks): string {
    const node = this.find(typeof kinds === 'string' ? [kinds] : kinds);
    if (!node) throw lacks();
    return inCode(node.id);
  }
}

type Make = string | ((now: SceneNow) => string | undefined);

/** The ref of a component, a representation, … or what adds one. */
const component = (now: SceneNow) => {
  now.structure();
  return now.node(
    'component',
    () => new Lacks('add a component', ['component.add', `{ target: ${now.target('chain')} }`]),
  );
};
const representation = (now: SceneNow) => {
  now.structure();
  return now.node(
    'representation',
    () => new Lacks('show something', ['representation.set', `{ target: ${now.target('polymer')}, type: 'cartoon' }`]),
  );
};
const distance = (now: SceneNow) => {
  const [a, b] = now.atoms(2);
  return `{ a: ${a}, b: ${b} }`;
};
const measurement = (now: SceneNow) =>
  now.node('measurement', () => new Lacks('measure something', ['measurement.add-distance', distance(now)]));

const Density = "{ source: 'pdb-xray', id: '1cbs', isoLevel: { value: 1.5, unit: 'sigma' } }";
const noVolume = () => new Lacks('load a volume', ['data.load-volume', Density]);
const volume = (now: SceneNow) => now.node('volume', noVolume);
const isosurface = (now: SceneNow) => now.node('volume-representation', noVolume);
const particles = (now: SceneNow) =>
  now.node('particles', () => new Lacks('load a list of particles (a STAR or a Dynamo file, by data.load-url)'));
const particlesDrawn = (now: SceneNow) =>
  now.node(
    'particles-representation',
    () => new Lacks('load a list of particles (a STAR or a Dynamo file, by data.load-url)'),
  );
const shape = (now: SceneNow) =>
  now.node('shape', () => new Lacks("load a shape (a file of the format 'ply', by data.load-url)"));

const cut = (now: SceneNow) => {
  now.structure();
  const { plugin } = now;
  const first = plugin.models.clipping?.cuts.value[0];
  if (!first) throw new Lacks('add a cut', ['clipping.add']);
  return inCode(first.ref);
};
const savePreset = (now: SceneNow) => `{ target: ${component(now)}, title: 'Mine' }`;
const step = ({ plugin }: SceneNow) => {
  const first = plugin.models.snapshots?.steps.value[0];
  if (!first) throw new Lacks('add a step', ['snapshot.add', "{ title: 'Overview' }"]);
  return inCode(first.key);
};
const layer = (now: SceneNow) => {
  now.structure();
  const { looks, scene } = now.plugin.models;
  for (const { id } of scene.roots.value) {
    const [first] = looks?.layers(id).value ?? [];
    if (first) return inCode(first.ref);
  }
  throw new Lacks('style a part', [
    'representation.add-layer',
    `{ target: ${now.target('chain')}, kind: 'color', value: 'red' }`,
  ]);
};
const saveNamed = (now: SceneNow) => `{ name: 'Mine', target: ${now.stretch()} }`;
const named = (now: SceneNow) => {
  const first = now.plugin.models.selection?.named.value[0];
  if (!first) throw new Lacks('save one', ['selection.save-named', saveNamed(now)]);
  return inCode(first.name);
};
/** The first structure, where its file has a cell. */
const crystal = (now: SceneNow) => {
  now.structure();
  const model = now.data()?.models[0];
  const symmetry = model && ModelSymmetry.Provider.get(model);
  if (!symmetry || SpacegroupCell.isZero(symmetry.spacegroup.cell))
    throw new Lacks('load a structure of a crystal alone', ['data.load-entry', "{ ids: '1cbs' }"]);
  return now.structure();
};
const assembly = (now: SceneNow) => {
  const model = now.data()?.models[0];
  return inCode((model && ModelSymmetry.Provider.get(model)?.assemblies[0]?.id) ?? 'model');
};
const picked = (now: SceneNow) => {
  const target = now.target('ligand', 'chain');
  return new Lacks('select something', ['selection.add', `{ target: ${target} }`]);
};
const frames = (now: SceneNow) => {
  now.structure();
  const n = now.which((ref) => (now.plugin.models.frames?.of(ref).value.frames ?? 1) > 1);
  if (n < 0) throw new Lacks('load a structure of several models, or a trajectory by data.load-trajectory');
  return now.structure(n);
};
/** A property that applies to the first structure (what `structure.list-properties` lists). */
const property = (now: SceneNow) => {
  now.structure();
  const { customStructureProperties: all } = (now.plugin as StructPluginInternals).host.engine;
  const { autoAttach } = all.getParams(now.data());
  const [first] = (autoAttach as PD.MultiSelect<string> | undefined)?.options ?? [];
  if (!first) throw new Lacks('add an extension that brings a property of structures');
  return inCode(first[0]);
};
const both = (now: SceneNow) => `[${now.structure(0)}, ${now.structure(1)}]`;
const behavior = ({ plugin }: SceneNow) => {
  const first = plugin.behaviors.list()[0];
  if (!first) throw new Lacks('register a behavior');
  return inCode(first.id);
};
const Atom = "'HETATM    1  O   HOH A   1       0.000   0.000   0.000  1.00  0.00           O'";
const Crambin = "url: 'https://files.rcsb.org/download/1CRN.cif', format: 'mmcif'";
const Moved = '[1,0,0,0, 0,1,0,0, 0,0,1,0, 10,0,0,1]';
/** What only a host has, or a file of the reader's own. */
const lacks = (what: string) => (): never => {
  throw new Lacks(what);
};

/** The arguments of a run of each command, by its id: values that are there. What is not here is made of its arguments. */
export const Runs: Readonly<Record<string, Make>> = {
  'data.load-entry': "{ ids: '1cbs' }",
  'data.load-url': `{ ${Crambin} }`,
  'data.load-data': `{ data: ${Atom}, format: 'pdb' }`,
  'data.load-files': `{ files: [{ name: 'water.pdb', bytes: new TextEncoder().encode(${Atom}) }] }`,
  'data.load-volume': Density,
  'volume.set-isovalue': (now) => `{ ref: ${volume(now)}, value: 2, unit: 'sigma' }`,
  'representation.set': (now) =>
    `{ target: ${now.target('polymer')}, type: 'molecular-surface', params: { alpha: 0.5 } }`,
  'representation.color': (now) => `{ target: ${now.target('ligand', 'chain')}, color: 'red' }`,
  'representation.color-by': (now) => `{ target: ${now.target('polymer')}, theme: 'chain-id' }`,
  'representation.hide': (now) => `{ target: ${now.target('water', 'ligand', 'chain')} }`,
  'representation.show': (now) => `{ target: ${now.target('water', 'ligand', 'chain')} }`,
  'representation.add-layer': (now) => `{ target: ${now.target('chain')}, kind: 'transparency', value: 0.5 }`,
  'component.add': (now) => `{ target: ${now.stretch()}, label: 'Loop' }`,
  'camera.frame': (now) => `{ target: ${now.target('ligand', 'chain')} }`,
  'canvas.set': '{ look: { background: { color: 0x000000 } } }',
  'canvas.set-shown-background': "{ color: '#000000' }",
  'canvas.set-shown-look': "{ background: '#000000' }",
  'camera.spin': '{ on: true }',
  'export.image': "{ size: { width: 1600, height: 900 }, format: 'png' }",
  'focus.set': (now) =>
    `{ target: ${now.target(
      'ligand',
      now
        .atoms(1, 0, true)[0]
        .slice(1, -1)
        .replace(/\.\w+$/, ''),
    )} }`,
  'selection.set': (now) => `{ target: ${now.stretch()} }`,
  'measurement.add-distance': distance,
  'measurement.add-angle': (now) => {
    const [a, b, c] = now.atoms(3);
    return `{ a: ${a}, b: ${b}, c: ${c} }`;
  },
  'measurement.add-dihedral': (now) => {
    const [a, b, c, d] = now.atoms(4);
    return `{ a: ${a}, b: ${b}, c: ${c}, d: ${d} }`;
  },
  'measurement.add': (now) => `{ kind: 'distance', targets: [${now.atoms(2).join(', ')}] }`,
  'measurement.add-label': (now) => `{ target: ${now.target('ligand', 'chain')} }`,
  'measurement.add-orientation': (now) => `{ target: ${now.target('ligand', 'chain')} }`,
  'measurement.add-plane': (now) => `{ target: ${now.target('ligand', 'chain')} }`,
  'superposition.by-chains': (now) => `{ structures: ${both(now)} }`,
  'superposition.by-tm-align': (now) => `{ reference: ${now.structure(0)}, structures: [${now.structure(1)}] }`,
  'sequence.show': (now) => `{ structure: ${now.structure()} }`,
  'structure.show-unit-cell': (now) => `{ structure: ${crystal(now)} }`,
  'structure.set-assembly': (now) => `{ structure: ${now.structure()}, assembly: ${assembly(now)} }`,
  'structure.apply-preset': (now) => (now.structure(), "{ preset: 'polymer-cartoon' }"),
  'structure.set-symmetry': (now) =>
    `{ structure: ${crystal(now)}, symmetry: 'symmetry-mates', params: { radius: 5 } }`,
  'structure.set-model': (now) => `{ structure: ${now.structure()}, model: 0 }`,
  'structure.transform': (now) => `{ structure: ${now.structure()}, matrix: ${Moved} }`,
  'structure.compute-properties': (now) => `{ structure: ${now.structure()}, properties: [${property(now)}] }`,
  'contents.set-visibility': (now) => `{ structure: ${now.structure()}, target: 'polymer', visible: false }`,
  'move.nudge': (now) => `{ ref: ${now.structure()}, by: [10, 0, 0] }`,
  'move.set': (now) => `{ ref: ${now.structure()}, position: [10, 0, 0] }`,
  'component.transform': (now) => `{ ref: ${component(now)}, matrix: ${Moved} }`,
  'component.modify': (now) => `{ ref: ${component(now)}, by: 'union', target: ${now.target('ligand', 'chain')} }`,
  'component.rename': (now) => `{ ref: ${component(now)}, label: 'Mine' }`,
  'component.set-visibility': (now) => `{ ref: ${component(now)}, visible: false }`,
  'representation.set-visibility': (now) => `{ ref: ${representation(now)}, visible: false }`,
  'representation.update': (now) => `{ ref: ${representation(now)}, path: 'type.params.alpha', value: 0.5 }`,
  'representation.update-layer': (now) => `{ ref: ${layer(now)}, value: 'clear' }`,
  'representation.move-layer': (now) => `{ ref: ${layer(now)}, to: 0 }`,
  'representation.remove-layer': (now) => `{ ref: ${layer(now)} }`,
  'representation.set-palette': (now) => (representation(now), "{ palette: 'colorblind' }"),
  'scene.set-visibility': (now) => `{ node: ${now.structure()}, visible: false }`,
  'scene.read-node': (now) => `{ node: ${component(now)} }`,
  'scene.pick': '{ point: [200, 150] }',
  'behavior.params': (now) => `{ id: ${behavior(now)} }`,
  'behavior.update': ({ plugin }) => {
    const one = plugin.behaviors.list().find((b) => Object.values(b.params).some((v) => typeof v === 'boolean'));
    const [name, value] = Object.entries(one?.params ?? {}).find(([, v]) => typeof v === 'boolean') ?? [];
    if (!one || !name) throw new Lacks('register a behavior that has params');
    return `{ id: ${inCode(one.id)}, params: { ${name}: ${!value} } }`;
  },
  'behavior.set-enabled': (now) => `{ id: ${behavior(now)}, on: true }`,
  'behavior.unregister': (now) => `{ id: ${behavior(now)} }`,
  'behavior.register':
    "{ behavior: { id: 'mine.hello', label: 'Hello', params: {}, triggers: [], register: () => ({ dispose() {} }) } }",
  'settings.get': "{ area: 'device' }",
  'settings.set': "{ area: 'device', values: {} }",
  'storage.forget': "{ store: 'settings' }",
  'storage.clear': '{ confirm: true }',
  'camera.set': '{ camera: { position: [0, 0, 100], target: [0, 0, 0], up: [0, 1, 0] } }',
  'camera.save-view': "{ name: 'Front' }",
  'camera.set-projection': "{ projection: 'orthographic' }",
  'selection.move-addition': (now) => {
    if (!now.plugin.models.selection?.additions.value.length) throw picked(now);
    return '{ index: 0, to: 0 }';
  },
  'selection.remove-addition': (now) => {
    if (!now.plugin.models.selection?.additions.value.length) throw picked(now);
    return '{ index: 0 }';
  },
  'selection.restore': (now) => {
    const { selection } = now.plugin.models;
    if (!selection?.previous.value.length)
      throw selection?.hasAtoms ? new Lacks('leave the selection', ['selection.clear']) : picked(now);
    return '{ index: 0 }';
  },
  'selection.set-granularity': "{ level: 'chain' }",
  'selection.save-named': saveNamed,
  'selection.apply-named': (now) => `{ name: ${named(now)} }`,
  'selection.remove-named': (now) => `{ name: ${named(now)} }`,
  'tool.set': (now) => (now.structure(), "{ tool: 'measure', args: { kind: 'distance' } }"),
  'measurement.set-options': '{ values: { textColor: 0xff0000 } }',
  'measurement.set-visibility': (now) => `{ ref: ${measurement(now)}, visible: false }`,
  'measurement.remove': (now) => `{ ref: ${measurement(now)} }`,
  'session.open': lacks('have the file of a session: { file } is a File that a person chose'),
  'snapshot.set-duration': '{ ms: 2000 }',
  'snapshot.rename': (now) => `{ key: ${step(now)}, title: 'Overview' }`,
  'snapshot.set-key': (now) => `{ key: ${step(now)}, to: 'overview' }`,
  'snapshot.set-description': (now) => `{ key: ${step(now)}, description: 'The whole protein' }`,
  'snapshot.set-transition': (now) => `{ key: ${step(now)}, transition: null }`,
  'snapshot.move': (now) => `{ key: ${step(now)}, to: 0 }`,
  'snapshot.set-image': (now) => `{ key: ${step(now)}, image: '' }`,
  'preset.save-current': savePreset,
  'preset.remove-saved': (now) => {
    const mine = now.plugin.models.presets?.saved.value.find((p) => p.saved === 'person');
    if (!mine) throw new Lacks('save one', ['preset.save-current', savePreset(now)]);
    return `{ id: ${inCode(mine.id)} }`;
  },
  'annotation.apply': lacks("have an annotation: annotation.list lists a structure's"),
  'look.set': '{ values: { ignoreLight: true } }',
  'data.load-trajectory': lacks(
    'have two files, a model and its coordinates: { model: { url, format }, coordinates: { url, format } }',
  ),
  'data.add-trajectory': lacks('load a model and coordinates, each by data.load-url'),
  'data.load-mvs': "{ url: 'https://raw.githubusercontent.com/molstar/molstar/master/examples/mvs/1cbs.mvsj' }",
  'data.load-svs': lacks('have a SeqViewSpec: its address in { url }, or its text in { data }'),
  'data.download': "{ url: 'https://files.rcsb.org/download/1CRN.cif' }",
  'volume.set-visibility': (now) => `{ ref: ${volume(now)}, visible: false }`,
  'volume.add-representation': (now) => `{ volume: ${volume(now)}, type: 'isosurface' }`,
  'volume.set-representation': (now) => `{ ref: ${isosurface(now)}, path: 'type.params.alpha', value: 0.5 }`,
  'volume.color-from': (now) => `{ ref: ${isosurface(now)}, source: ${volume(now)} }`,
  'volume.set-streaming': (now) => `{ structure: ${now.structure()}, on: true }`,
  'shape.set-visibility': (now) => `{ ref: ${shape(now)}, visible: false }`,
  'shape.update': (now) => `{ ref: ${shape(now)}, params: { alpha: 0.5 } }`,
  'shape.transform': (now) => `{ ref: ${shape(now)}, matrix: ${Moved} }`,
  'particles.add-representation': (now) => `{ list: ${particles(now)}, type: 'spacefill' }`,
  'particles.set-representation': (now) => `{ ref: ${particlesDrawn(now)}, path: 'type.params.alpha', value: 0.5 }`,
  'sequence.edit': lacks("edit the sequence in its panel, which runs this with the edit's own number"),
  'highlight.set': (now) => `{ target: ${now.target('ligand', 'chain')} }`,
  'highlight.mark': (now) => `{ target: ${now.target('ligand', 'chain')} }`,
  'clipping.update': (now) => `{ ref: ${cut(now)}, params: { position: [0, 0, 5] } }`,
  'clipping.apply': (now) => `{ ref: ${cut(now)}, representations: [${representation(now)}], on: true }`,
  'superposition.by-database': (now) => {
    const pair = both(now);
    const isMapped = (n: number) => now.data(n)?.models.some((m) => SIFTSMapping.Provider.isApplicable(m));
    if (!isMapped(0) || !isMapped(1))
      throw new Lacks("load two structures that have a UniProt mapping (PDBe's updated files have)");
    return `{ structures: ${pair} }`;
  },
  'superposition.by-ligands': (now) => {
    const pair = both(now);
    if (![0, 1].every((n) => now.isOneLigand(n))) throw new Lacks('load two structures that have one ligand each');
    return `{ structures: ${pair}, targets: { ${now.structure(0)}: 'ligand', ${now.structure(1)}: 'ligand' } }`;
  },
  'superposition.measure': (now) => `{ by: 'tm-align', structures: ${both(now)} }`,
  'superposition.by-atoms': (now) => {
    const pairs = [0, 1].map((n) => `${now.structure(n)}: [${now.atoms(4, n, true).join(', ')}]`);
    return `{ atoms: { ${pairs.join(', ')} } }`;
  },
  'state.apply': (now) =>
    `{ parent: ${now.node('structure', () => new Lacks('load a structure'))}, transformer: 'ms-plugin.structure-component' }`,
  'selection.add': (now) => `{ target: ${now.target('ligand', 'chain')} }`,
  'selection.remove': (now) => `{ target: ${now.target('ligand', 'chain')} }`,
  'selection.toggle': (now) => `{ target: ${now.target('ligand', 'chain')} }`,
  'selection.extend': (now) => `{ target: ${now.target('ligand', 'chain')} }`,
  'measurement.pick': (now) => `{ target: ${now.atoms(1)[0]} }`,
  'tool.pick': (now) => `{ target: ${now.atoms(1)[0]} }`,
  'snapshot.edit-transition': (now) => {
    const moving = now.plugin.models.snapshots?.steps.value.find((s) => s.transition);
    if (!moving) throw new Lacks('add a frame to a step', ['snapshot.add-frame', `{ key: ${step(now)} }`]);
    return `{ key: ${inCode(moving.key)}, loop: true }`;
  },
  'snapshot.clear': (now) => (step(now), '{ confirm: true }'),
  'session.clear': '{ confirm: true }',
  'audio.play': lacks('have an audio file, its address in { src }'),
  'audio.open': lacks('have an audio file, its address in { src }'),
  'data.run-action': lacks("choose an action: state.applicable { parent: 'root' } lists them"),
  'state.run-action': lacks('choose an action: state.applicable { parent } lists those of a node'),
  'structure.update-unit-cell': (now) => {
    now.structure();
    const cell = now.cell();
    if (!cell) throw new Lacks('show one', ['structure.show-unit-cell', `{ structure: ${crystal(now)} }`]);
    return `{ ref: ${inCode(cell)}, path: 'cellColor', value: 0xff0000 }`;
  },
  'trajectory.get': (now) => (now.structure(), undefined),
  'trajectory.play': (now) => `{ structure: ${frames(now)} }`,
  'trajectory.set-frame': (now) => `{ structure: ${frames(now)}, frame: 1 }`,
  'trajectory.set-periodic': (now) => {
    now.structure();
    const n = now.which((ref) => !!now.plugin.models.frames?.of(ref).value.periodic);
    if (n < 0) throw new Lacks('load a trajectory with a periodic box, by data.load-trajectory');
    return `{ structure: ${now.structure(n)}, on: true }`;
  },
  'volume.boxify-streaming': (now) => {
    if (!now.find(['density']))
      throw new Lacks('stream a density around the selection', [
        'volume.set-streaming',
        `{ structure: ${now.structure()}, on: true, view: 'selection' }`,
      ]);
    return `{ structure: ${now.structure()} }`;
  },
  'sequence.set-chains': (now) => (now.structure(), "{ chains: 'all' }"),
  'sequence.set-kinds': (now) => (now.structure(), "{ kinds: ['ligands', 'ions'] }"),
  'sequence.set-everything': (now) => (now.structure(), '{ on: true }'),
  'sequence.set-tracks': (now) => (now.structure(), "{ tracks: ['ruler', 'letters'] }"),
  'sequence.set-colors': (now) => (now.structure(), undefined),
  'sequence.add-track': (now) => (now.structure(), "{ track: 'secondary' }"),
  'sequence.remove-track': (now) => (now.structure(), "{ track: 'secondary' }"),
  'focus.toggle': (now) => `{ target: ${now.target('ligand', 'chain')} }`,
  'move.closest': (now) => `{ target: ${now.target('ligand', 'chain')} }`,
  'hover.set': (now) => `{ target: ${now.target('ligand', 'chain')} }`,
  'state.set-visibility': (now) => `{ selector: ${component(now)}, visible: false }`,
};

/** The one a command's `ref` is of, by its area. */
const RefOf: Readonly<Record<string, (now: SceneNow) => string>> = {
  component,
  representation,
  measurement,
  volume,
  particles,
  shape,
  clipping: cut,
  move: (now) => now.structure(),
  scene: component,
  state: component,
};

function valueOf(
  c: CommandInfo,
  { name, format }: CommandInfo['arguments'][number],
  now: SceneNow,
): string | undefined {
  if (format === 'structure') return now.structure();
  if (format === 'target') return now.target('ligand', 'chain');
  if (format === 'node' || name === 'ref') return RefOf[c.id.split('.')[0]]?.(now);
  return c.id.startsWith('snapshot.') && name === 'key' ? step(now) : undefined;
}

/** How each command is run now, by the scene that is there. `run`: what runs one, as who asks writes it. */
export function runsNow(plugin: StructPlugin, run: string): (c: CommandInfo) => RunWords | undefined {
  const now = new SceneNow(plugin);
  return (c) => {
    try {
      if (Object.hasOwn(Runs, c.id)) {
        const make = Runs[c.id];
        return { args: typeof make === 'string' ? make : make(now) };
      }
      const given = neededBy(c).map((a) => [a.name, valueOf(c, a, now)] as const);
      if (given.some(([, v]) => v === undefined)) return undefined;
      return given.length ? { args: `{ ${given.map(([name, v]) => `${name}: ${v}`).join(', ')} }` } : {};
    } catch (e) {
      if (!(e instanceof Lacks)) throw e;
      const { what, by } = e;
      return {
        first: by && plugin.commands.get(by[0]) ? `${what}: ${runLine(run, ...(by as [string, string?]))}` : what,
      };
    }
  };
}

/** The polymer that a representation or a theme is tried on, as a run names it: of the first structure that it `applies` to. */
export function onPolymer(plugin: StructPlugin, applies: (structure: string) => boolean = () => true) {
  const now = new SceneNow(plugin);
  const n = now.which(applies);
  return n < 0 ? undefined : now.targetIn(n, 'polymer');
}

/** What leaves a chain alone, on the scene of now: the line, or how it is said. `run`: as who asks writes it. */
export function chainAlone(plugin: StructPlugin, run: string): string {
  const all = plugin.targets.defaultLanguage === 'pymol' ? new SceneNow(plugin).allButChain() : undefined;
  return all
    ? `to leave the polymer of chain ${all.chain} alone: ${runLine(run, 'representation.hide', `{ target: ${all.target} }`)}`
    : "'not (chain A and polymer)' leaves the polymer of chain A alone: its ligands and its water have its name too";
}

/** The first element that is asked for by its name, as a place: `zinc` is `{ type_symbol: 'ZN' }`; its line where it is here. */
export function elementAsked(plugin: StructPlugin, asked: string, run: string): AreaEntry[] {
  const words = new Set(
    asked
      .slice(0, 80)
      .toLowerCase()
      .match(/[a-z]+/g),
  );
  const [symbol, name] =
    Object.entries(ElementNames).find(([, n]) => words.has(n.toLowerCase()) || words.has(`${n.toLowerCase()}s`)) ?? [];
  // (hydrogens have a word of their own)
  if (!symbol || !name || symbol === 'H') return [];
  const place = `{ type_symbol: ${inCode(symbol)} }`;
  let count = 0;
  try {
    count = plugin.targets.resolve({ type_symbol: symbol }).count.atoms;
  } catch {
    // (nothing is loaded)
  }
  const line =
    count && plugin.commands.get('focus.set')
      ? `Run: ${runLine(run, 'focus.set', `{ target: ${place} }`)}`
      : `Not here: nothing loaded has ${name.toLowerCase()}`;
  const about = `the ${name.toLowerCase()} atoms, a target: ${place}`;
  return [{ name: name.toLowerCase(), about, more: [line] }];
}
