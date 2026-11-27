/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Scene's tree as data (viewer › Scene › Tree), headless: the rows of `plugin.models.scene` flattened by what is open
// (each structure with its trajectory row, Entities (lazy), Sequence, Components with their representations, Other;
// then Volumes, Particles, Shapes, Measurements, Focus), the first few of a long list and "Show all (N)", a Loading row in a
// lazy group, the search's matches; each row's label, facts, eye, own-look dot and menu, every action a command run as
// the person's. The view draws it (`scene-view.tsx`).

import { derive, listen, type ReadonlyState, State } from '@molstar/core/reactive';
import type { ContextMenuItem } from '@molstar/ui/components/context-menu/context-menu';
import {
  type Ref,
  type SceneNode,
  type SceneNodeKind,
  type StructPlugin,
  type StructResult,
  sceneDisplayLabels,
} from '@molstar/struct-plugin';
import type {} from '@molstar/struct-plugin/default';
import { FocusKey, focusWords, hasFocus, type RecentFocus, SceneFocus } from './scene-focus.js';
import { sequenceOf } from '../sequence/sequence-band.js';
import { followsState, sequenceFacts, TrackLabels, TrackOrder } from '../sequence/sequence-facts.js';
import { GroupIcons, GroupLabels, isEntitiesRow, nodeIcon, SectionLabels, Sections } from './scene-labels.js';

export { GroupLabels, nodeIcon, SectionLabels } from './scene-labels.js';

/** The groups under a structure, in their order. */
export type SceneGroup = 'trajectory' | 'entities' | 'sequence' | 'components' | 'other';
/** The root sections after the structures, in their order. */
export type SceneSection = 'volumes' | 'particles' | 'shapes' | 'measurements' | 'focus';

/** One row of the flat list the tree draws: kept by key, so a row keeps its element (its parts follow the plugin). */
export interface SceneRow {
  readonly type: 'node' | 'group' | 'section' | 'show-all' | 'loading' | 'focus';
  readonly key: string;
  readonly level: number;
  /** It opens (it has children, or may: a lazy group). */
  readonly expandable: boolean;
  /** A node's id and kind (a node row, a match). */
  readonly id?: Ref;
  readonly kind?: SceneNodeKind;
  readonly group?: SceneGroup;
  readonly section?: SceneSection;
  /** The structure a group row is under. */
  readonly structure?: Ref;
  /** Show all: the list's key and its length. */
  readonly list?: string;
  readonly count?: number;
  /** A Focus row (viewer › Scene › Focus): what is focused, the Recent fold, a recent focus. */
  readonly focus?: 'current' | 'recent-fold' | 'recent';
  readonly recent?: RecentFocus;
}

export interface SceneTreeHost {
  readonly plugin: StructPlugin;
  /** Runs a command as the person's (the viewer's `run`). */
  run(id: string, args?: object, options?: { gesture?: string }): Promise<StructResult>;
  /** The first children of a long list shown before Show all (default 8, EC-35). */
  readonly showAllAfter?: number;
}

/** Rows open until the person closes them: a structure, its Components, each component, a section. */
const OpenByDefault = (r: SceneRow) =>
  (r.type === 'section' && r.section !== 'focus') ||
  (r.type === 'group' && r.group === 'components') ||
  (r.type === 'node' && r.level === 0) ||
  (r.type === 'node' && r.kind === 'component');

const sameRow = (a: SceneRow, b: SceneRow) =>
  a.type === b.type &&
  a.level === b.level &&
  a.expandable === b.expandable &&
  a.count === b.count &&
  a.recent?.key === b.recent?.key;

/** The groups a row of which is picked as a node is (its inspector: viewer › Sequence, Trajectory). */
const PickedGroups: readonly SceneGroup[] = ['sequence', 'trajectory'];

/** A picked group row's key (`<structure>/<group>`) read back; undefined for a node's id. */
export function pickedGroup(key: string | undefined): { structure: Ref; group: SceneGroup } | undefined {
  if (!key) return undefined;
  const i = key.lastIndexOf('/');
  const group = key.slice(i + 1) as SceneGroup;
  return i > 0 && PickedGroups.includes(group) ? { structure: key.slice(0, i), group } : undefined;
}

const count = (n: number) => n.toLocaleString('en-US');
const plural = (n: number, one: string, many = `${one}s`) => `${count(n)} ${n === 1 ? one : many}`;

/** The tree's model (viewer › Scene › Tree). */
export class SceneTreeModel {
  readonly #rows = new State<readonly SceneRow[]>([]);
  readonly #expanded = new State<ReadonlySet<string>>(new Set());
  readonly #labels = new State<ReadonlyMap<Ref, string>>(new Map());
  /** The rows the person opened or closed (others take their default). */
  readonly #open = new Map<string, boolean>();
  readonly #showAll = new Set<string>();
  /** What a flatten read: told, the rows are made again (one pass for a burst of changes). */
  readonly #watched = new Map<ReadonlyState<unknown>, () => void>();
  readonly #lists = new Map<string, ReadonlyState<readonly SceneNode[]>>();
  readonly #factStates = new Map<Ref, ReturnType<SceneTreeModel['factsOf']>>();
  /** Whether a structure has frames (the frames model's count past one): a state that moves only when that does. */
  readonly #framed = new Map<Ref, ReadonlyState<boolean>>();
  /** What the flatten in progress read: the rest is let go after it. */
  #touched = new Set<ReadonlyState<unknown>>();
  readonly #kept = new Map<string, SceneRow>();
  /** The list each lazy row (an entity, a chain) came from: such rows are no scene model nodes. */
  readonly #lazyLists = new Map<Ref, ReadonlyState<readonly SceneNode[]>>();
  readonly #lazyNodes = new Map<Ref, ReadonlyState<SceneNode | undefined>>();
  /** The representation types the plugin has (read once from a representation's definition): Add representation. */
  #types: readonly { value: string; label: string }[] = [];
  #typesAsked = false;
  #dirty = false;
  #disposed = false;

  /** The shown rows. */
  readonly rows: ReadonlyState<readonly SceneRow[]> = this.#rows.asReadonly;
  /** The open rows' keys (the chevrons follow it). */
  readonly expanded: ReadonlyState<ReadonlySet<string>> = this.#expanded.asReadonly;
  /** The search's text: non-empty, the rows are its matches (EC-36: what a lazy group computed too). */
  readonly query = new State('');
  /** The search field shows in the toolbar's place. */
  readonly searching = new State(false);
  /** The component whose label is being edited. */
  readonly renaming = new State<Ref | undefined>(undefined);
  /** The picked row: the node the inspector shows. The view's state (per Scene view), never the plugin's. */
  readonly picked: ReadonlyState<Ref | undefined>;
  readonly #picked = new State<Ref | undefined>(undefined);
  #stopPicked?: () => void;
  /** Nothing loaded, or a search with no match: the view's empty states. */
  readonly empty: ReadonlyState<'nothing' | 'no-match' | undefined>;
  /** The focus, with the focus feature (viewer › Scene › Focus). */
  readonly focus: SceneFocus | undefined;

  constructor(readonly host: SceneTreeHost) {
    const { scene } = host.plugin.models;
    this.focus = hasFocus(host.plugin) ? new SceneFocus(host) : undefined;
    this.picked = this.#picked.asReadonly;
    this.empty = derive([scene.roots, this.#rows, this.query], (roots, rows, q) =>
      roots.length === 0 ? 'nothing' : rows.length === 0 && q.trim() ? 'no-match' : undefined,
    );
    this.#flatten();
  }

  get #showAllAfter() {
    return this.host.showAllAfter ?? 8;
  }

  get #scene() {
    return this.host.plugin.models.scene;
  }

  #watch(state: ReadonlyState<unknown>) {
    this.#touched.add(state);
    if (this.#watched.has(state)) return;
    this.#watched.set(
      state,
      listen(state, () => this.#invalidate()),
    );
  }

  #invalidate() {
    if (this.#dirty || this.#disposed) return;
    this.#dirty = true;
    queueMicrotask(() => {
      this.#dirty = false;
      if (!this.#disposed) this.#flatten();
    });
  }

  /** The children list of a node (a group's), its state cached (a lazy group starts on its first read). */
  #children(id: Ref, group?: string): readonly SceneNode[] {
    const key = group ? `${id}\0${group}` : id;
    let list = this.#lists.get(key);
    if (!list) {
      list = this.#scene.children(id, group);
      this.#lists.set(key, list);
    }
    this.#watch(list);
    if (group === 'entities' || this.#lazyLists.has(id)) for (const n of list.value) this.#lazyLists.set(n.id, list);
    return list.value;
  }

  isOpen(row: SceneRow): boolean {
    // Focus opens by itself while something is focused (closed, its entries are not read)
    const focused = row.section === 'focus' && !!this.focus?.current.value;
    return this.#open.get(row.key) ?? (focused || OpenByDefault(row));
  }

  /** Structures whose frames the tree follows (tests: a structure gone is let go). */
  get framedCount(): number {
    return this.#framed.size;
  }

  /** The rows again, now (the view and the tests call it after a change they made). */
  #flatten() {
    this.#touched = new Set();
    const out: SceneRow[] = [];
    const open = new Set<string>();
    const labels = new Map<Ref, string>();
    const scene = this.#scene;
    this.#watch(scene.roots);
    const roots = scene.roots.value;
    const q = this.query.value.trim().toLowerCase();
    const row = (r: SceneRow) => {
      const old = this.#kept.get(r.key);
      const kept = old && sameRow(old, r) ? old : r;
      out.push(kept);
      if (kept.expandable && this.isOpen(kept)) open.add(kept.key);
      return kept.expandable && this.isOpen(kept);
    };
    const name = (list: readonly SceneNode[]) => {
      for (const [id, label] of sceneDisplayLabels(list)) labels.set(id, label);
    };
    /** A list under `key`, its first few unless shown in full, each node and what is under it. */
    const list = (key: string, nodes: readonly SceneNode[], level: number, under: (n: SceneNode) => void) => {
      name(nodes);
      const limit = this.#showAll.has(key) ? nodes.length : this.#showAllAfter;
      for (let i = 0; i < nodes.length && i < limit; i++) under(nodes[i]);
      if (nodes.length > limit)
        row({ type: 'show-all', key: `${key}:all`, level, expandable: false, list: key, count: nodes.length });
    };
    const node = (n: SceneNode, level: number) => {
      if (n.kind === 'representation') this.#askTypes(n.id);
      const kids = n.kind === 'structure' ? [] : this.#children(n.id);
      const expandable = n.kind === 'structure' || kids.length > 0;
      if (!row({ type: 'node', key: n.id, id: n.id, kind: n.kind, level, expandable })) return;
      if (n.kind === 'structure') structure(n, level + 1);
      else list(n.id, kids, level + 1, (c) => node(c, level + 1));
    };
    const group = (structure: Ref, g: SceneGroup, level: number, expandable: boolean) =>
      row({ type: 'group', key: `${structure}/${g}`, level, expandable, group: g, structure });
    const structure = (s: SceneNode, level: number) => {
      const facts = this.#facts(s.id);
      // the frame row first, while it has frames (viewer › Trajectory; EC-110: one frame, no row)
      if (this.#hasFrames(s.id)) group(s.id, 'trajectory', level, false);
      if (group(s.id, 'entities', level, true)) {
        const state = scene.group(s.id, 'entities');
        this.#watch(state);
        const entities = this.#children(s.id, 'entities');
        if (state.value.state !== 'ready' && entities.length === 0) {
          row({ type: 'loading', key: `${s.id}/entities:loading`, level: level + 1, expandable: false });
        } else list(`${s.id}/entities`, entities, level + 1, (e) => node(e, level + 1));
      }
      // the Sequence node while it has polymers (EC-44: none, no node)
      if (sequenceOf(this.host.plugin) && facts !== 'pending' && facts.entities.some((e) => e.kind === 'polymer'))
        group(s.id, 'sequence', level, false);
      const components = this.#children(s.id, 'components');
      if (group(s.id, 'components', level, components.length > 0)) {
        list(`${s.id}/components`, components, level + 1, (c) => node(c, level + 1));
      }
      const other = this.#children(s.id, 'other');
      if (other.length && group(s.id, 'other', level, true)) {
        list(`${s.id}/other`, other, level + 1, (c) => node(c, level + 1));
      }
    };
    if (q) {
      this.#search(
        q,
        roots,
        (n) => row({ type: 'node', key: n.id, id: n.id, kind: n.kind, level: 0, expandable: false }),
        name,
      );
    } else {
      const structures = roots.filter((n) => n.kind === 'structure');
      name(structures);
      for (const s of structures) node(s, 0);
      for (const [section, , kinds] of Sections) {
        const members = roots.filter((n) => kinds.includes(n.kind));
        if (!members.length) continue;
        const key = `section:${section}`;
        if (row({ type: 'section', key, level: 0, expandable: true, section, count: members.length })) {
          list(key, members, 1, (m) => node(m, 1));
        }
      }
      this.focus?.rows({ row, watch: (s) => this.#watch(s) });
    }
    this.#kept.clear();
    for (const r of out) this.#kept.set(r.key, r);
    // a structure gone: its frames' state let go
    const structures = new Set(roots.map((n) => n.id));
    for (const ref of this.#framed.keys()) if (!structures.has(ref)) this.#framed.delete(ref);
    // what this pass did not read (a closed group, a removed node) is let go
    for (const [state, stop] of this.#watched) {
      if (this.#touched.has(state)) continue;
      stop();
      this.#watched.delete(state);
    }
    for (const [key, list] of this.#lists) if (!this.#touched.has(list)) this.#lists.delete(key);
    for (const [key, facts] of this.#factStates) if (!this.#touched.has(facts)) this.#factStates.delete(key);
    this.#labels.set(labels);
    this.#expanded.set(open);
    this.#rows.set(out);
  }

  /** The matches of a search, in tree order: every node, and the rows a lazy group computed (EC-36). */
  #search(
    q: string,
    roots: readonly SceneNode[],
    hit: (n: SceneNode) => void,
    name: (list: readonly SceneNode[]) => void,
  ) {
    const visit = (nodes: readonly SceneNode[]) => {
      name(nodes);
      for (const n of nodes) {
        if (n.label.toLowerCase().includes(q)) hit(n);
        visit(this.#children(n.id));
        if (n.kind === 'structure' && this.#lists.has(`${n.id}\0entities`)) visit(this.#children(n.id, 'entities'));
      }
    };
    visit(roots);
  }

  #facts(structure: Ref) {
    let facts = this.#factStates.get(structure);
    if (!facts) {
      facts = this.factsOf(structure);
      this.#factStates.set(structure, facts);
    }
    this.#watch(facts);
    return facts.value;
  }

  /** Whether a structure has frames (the trajectory feature's frames model), watched by the flatten. */
  #hasFrames(structure: Ref): boolean {
    const frames = (this.host.plugin.models as { frames?: { of(s: Ref): ReadonlyState<{ frames: number }> } }).frames;
    if (!frames) return false;
    let framed = this.#framed.get(structure);
    if (!framed) {
      framed = derive(frames.of(structure), (f) => f.frames > 1);
      this.#framed.set(structure, framed);
    }
    this.#watch(framed);
    return framed.value;
  }

  /** A structure's facts (counted off the frame; `pending` until then). */
  factsOf(structure: Ref) {
    return this.#scene.facts(structure);
  }

  // --- the person's actions ---

  setOpen(row: SceneRow, open: boolean) {
    if (this.isOpen(row) === open) return;
    this.#open.set(row.key, open);
    this.#flatten();
  }

  /** Show all of a long list (it stays open after a search). */
  showAll(list: string) {
    this.#showAll.add(list);
    this.#flatten();
  }

  search(text: string) {
    if (text === this.query.value) return;
    this.query.set(text);
    this.#flatten();
  }

  closeSearch() {
    this.searching.set(false);
    this.search('');
  }

  /** A click on a row: its node is picked (the inspector shows it); Show all shows the rest; `add`: Shift held. */
  pick(row: SceneRow, add = false) {
    if (row.type === 'show-all') this.showAll(row.list!);
    else if (row.type === 'node') this.pickNode(row.id!);
    else if (row.type === 'group' && row.group && PickedGroups.includes(row.group)) this.pickNode(row.key);
    else if (row.focus === 'recent-fold') this.setOpen(row, !this.isOpen(row));
    else if (row.focus === 'recent') void this.focus?.pick(row);
    else if (row.type === 'focus') {
      // the focused row: its options in the inspector, the camera to it again
      this.pickNode(FocusKey);
      void this.focus?.frame();
    }
  }

  /** Picks a node by id (`undefined`: none); it is unpicked when it goes (EC-37). */
  pickNode(id: Ref | undefined) {
    if (id === this.#picked.value) return;
    this.#stopPicked?.();
    this.#stopPicked = undefined;
    if (id === FocusKey) {
      const current = this.focus?.current;
      if (!current?.value) return;
      this.#picked.set(id);
      // unpicked when nothing is focused any more (EC-37's rule for the Focus row)
      this.#stopPicked = listen(current, () => {
        if (!current.value) this.pickNode(undefined);
      });
      return;
    }
    // a Sequence or frame row: picked while its structure is there (EC-37)
    const group = pickedGroup(id);
    if (group && this.#get(group.structure)) {
      this.#picked.set(id);
      const structure = this.node(group.structure);
      this.#stopPicked = listen(structure, () => {
        if (!structure.value) this.pickNode(undefined);
      });
      return;
    }
    if (id !== undefined && !this.#get(id)) id = undefined;
    this.#picked.set(id);
    if (id === undefined) return;
    const node = this.node(id);
    this.#stopPicked = listen(node, () => {
      if (!node.value) this.pickNode(undefined);
    });
  }

  /** Escape: nothing picked. */
  unpick() {
    this.pickNode(undefined);
  }

  /** Enter or a double-click: the camera to the row's target (`focus.set`); a row with no target, its own view. */
  activate(row: SceneRow) {
    const target = this.target(row);
    const n = row.type === 'node' ? this.#get(row.id!) : undefined;
    if (target && n && isEntitiesRow(n.kind) && this.focus) {
      // an Entities row focuses by its words (viewer › Scene › Focus)
      void this.focus.focus(target, focusWords(n, this.#get(n.parent ?? '')?.label));
      return;
    }
    if (target && this.#has('focus.set')) {
      void this.host.run('focus.set', { target });
      return;
    }
    const opens = row.id ? this.#scene.get(row.id)?.opens : undefined;
    if (opens) void this.host.run(opens, { node: row.id });
  }

  /** The row of a key among the shown ones (the view's one pointer listener finds a row by it). */
  rowOf(key: string): SceneRow | undefined {
    return this.#kept.get(key);
  }

  /** What the command menu's families act on: the picked node's structure, none for all (viewer › Scene › Toolbar). */
  familyTarget(): string | undefined {
    const picked = this.#picked.value;
    const structure = picked ? (pickedGroup(picked)?.structure ?? this.#scene.structureOf(picked)) : undefined;
    return structure ? `@${structure}` : undefined;
  }

  /** The types a component's Add representation offers: a representation's definition read once (`scene.read-node`). */
  #askTypes(ref: Ref) {
    if (this.#typesAsked || !this.#has('scene.read-node')) return;
    this.#typesAsked = true;
    const commands = this.host.plugin.commands as unknown as {
      run(id: string, args: object): Promise<StructResult<{ definition: Record<string, unknown> } | null>>;
    };
    void commands.run('scene.read-node', { node: ref }).then((r) => {
      const type = r.ok
        ? (r.value?.definition.type as { select?: { options: [string, string][] } } | undefined)
        : undefined;
      if (type?.select) this.#types = type.select.options.map(([value, label]) => ({ value, label }));
      else this.#typesAsked = false;
    });
  }

  #has(id: string) {
    return this.host.plugin.commands.get(id) !== undefined;
  }

  /** The atoms a row stands for, as a target (`@<node>`; a representation's: its component's). */
  target(row: SceneRow): string | undefined {
    if (row.type === 'group' && row.group === 'components') return `@${row.structure}`;
    if (row.type !== 'node') return undefined;
    const n = this.#get(row.id!);
    if (!n) return undefined;
    if (n.kind === 'representation' && n.parent) return `@${n.parent}`;
    if (n.kind === 'structure' || n.kind === 'component' || isEntitiesRow(n.kind)) return `@${n.id}`;
    return undefined;
  }

  /** The pointer over a row lights what it stands for (`hover.set` on the scene's surface); none, cleared. */
  hover(row: SceneRow | undefined) {
    const target = row && this.target(row);
    if (target) void this.host.run('hover.set', { target, surface: 'scene' });
    else void this.host.run('hover.clear', { surface: 'scene' });
  }

  // --- what a row shows ---

  /** A row's node, a lazy row's too (read from its list). */
  node(id: Ref): ReadonlyState<SceneNode | undefined> {
    const list = this.#lazyLists.get(id);
    if (!list) return this.#scene.node(id);
    let state = this.#lazyNodes.get(id);
    if (!state) {
      state = derive(list, (l) => l.find((n) => n.id === id));
      this.#lazyNodes.set(id, state);
    }
    return state;
  }

  #get(id: Ref): SceneNode | undefined {
    return this.node(id).value;
  }

  /** The label as the row shows it: same names told apart (EC-32, EC-33). */
  label(row: SceneRow): ReadonlyState<string> {
    if (row.type === 'focus') return this.focus!.label(row);
    if (row.type === 'group') return new State(GroupLabels[row.group!]);
    if (row.type === 'section') return new State(SectionLabels[row.section!]);
    if (row.type === 'show-all') return new State(`Show all (${count(row.count!)})`);
    if (row.type === 'loading') return new State('Loading…');
    const node = this.node(row.id!);
    return derive([this.#labels, node], (labels, n) => labels.get(row.id!) ?? n?.label ?? '');
  }

  /** The facts on the label's line (B6): a structure's counts, a group's size, a node's state. */
  facts(row: SceneRow): ReadonlyState<string> {
    if (row.type === 'focus' || (row.type === 'section' && row.section === 'focus')) return this.focus!.facts(row);
    if (row.type === 'section') return new State(count(row.count!));
    if (row.type === 'group' && row.group === 'trajectory') {
      return derive(this.factsOf(row.structure!), (f) => (f === 'pending' ? '' : plural(f.models, 'model')));
    }
    if (row.type === 'group' && row.group === 'components') {
      return derive(this.#scene.children(row.structure!, 'components'), (c) => (c.length ? count(c.length) : ''));
    }
    if (row.type === 'group' && row.group === 'sequence') {
      return sequenceFacts(this.host.plugin, this.host.plugin.models.sequence, row.structure!);
    }
    if (row.type !== 'node') return new State('');
    const node = this.#scene.node(row.id!);
    if (node.value?.kind === 'structure') {
      return derive([this.factsOf(row.id!), node], (f, n) =>
        n?.state === 'error'
          ? 'failed'
          : f === 'pending'
            ? ''
            : [plural(f.atoms, 'atom'), plural(f.chains.length, 'chain')].join(' · '),
      );
    }
    return derive(node, (n) =>
      n?.fetch
        ? `${n.fetch.label} · ${n.fetch.state}`
        : n?.state === 'error'
          ? 'failed'
          : n?.state === 'pending'
            ? 'loading'
            : '',
    );
  }

  /** Whether what the row stands for is shown; undefined for a row with no eye. */
  visible(row: SceneRow): ReadonlyState<boolean> | undefined {
    if (row.type === 'group' && row.group === 'components') {
      return derive(this.#scene.children(row.structure!, 'components'), (c) => c.some((n) => n.visible));
    }
    if (row.type === 'group' && row.group === 'sequence') {
      // the band shows this structure (and some style): the eye shows or hides the band
      const seq = this.host.plugin.models.sequence;
      return derive([seq.structure, seq.style], (s, style) => s === row.structure && style !== 'none');
    }
    if (row.type !== 'node') return undefined;
    return derive(this.node(row.id!), (n) => !!n?.visible);
  }

  /** The eye: a node's (`scene.set-visibility`; an Entities row's, `contents.set-visibility`), a group's. */
  toggleVisible(row: SceneRow) {
    const shown = this.visible(row)?.value;
    if (shown === undefined) return;
    if (row.type === 'group' && row.group === 'components') {
      void this.host.run('scene.set-visibility', { node: `${row.structure}/components`, visible: !shown });
    } else if (row.type === 'group' && row.group === 'sequence') {
      if (shown) void this.host.run('sequence.show', { structure: null });
      else {
        if (this.host.plugin.models.sequence.style.value === 'none')
          void this.host.run('sequence.set-style', { style: 'tracks' });
        void this.host.run('sequence.show', { structure: row.structure });
      }
    } else {
      const n = this.#get(row.id!);
      if (!n) return;
      if (isEntitiesRow(n.kind)) {
        const structure = this.#scene.structureOf(n.id);
        void this.host.run('contents.set-visibility', { structure, target: `@${n.id}`, visible: !shown });
      } else void this.host.run('scene.set-visibility', { node: n.id, visible: !shown });
    }
  }

  /** The dot: a representation carrying its own look (its own values of the look's defaults, F-LOOK-2). */
  ownLook(row: SceneRow): ReadonlyState<boolean> {
    const looks = this.host.plugin.models.looks;
    if (row.type !== 'node' || !looks) return new State(false);
    const node = this.#scene.node(row.id!);
    return derive(node, (n) => n?.kind === 'representation' && looks.overrides(n.id).length > 0);
  }

  /** The row's kind icon, following its node (a representation's type: its label after a type change). */
  icon(row: SceneRow): ReadonlyState<string> {
    if (row.type === 'focus') return new State(this.focus!.icon(row));
    if (row.type !== 'node') return new State(GroupIcons[row.group ?? row.section ?? ''] ?? 'box');
    return derive(this.node(row.id!), nodeIcon);
  }

  // --- menus ---

  /** Whether the row has a "…" menu: by its kind, without making the menu (a 2,000-row list draws it per row). */
  hasMenu(row: SceneRow): boolean {
    if (row.type === 'focus') return row.focus !== 'recent-fold';
    if (row.type === 'group' && row.group === 'sequence') return true;
    if (row.type !== 'node') return false;
    switch (row.kind) {
      case 'structure':
      case 'component':
      case 'representation':
        return true;
      case 'entity':
      case 'chain':
      case 'residue':
        return this.#has('focus.set') || this.#has('selection.set');
      case 'volume':
        return this.#has('volume.remove') || this.#has('clipping.add') || this.#has('move.start');
      case 'shape':
        return this.#has('move.start');
      case 'measurement':
        return this.#has('measurement.remove');
      default:
        return false;
    }
  }

  /**
   * The Sequence row's "…" (F-SEQ-3; viewer › Sequence): Add track, Style, Letter colors, Chains (with Every chain
   * apart), Follow automatically, Legend; each its command, on this structure.
   */
  #sequenceMenu(structure: Ref): ContextMenuItem[] {
    const seq = this.host.plugin.models.sequence;
    const band = seq.band(structure);
    const run = (id: string, args: object) => () => void this.host.run(id, args);
    const hidden = TrackOrder.filter((t) => !band.tracks.includes(t));
    const style = seq.style.value;
    const colors = band.colors?.theme ?? 'default';
    const chains = band.chains;
    return [
      {
        id: 'add-track',
        label: 'Add track',
        icon: 'plus',
        run: () => {},
        ...(hidden.length ? {} : { disabled: 'Every track shows' }),
        items: hidden.map((t) => ({
          id: `track:${t}`,
          label: TrackLabels[t] ?? t,
          run: run('sequence.add-track', { structure, track: t }),
        })),
      },
      {
        id: 'style',
        label: 'Style',
        icon: 'chart-gantt',
        run: () => {},
        items: (
          [
            ['tracks', 'Tracks'],
            ['text', 'Text'],
            ['none', 'None'],
          ] as const
        ).map(([value, label]) => ({
          id: `style:${value}`,
          label,
          checked: style === value,
          run: run('sequence.set-style', { style: value }),
        })),
      },
      {
        id: 'colors',
        label: 'Letter colors',
        icon: 'palette',
        run: () => {},
        items: (
          [
            ['default', 'Plain'],
            ['classes', 'Residue classes'],
            ['hydrophobicity', 'Hydrophobicity'],
          ] as const
        ).map(([theme, label]) => ({
          id: `colors:${theme}`,
          label,
          checked: colors === theme,
          run: run('sequence.set-colors', { structure, theme }),
        })),
      },
      {
        id: 'chains',
        label: 'Chains',
        icon: 'link',
        run: () => {},
        items: [
          {
            id: 'chains:all',
            label: 'All',
            checked: chains === 'all',
            run: run('sequence.set-chains', { structure, chains: 'all' }),
          },
          {
            id: 'chains:none',
            label: 'None',
            checked: chains !== 'all' && chains.length === 0,
            run: run('sequence.set-chains', { structure, chains: [] }),
          },
          {
            id: 'chains:apart',
            label: 'Every chain apart',
            separated: true,
            run: run('sequence.set-chains', { structure, chains, apart: !band.apart }),
            ...(band.apart ? { checked: true } : {}),
          },
        ],
      },
      {
        id: 'follow',
        label: 'Follow automatically',
        icon: 'focus',
        separated: true,
        ...(followsState(this.host.plugin).value ? { checked: true } : {}),
        run: run('sequence.follow', { on: !followsState(this.host.plugin).value }),
      },
      {
        id: 'legend',
        label: 'Legend',
        icon: 'list',
        ...(seq.legend.value ? { checked: true } : {}),
        run: run('sequence.set-legend', { visible: !seq.legend.value }),
      },
    ];
  }

  /** The row's "…" menu: each item runs its command (the structure menu: views' Scene). */
  menu(row: SceneRow): ContextMenuItem[] {
    if (row.type === 'focus') return this.focus?.menu(row) ?? [];
    if (row.type === 'group' && row.group === 'sequence') return this.#sequenceMenu(row.structure!);
    if (row.type !== 'node') return [];
    const n = this.#get(row.id!);
    if (!n) return [];
    const run = (id: string, args: object) => () => void this.host.run(id, args);
    const focus: ContextMenuItem = {
      id: 'focus',
      label: 'Focus',
      icon: 'focus',
      run: run('focus.set', { target: `@${n.id}` }),
    };
    const has = (id: string) => this.#has(id);
    // Clip this…: a plane through what the row draws, active (its editor open in Selection's Clipping, its handles
    // shown), the selection left as it is
    const clip: ContextMenuItem[] = has('clipping.add')
      ? [{ id: 'clip', label: 'Clip this…', icon: 'scissors', run: () => void this.clipThis(n.id) }]
      : [];
    // Move…: the move tool on the row's model, Selection's Move open (viewer › Scene › Tree)
    const move: ContextMenuItem[] = has('move.start')
      ? [{ id: 'move', label: 'Move…', icon: 'move-3d', run: () => void this.moveThis(n.id) }]
      : [];
    const target = this.target(row);
    const select: ContextMenuItem[] =
      target && has('selection.set')
        ? [{ id: 'select', label: 'Select', icon: 'mouse-pointer-click', run: run('selection.set', { target }) }]
        : [];
    switch (n.kind) {
      case 'structure': {
        const presets = this.host.plugin.models.presets?.catalog.value.filter((p) => p.kind === 'representation') ?? [];
        return [
          ...(presets.length
            ? [
                {
                  id: 'preset',
                  label: 'Preset',
                  icon: 'sparkles' as const,
                  run: () => {},
                  items: presets.map(
                    (p, i): ContextMenuItem => ({
                      id: `preset:${p.id}`,
                      label: p.title,
                      separated: i > 0 && p.group !== presets[i - 1].group,
                      run: run('structure.apply-preset', { target: `@${n.id}`, preset: p.id }),
                    }),
                  ),
                },
              ]
            : []),
          ...(has('focus.set') ? [focus] : []),
          ...select,
          ...(has('selection.set')
            ? [
                {
                  id: 'add-component',
                  label: 'Add a component of the selection',
                  icon: 'plus' as const,
                  run: run('component.add', { target: 'selection', structures: [n.id] }),
                },
              ]
            : []),
          ...move,
          {
            id: 'reset-transform',
            label: 'Reset transform',
            run: run('structure.reset-transform', { structure: n.id }),
          },
          {
            id: 'remove',
            label: 'Remove',
            icon: 'trash-2',
            separated: true,
            run: run('structure.remove', { structure: n.id }),
          },
        ];
      }
      case 'component': {
        const structure = this.#scene.structureOf(n.id);
        const themes = this.host.plugin.models.themes;
        const colors = themes
          ? themes.catalog.value.filter((t) => !structure || themes.appliesNow([structure], t.name) !== 'none')
          : [];
        const modify: ContextMenuItem[] = has('selection.set')
          ? (
              [
                ['union', 'Include the selection', 'squares-unite'],
                ['subtract', 'Subtract the selection', 'squares-subtract'],
                ['intersect', 'Intersect with the selection', 'squares-intersect'],
              ] as const
            ).map(([by, label, icon], i) => ({
              id: `modify:${by}`,
              label,
              icon,
              separated: i === 0,
              run: run('component.modify', { ref: n.id, by, target: 'selection' }),
            }))
          : [];
        return [
          ...(has('focus.set') ? [focus] : []),
          ...select,
          ...(this.#types.length
            ? [
                {
                  id: 'add-representation',
                  label: 'Add representation',
                  icon: 'plus' as const,
                  run: () => {},
                  items: this.#types.map((t) => ({
                    id: `type:${t.value}`,
                    label: t.label,
                    run: run('representation.set', { target: `@${n.id}`, type: t.value }),
                  })),
                },
              ]
            : []),
          ...(colors.length && has('representation.color-by')
            ? [
                {
                  id: 'color',
                  label: 'Set coloring',
                  icon: 'palette' as const,
                  run: () => {},
                  items: colors.map((t) => ({
                    id: `color:${t.name}`,
                    label: t.label,
                    run: run('representation.color-by', { target: `@${n.id}`, theme: t.name }),
                  })),
                },
              ]
            : []),
          ...modify,
          ...clip,
          { id: 'rename', label: 'Rename', icon: 'pencil', run: () => this.renaming.set(n.id) },
          {
            id: 'remove',
            label: 'Remove',
            icon: 'trash-2',
            separated: true,
            run: run('component.remove', { ref: n.id }),
          },
        ];
      }
      case 'representation':
        return [
          ...select,
          ...clip,
          { id: 'remove', label: 'Remove', icon: 'trash-2', run: run('representation.remove', { ref: n.id }) },
        ];
      case 'entity':
      case 'chain':
      case 'residue':
        return [...(this.focus?.entitiesMenu(n, this.#get(n.parent ?? '')?.label) ?? []), ...select];
      case 'volume':
        return [
          ...move,
          ...clip,
          ...(has('volume.remove')
            ? [{ id: 'remove', label: 'Remove', icon: 'trash-2' as const, run: run('volume.remove', { ref: n.id }) }]
            : []),
        ];
      case 'shape':
        return move;
      case 'measurement':
        return has('measurement.remove')
          ? [{ id: 'remove', label: 'Remove', icon: 'trash-2', run: run('measurement.remove', { ref: n.id }) }]
          : [];
      default:
        return [];
    }
  }

  /** Clip this…: a plane through what the node draws, made the active cut and shown in Selection's Clipping. */
  async clipThis(ref: Ref) {
    const r = await this.host.run('clipping.add', { node: ref });
    const cut = r.ok ? (r.value as { ref?: Ref } | undefined)?.ref : undefined;
    if (!cut) return;
    await this.host.run('tool.set', { tool: 'clip', args: { ref: cut } });
    await this.host.run('view.show-section', { view: 'core.tab.selection', section: 'clipping' });
  }

  /** Move…: the move tool on the node (its handles), shown in Selection's Move. */
  async moveThis(ref: Ref) {
    const r = await this.host.run('tool.set', { tool: 'move', args: { ref } });
    if (r.ok) await this.host.run('view.show-section', { view: 'core.tab.selection', section: 'move' });
  }

  /** A component's new name (`component.rename`); an empty one keeps the old. */
  async rename(id: Ref, label: string) {
    this.renaming.set(undefined);
    const text = label.trim();
    if (!text || text === this.#get(id)?.label) return;
    await this.host.run('component.rename', { ref: id, label: text });
  }

  dispose() {
    this.#disposed = true;
    this.focus?.dispose();
    this.#stopPicked?.();
    for (const stop of this.#watched.values()) stop();
    this.#watched.clear();
  }
}
