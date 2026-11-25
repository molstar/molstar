/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Scene view of this mock, in the Scene mock's shape (views.md, Scene; `Mocks/Scene`): the toolbar (Preset, Styles,
// search, Component options), the tree (each structure with its frame row when it has frames, Entities, Sequence,
// Components, Other, Focus, Measurements), and the inspector of the picked row under it at a fixed height. The
// Sequence node (F-SEQ-3) is one row of its structure; its inspector holds every setting of the band (style, letters,
// chains, tracks), so the band itself is only the sequences. The command menu over the Sequence group is the stage's.

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { CommandManager } from '@molstar/ui/commands/manager';
import type { CommandDefinition } from '@molstar/ui/commands/types';
import { ActionFooter } from '@molstar/ui/components/action-footer/action-footer';
import { Button } from '@molstar/ui/components/button/button';
import { type ContextMenuItem, openContextMenu } from '@molstar/ui/components/context-menu/context-menu';
import { Expandable } from '@molstar/ui/components/expandable/expandable';
import { Icon, type IconName } from '@molstar/ui/components/icon/icon';
import { ParamsForm } from '@molstar/ui/components/params/params-form';
import { TimelineRow } from '@molstar/ui/components/playback/playback';
import { Popover } from '@molstar/ui/components/popover/popover';
import { Segmented } from '@molstar/ui/components/segmented/segmented';
import { ColorTile, Swatches } from '@molstar/ui/components/swatches/swatches';
import { Tree, type TreeRowView } from '@molstar/ui/components/tree/tree';
import { keepRows } from '@molstar/ui/components/virtual-list/virtual-list';
import { TextInput } from '@molstar/ui/components/text-input/text-input';
import { type Child, domView, For, Show } from '@molstar/ui/dom';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import { ShellModel, type ShellViewDef } from '@molstar/ui/shell/shell-model';
import { ViewEmpty, ViewFrame, ViewRow, ViewStack, ViewToolbar } from '@molstar/ui/shell/view-frame';
import type { SceneNode } from '../../support/fake-plugin.js';
import { lookParams } from '../Scene/toolbar.js';
import { chainColor, LetterSwatches, type StructureData } from './sequence-data.js';
import type { ChainsMode, Letters, PeriodicBox, PlayMode, SequenceMock, Style, Track } from './sequence-model.js';

const plural = (n: number, word: string) => `${n.toLocaleString('en-US')} ${word}${n === 1 ? '' : 's'}`;

// --- The command menu: the Sequence group, and the Scene toolbar's Preset and Styles ---

/** The commands of the Sequence group (commands.md `sequence`) and the toolbar's families, with the reason one cannot run. */
export function sequenceManager(mock: SequenceMock) {
  const context = new State({});
  const manager = new CommandManager<object>({
    context: context.asReadonly,
    formats: {} as never,
    preview: { set: () => {}, clear: () => {} },
  });
  manager.registerGroups([
    { id: 'sequence', title: 'Sequence', icon: 'sequence' },
    { id: 'sequence-color', title: 'Color by', icon: 'palette' },
    { id: 'preset', title: 'Preset', icon: 'sparkles' },
    { id: 'styles', title: 'Styles', icon: 'paintbrush' },
  ]);
  const run = (id: string, args: Record<string, unknown>) => {
    const r = mock.plugin.commands.run(id, args);
    if (!r.ok) throw Object.assign(new Error(r.message), { hint: r.hint });
    return { message: `${id} done.`, undoable: true };
  };
  const defs: CommandDefinition<object>[] = [
    ...(
      [
        ['plain', 'Plain'],
        ['residue', 'Residue type'],
        ['secondary', 'Secondary structure'],
      ] as const
    ).map(
      ([letters, word]): CommandDefinition<object> => ({
        id: `sequence.set-colors:${letters}`,
        title: `Color the sequence by ${word.toLowerCase()}`,
        category: 'Sequence',
        group: 'sequence-color',
        icon: 'palette',
        when: () =>
          mock.letters.value === letters ? `The sequence is already colored by ${word.toLowerCase()}.` : true,
        run: () => run('sequence.set-colors', { letters }),
      }),
    ),
    ...(['tracks', 'text', 'none'] as const).map(
      (style): CommandDefinition<object> => ({
        id: `sequence.set-style:${style}`,
        title: style === 'none' ? 'Hide the sequence' : `Show the sequence as ${style}`,
        category: 'Sequence',
        group: 'sequence',
        icon: 'sequence',
        when: () =>
          mock.style.value === style
            ? `The sequence is already ${style === 'none' ? 'hidden' : `shown as ${style}`}.`
            : true,
        run: () => run('sequence.set-style', { style }),
      }),
    ),
    // The extensions' tracks (the core's three are the band's own).
    ...mock.tracks.value
      .filter((t) => t.ext)
      .flatMap((t): CommandDefinition<object>[] => [
        {
          id: `sequence.add-track:${t.id}`,
          title: `Add the ${t.label.toLowerCase()} track`,
          category: 'Sequence',
          group: 'sequence',
          icon: 'plus',
          when: () =>
            mock.tracks.value.find((x) => x.id === t.id)?.shown ? `${t.label} is already in the sequence.` : true,
          run: () => run('sequence.add-track', { track: t.id }),
        },
        {
          id: `sequence.remove-track:${t.id}`,
          title: `Remove the ${t.label.toLowerCase()} track`,
          category: 'Sequence',
          group: 'sequence',
          icon: 'eye-off',
          when: () =>
            mock.tracks.value.find((x) => x.id === t.id)?.shown ? true : `${t.label} is not in the sequence.`,
          run: () => run('sequence.remove-track', { track: t.id }),
        },
      ]),
    ...mock.structures.map(
      (s): CommandDefinition<object> => ({
        id: `sequence.follow:${s.id}`,
        title: `Follow ${s.label}`,
        category: 'Sequence',
        group: 'sequence',
        icon: 'eye',
        when: () =>
          mock.followed.value === s.id && !mock.auto.value ? `The sequence already follows ${s.label}.` : true,
        run: () => run('sequence.follow', { structure: s.id }),
      }),
    ),
    // The Scene toolbar's families (the Scene mock's items): a preset rebuilds the structure (here: as frames).
    ...(
      [
        ['default', 'Default', 'sparkles'],
        ['cartoon-only', 'Cartoon only', 'cartoon'],
        ['ligand-focus', 'Ligand focus', 'ligand'],
        ['surfaces', 'Surfaces', 'surface'],
      ] as const
    ).map(
      ([id, title, icon]): CommandDefinition<object> => ({
        id: `structure.apply-preset:${id}`,
        title,
        category: 'Preset',
        group: 'preset',
        icon: icon as IconName,
        run: () => run('structure.apply-preset', { structure: mock.followed.value, preset: 'default' }),
      }),
    ),
    ...['Illustrative', 'Glossy', 'Plastic', 'Flat', 'Outline'].map(
      (title): CommandDefinition<object> => ({
        id: `structure.apply-style:${title.toLowerCase()}`,
        title,
        category: 'Styles',
        group: 'styles',
        icon: 'paintbrush',
        run: () => run('structure.apply-style', { style: title.toLowerCase() }),
      }),
    ),
  ];
  manager.register(defs);
  return manager;
}

// --- A view frame of its own (the Scene mock's `Frame`, with no header for the tree's) ---

function Frame(props: { title: string; kind?: Child; head?: 'none'; actions?: () => Child; view: () => Child }) {
  const shell = new ShellModel();
  const id = `sequence-scene-${props.title}`;
  const def: ShellViewDef = {
    id,
    title: props.title,
    kind: props.kind as never,
    icon: 'layers',
    actions: props.actions ? domView(props.actions) : undefined,
    render: domView(props.view),
  };
  shell.registerViews([def]);
  return <ViewFrame shell={shell} ref={id} def={def} placement="docked" head={props.head} />;
}

// --- The toolbar (views.md, Scene; the Scene mock's): Preset and Styles open the command menu at their group ---

function SceneToolbar(props: { mock: SequenceMock; query: State<string> }) {
  const { mock, query } = props;
  const searching = new State(false);
  const anchor = new State<HTMLElement | undefined>(undefined);
  const form = new ParamsFormModel(lookParams, PD.getDefaultValues(lookParams) as never, {
    onChange: (next, changed) =>
      mock.plugin.commands.run('look.set', { values: { [changed]: (next as Record<string, unknown>)[changed] } }),
  });
  const closeSearch = () => {
    query.set('');
    searching.set(false);
  };
  return (
    <>
      <Show
        when={searching}
        fallback={() => (
          <ViewToolbar label="Scene">
            <Button
              variant="ghost"
              size="sm"
              icon={<Icon name="sparkles" />}
              onClick={() => mock.menu.set('preset')}
              aria-haspopup="dialog"
            >
              Preset
            </Button>
            <Button
              variant="ghost"
              size="sm"
              icon={<Icon name="paintbrush" />}
              onClick={() => mock.menu.set('styles')}
              aria-haspopup="dialog"
            >
              Styles
            </Button>
            <span style="flex: 1;" />
            <Button
              variant="ghost"
              size="sm"
              icon={<Icon name="search" />}
              title="Search"
              onClick={() => searching.set(true)}
            />
            <Button
              variant="ghost"
              size="sm"
              icon={<Icon name="settings" />}
              title="Component options"
              onClick={(e) => anchor.set(anchor.value ? undefined : (e.currentTarget as HTMLElement))}
            />
          </ViewToolbar>
        )}
      >
        {() => (
          // `display: contents`: the keys and the focus without a box of its own (the field stays the toolbar's child).
          <div
            style="display: contents;"
            onKeyDown={(e: KeyboardEvent) => e.key === 'Escape' && !query.value && closeSearch()}
            ref={(el: HTMLElement) => queueMicrotask(() => el.querySelector('input')?.focus())}
          >
            <ViewToolbar label="Search the scene">
              <TextInput
                search
                value={query}
                onInput={(v) => query.set(v)}
                placeholder="Search the scene"
                aria-label="Search the scene"
              />
              <Button variant="ghost" size="sm" icon={<Icon name="x" />} title="Close search" onClick={closeSearch} />
            </ViewToolbar>
          </div>
        )}
      </Show>
      <Show when={anchor}>
        {(a) => (
          <Popover
            anchor={a}
            column={a.closest<HTMLElement>('[data-scene-panel]')}
            onClose={() => anchor.set(undefined)}
            aria-label="Component options"
          >
            <ParamsForm form={form} />
          </Popover>
        )}
      </Show>
    </>
  );
}

// --- The Sequence node: its facts, its eye, its menu ---

/** The node's one line of facts: "3 tracks · auto" (auto: the band follows the focused structure, F-SEQ-2). */
function sequenceFacts(mock: SequenceMock, structure: string): ReadonlyState<string> {
  return derive(
    [mock.style, mock.tracks, mock.auto, mock.followed, mock.chainsMode],
    (style, tracks, auto, followed, mode) => {
      if (style === 'none') return 'Hidden';
      if (mode === 'none') return 'No chain shown';
      const what = style === 'tracks' ? plural(tracks.filter((t) => t.shown).length, 'track') : 'Text';
      return followed === structure && auto ? `${what} · auto` : what;
    },
  );
}

/** The eye is on while the band shows this structure. */
const sequenceShown = (mock: SequenceMock, structure: string) =>
  derive([mock.followed, mock.style], (f, style) => f === structure && style !== 'none');

/** The eye: follow this structure (and show the band); on the followed one, hide or show the band. */
function toggleSequence(mock: SequenceMock, structure: string) {
  const run = mock.plugin.commands.run;
  if (mock.followed.value !== structure) {
    run('sequence.follow', { structure });
    if (mock.style.value === 'none') run('sequence.set-style', { style: mock.lastStyle });
  } else run('sequence.set-style', { style: mock.style.value === 'none' ? mock.lastStyle : 'none' });
}

/** The Sequence node's menu (F-SEQ-3): add track, style, letter colors, chains, follow automatically, legend. */
function sequenceMenu(mock: SequenceMock, structure: string): ContextMenuItem[] {
  const run = mock.plugin.commands.run;
  const choice = <T extends string>(
    id: string,
    list: readonly (readonly [T, string])[],
    now: T | undefined,
    command: string,
    key: string,
  ): ContextMenuItem[] =>
    list.map(([value, label]) => ({
      id: `${id}-${value}`,
      label,
      checked: now === value,
      run: () => void run(command, { [key]: value }),
    }));
  return [
    { id: 'add-track', label: 'Add track', icon: 'plus', run: () => mock.menu.set('sequence') },
    {
      id: 'style',
      label: 'Style',
      icon: 'sequence',
      run: () => {},
      items: choice<Style>(
        'style',
        [
          ['tracks', 'Tracks'],
          ['text', 'Text'],
          ['none', 'None'],
        ],
        mock.style.value,
        'sequence.set-style',
        'style',
      ),
    },
    {
      id: 'letters',
      label: 'Letter colors',
      icon: 'palette',
      run: () => {},
      items: choice<Letters>(
        'letters',
        [
          ['plain', 'Plain'],
          ['residue', 'Residue type'],
          ['secondary', 'Secondary structure'],
        ],
        mock.letters.value,
        'sequence.set-colors',
        'letters',
      ),
    },
    {
      id: 'chains',
      label: 'Chains',
      run: () => {},
      items: [
        ...choice<ChainsMode>(
          'chains',
          [
            ['all', 'All'],
            ['polymers', 'Polymers'],
            ['none', 'None'],
          ],
          mock.chainsMode.value,
          'sequence.set-chains',
          'chains',
        ),
        {
          id: 'apart',
          label: 'Every copy apart',
          checked: mock.apart.value,
          separated: true,
          run: () => void run('sequence.set-apart', { apart: !mock.apart.value }),
        },
      ],
    },
    {
      id: 'auto',
      label: 'Follow automatically',
      checked: mock.auto.value,
      separated: true,
      run: () => void run('sequence.follow', mock.auto.value ? { structure } : {}),
    },
    {
      id: 'legend',
      label: 'Legend',
      checked: mock.legend.value,
      run: () => void run('sequence.set-legend', { legend: !mock.legend.value }),
    },
  ];
}

/** The menu of the other rows: Focus; the rest is the Scene mock's (`Mocks/Scene`, `Mocks/Presets`). */
function rowMenu(mock: SequenceMock, n: SceneNode): ContextMenuItem[] {
  const elsewhere = 'The Scene mock draws this menu.';
  return [
    {
      id: 'focus',
      label: 'Focus',
      icon: 'focus',
      run: () =>
        void mock.plugin.commands.run('focus.set', { target: { structures: [n.id], select: { keyword: 'all' } } }),
      disabled: n.kind === 'structure' ? undefined : elsewhere,
    },
    { id: 'remove', label: 'Remove', icon: 'trash-2', separated: true, run: () => {}, disabled: elsewhere },
  ];
}

function openMenu(e: MouseEvent, items: ContextMenuItem[], at?: { x: number; y: number }) {
  const target = e.currentTarget as HTMLElement;
  const r = target.getBoundingClientRect();
  openContextMenu(target.closest<HTMLElement>('.msui-root') ?? document.body, at ?? { x: r.left, y: r.bottom }, items);
}

// --- The tree ---

interface RowDesc {
  key: string;
  type: 'node' | 'sequence' | 'frames' | 'models' | 'model' | 'show-all';
  /** A node's id; a Sequence row's, a frame row's, a models row's structure. */
  id: string;
  level: number;
  hasKids?: boolean;
  /** A model row's number (1-based); a Show all row's count. */
  n?: number;
}

const sameRow = (a: RowDesc, b: RowDesc) =>
  a.type === b.type && a.level === b.level && a.hasKids === b.hasKids && a.n === b.n;

/** The visible rows: each structure with its frame row and its children by what is open; or a search's matches. */
function rowsOf(
  mock: SequenceMock,
  expanded: ReadonlyState<ReadonlySet<string>>,
  showAll: ReadonlyState<boolean>,
  query: State<string>,
): ReadonlyState<readonly RowDesc[]> {
  const showAllAfter = 8;
  const keep = keepRows<RowDesc>((r) => r.key, sameRow);
  return derive(
    [mock.plugin.models.scene, expanded, showAll, query, mock.allModels],
    (nodes, open, all, q0, models): readonly RowDesc[] => {
      const q = q0.trim().toLowerCase();
      if (q) {
        const hits: RowDesc[] = nodes
          .filter((n) => n.label.toLowerCase().includes(q) || (n.facts ?? '').toLowerCase().includes(q))
          .map((n) => ({ key: `q:${n.id}`, type: 'node', id: n.id, level: 0 }));
        if ('sequence'.includes(q)) {
          for (const s of mock.structures) hits.push({ key: `q:seq:${s.id}`, type: 'sequence', id: s.id, level: 0 });
        }
        return keep(hits);
      }
      const kids = new Map<string | undefined, SceneNode[]>();
      for (const n of nodes) kids.set(n.parent, [...(kids.get(n.parent) ?? []), n]);
      const out: RowDesc[] = [];
      const visit = (parent: string, level: number) => {
        for (const n of kids.get(parent) ?? []) {
          const hasKids = (kids.get(n.id)?.length ?? 0) > 0;
          const isOpen = open.has(n.id);
          out.push({ key: n.id, type: 'node', id: n.id, level, hasKids });
          if (hasKids && isOpen) visit(n.id, level + 1);
          // The Sequence node sits after Entities (views.md, Scene).
          if (n.label === 'Entities' && level === 1) {
            out.push({ key: `seq:${parent}`, type: 'sequence', id: parent, level });
          }
        }
      };
      for (const s of kids.get(undefined) ?? []) {
        const data = mock.structureById(s.id);
        if (data.frames && models.has(s.id)) {
          // One structure per model (EC-349): a group row, the first eight, Show all.
          out.push({ key: `models:${s.id}`, type: 'models', id: s.id, level: 0 });
          const count = all ? data.frames : Math.min(showAllAfter, data.frames);
          for (let k = 0; k < count; k++)
            out.push({ key: `model:${s.id}:${k}`, type: 'model', id: s.id, level: 1, n: k + 1 });
          if (!all && data.frames > showAllAfter) {
            out.push({ key: `all:${s.id}`, type: 'show-all', id: s.id, level: 1, n: data.frames });
          }
          continue;
        }
        const isOpen = open.has(s.id);
        out.push({ key: s.id, type: 'node', id: s.id, level: 0, hasKids: true });
        if (!isOpen) continue;
        if (mock.trajectories.has(s.id)) out.push({ key: `frames:${s.id}`, type: 'frames', id: s.id, level: 1 });
        visit(s.id, 1);
      }
      return keep(out);
    },
  );
}

const kindIcon = (n: SceneNode): IconName => {
  if (n.kind === 'structure') return 'structure';
  if (n.kind === 'measurement') return 'measure-distance';
  if (n.label === 'Focus') return 'focus';
  if (n.facts?.startsWith('Cartoon')) return 'cartoon';
  if (n.facts?.startsWith('Ball & stick')) return 'ball-and-stick';
  return 'box';
};

function Eye(props: { on: ReadonlyState<boolean>; label: string; onClick(): void }) {
  return (
    <Button
      variant="ghost"
      size="xs"
      rowState={derive(props.on, (v) => !v)}
      title={props.label}
      onClick={(e) => (e.stopPropagation(), props.onClick())}
      icon={
        <Show when={props.on} fallback={() => <Icon name="eye-off" />}>
          {() => <Icon name="eye" />}
        </Show>
      }
    />
  );
}

function More(props: { label: string; items: () => ContextMenuItem[] }) {
  return (
    <Button
      variant="ghost"
      size="xs"
      title={props.label}
      icon={<Icon name="ellipsis" />}
      onClick={(e) => (e.stopPropagation(), openMenu(e, props.items()))}
    />
  );
}

/** A scene node's row: its kind icon (a node that opens shows its chevron), label, facts, the eye and "…". */
function nodeView(mock: SequenceMock, desc: RowDesc): TreeRowView {
  const id = desc.id;
  const node = derive(mock.plugin.models.scene, (nodes) => nodes.find((n) => n.id === id));
  const n0 = node.value!;
  const visible = derive(node, (n) => !!n?.visible);
  const parent = mock.plugin.models.scene.value.find((p) => p.id === n0.parent);
  // A row with an eye: a structure, a component, a measurement, Other's rows; not a group.
  const hasEye = n0.kind !== 'group' || parent?.label === 'Other';
  return {
    icon: kindIcon(n0),
    label: n0.label,
    description: derive(node, (n) => n?.facts ?? ''),
    muted: derive(visible, (v) => !v),
    trailing: (
      <>
        {hasEye ? (
          <Eye
            on={visible}
            label={`Show or hide ${n0.label}`}
            onClick={() => mock.plugin.commands.run('scene.set-visibility', { node: id, visible: !visible.value })}
          />
        ) : null}
        <More label={`More for ${n0.label}`} items={() => rowMenu(mock, n0)} />
      </>
    ),
  };
}

/** The Sequence node's row: its facts, the eye (follow, show or hide) and "…" (F-SEQ-3). */
function sequenceView(mock: SequenceMock, s: string): TreeRowView {
  const on = sequenceShown(mock, s);
  return {
    icon: 'sequence',
    label: 'Sequence',
    description: sequenceFacts(mock, s),
    muted: derive(on, (v) => !v),
    trailing: (
      <>
        <Eye
          on={on}
          label={`The sequence of ${mock.structureById(s).label}: follow, show or hide`}
          onClick={() => toggleSequence(mock, s)}
        />
        <More label="More for Sequence" items={() => sequenceMenu(mock, s)} />
      </>
    ),
  };
}

function rowView(mock: SequenceMock, desc: RowDesc): TreeRowView {
  switch (desc.type) {
    case 'node':
      return nodeView(mock, desc);
    case 'sequence':
      return sequenceView(mock, desc.id);
    case 'frames': {
      // The frame row: `@molstar/ui`'s TimelineRow as the row's own content, filling the text column (no shown label:
      // the icon and "1 / 10" say it; the word names it for a reader).
      const t = mock.trajectories.get(desc.id)!;
      return {
        icon: 'trajectory',
        label: t.word,
        content: <TimelineRow model={t} lead={false} labels={{ frames: t.word }} />,
      };
    }
    case 'models': {
      const s = mock.structureById(desc.id);
      return { icon: 'structure', label: s.label, description: plural(s.frames!, 'model') };
    }
    case 'model':
      return {
        icon: 'structure',
        label: `${mock.structureById(desc.id).label} model ${desc.n}`,
        description: 'Cartoon · Chain ID',
      };
    default:
      return { label: `Show all (${desc.n})` };
  }
}

function SceneTree(props: { mock: SequenceMock; query: State<string> }) {
  const { mock, query } = props;
  // Open at the start: the followed structure, its Components and Other (the rows the reference shows).
  const f = mock.followed.value;
  const expanded = new State<ReadonlySet<string>>(new Set([f, `${f}-components`, `${f}-other`]));
  const showAll = new State(false);
  const setOpen = (id: string, open: boolean) => {
    const next = new Set(expanded.value);
    if (open) next.add(id);
    else next.delete(id);
    expanded.set(next);
  };
  const rows = rowsOf(mock, expanded, showAll, query);
  const nodeOf = (r: RowDesc) => (r.type === 'sequence' ? `seq:${r.id}` : r.type === 'node' ? r.id : undefined);
  const pick = (r: RowDesc) => {
    const node = nodeOf(r);
    if (node) mock.plugin.commands.run('scene.pick', { node });
    else if (r.type === 'show-all') showAll.set(true);
  };
  const menu = (r: RowDesc, at: { x: number; y: number }, anchor: HTMLElement) => {
    const items =
      r.type === 'sequence'
        ? sequenceMenu(mock, r.id)
        : r.type === 'node'
          ? rowMenu(mock, mock.plugin.models.scene.value.find((n) => n.id === r.id)!)
          : undefined;
    if (items) openContextMenu(anchor.closest<HTMLElement>('.msui-root') ?? document.body, at, items);
  };
  const searching = derive(query, (q) => !!q.trim());
  return (
    <Show when={derive(rows, (r) => (r.length ? 'tree' : 'no-match'))}>
      {(what) =>
        what === 'tree' ? (
          <Tree
            rows={rows}
            rowKey={(r) => r.key}
            level={(r) => r.level}
            expandable={(r) => !!r.hasKids}
            expanded={expanded}
            onToggle={(r, open) => setOpen(r.id, open)}
            selected={derive([mock.picked, searching], (p, q) => (q && p ? `q:${p}` : p))}
            onPick={pick}
            onMenu={menu}
            aria-label="Scene"
            edge
            render={(r) => rowView(mock, r)}
          />
        ) : (
          <ViewEmpty action={<Button onClick={() => query.set('')}>Clear</Button>}>
            Nothing matches '{query.value}'.
          </ViewEmpty>
        )
      }
    </Show>
  );
}

// --- The inspector ---

/**
 * A row of a checklist: its check in the icon slot, the label and its facts, a data mark trailing. `@molstar/ui` has
 * no check (gap): the row is a `ViewRow` with `role="checkbox"`, the check its icon.
 */
function CheckRow(props: {
  label: string;
  description?: string;
  checked: ReadonlyState<boolean>;
  color?: string;
  onToggle(): void;
}) {
  return (
    <ViewRow
      role="checkbox"
      tabIndex={0}
      aria-checked={derive(props.checked, String)}
      icon={<Show when={props.checked}>{() => <Icon name="check" />}</Show>}
      label={props.label}
      description={props.description}
      onClick={props.onToggle}
      onKeyDown={(e: KeyboardEvent) => (e.key === ' ' || e.key === 'Enter') && (e.preventDefault(), props.onToggle())}
      trailing={props.color ? <ColorTile colors={[props.color]} label={`${props.label} color`} /> : undefined}
    />
  );
}

/** The Chains strip (All, None, Polymers) and the checklist of the structure's chains (past the gate, its entities). */
function Chains(props: { mock: SequenceMock; structure: StructureData }) {
  const { mock, structure: s } = props;
  const run = mock.plugin.commands.run;
  const keys = mock.chainKeys(s);
  const onCount = derive([mock.chainsMode, mock.chainsOff], () => keys.filter((k) => mock.chainOn(s, k)).length);
  const entries = s.big
    ? s.big.entities.map((e, i) => ({
        key: `e${i}`,
        label: e.name,
        description: `Polymer · ${plural(e.chains, 'chain')}`,
        color: chainColor(i),
      }))
    : s.chains.map((c, i) => ({
        key: c.id,
        label: c.entity,
        description: `Polymer · chain ${c.id}`,
        color: chainColor(i),
      }));
  return (
    <>
      <div class="msui-block" style="display: grid;">
        <Segmented
          label="Chains"
          // B1: a strip of words names its value by its picked segment; a hand-picked set has none, so it is said.
          valueLabel={derive([mock.chainsMode, onCount], (mode, n) => (mode ? '' : `${n} of ${keys.length}`))}
          options={[
            { value: 'all', label: 'All' },
            { value: 'none', label: 'None' },
            { value: 'polymers', label: 'Polymers' },
          ]}
          value={derive(mock.chainsMode, (m) => m)}
          onChange={(chains) => run('sequence.set-chains', { chains })}
        />
      </div>
      <div>
        {entries.map((e) => (
          <CheckRow
            label={e.label}
            description={e.description}
            color={e.color}
            checked={derive([mock.chainsMode, mock.chainsOff], () => mock.chainOn(s, e.key))}
            onToggle={() =>
              run('sequence.show-chain', { structure: s.id, chain: e.key, shown: !mock.chainOn(s, e.key) })
            }
          />
        ))}
        {s.big ? null : (
          <CheckRow
            label="Every copy apart"
            checked={mock.apart}
            onToggle={() => run('sequence.set-apart', { apart: !mock.apart.value })}
          />
        )}
      </div>
    </>
  );
}

function TracksWell(props: { mock: SequenceMock }) {
  const { mock } = props;
  const run = mock.plugin.commands.run;
  const hidden = derive(mock.tracks, (t) => t.filter((x) => x.hidden).length);
  const add = () => mock.menu.set('sequence');
  const showAll = () => {
    for (const t of mock.tracks.value) if (t.hidden) run('sequence.add-track', { track: t.id });
  };
  return (
    <Expandable
      title="Tracks"
      open
      footer={() => (
        <Show when={derive(hidden, (n) => n > 0)} fallback={() => <ActionFooter label="Add track" onApply={add} />}>
          {() => (
            <ActionFooter
              label="Add track"
              info={derive(hidden, (n) => `${n} hidden`)}
              secondary={{ label: 'Show all', onClick: showAll }}
              onApply={add}
            />
          )}
        </Show>
      )}
    >
      {() => (
        <div>
          <For each={mock.tracks} by={(t: Track) => t.id + t.shown}>
            {(t: Track) => (
              <ViewRow
                icon="chart-gantt"
                label={t.label}
                description={t.ext ? 'Extension' : ''}
                trailing={
                  <Eye
                    on={derive(mock.tracks, (list) => !!list.find((x) => x.id === t.id)?.shown)}
                    label={t.shown ? `Remove ${t.label}` : `Add ${t.label}`}
                    onClick={() => run(t.shown ? 'sequence.remove-track' : 'sequence.add-track', { track: t.id })}
                  />
                }
              />
            )}
          </For>
        </div>
      )}
    </Expandable>
  );
}

const letterOptions = (
  [
    ['plain', 'Plain'],
    ['residue', 'Residue type'],
    ['secondary', 'Secondary structure'],
  ] as const
).map(([value, label]) => ({ value: value as Letters, label, colors: LetterSwatches[value] }));

/** The Sequence node's inspector: the quick section (style, letters), the chains, then the tracks. */
function SequenceInspector(props: { mock: SequenceMock; structure: StructureData }) {
  const { mock, structure } = props;
  const run = mock.plugin.commands.run;
  return (
    <ViewStack gap="sections">
      <ViewStack gap="blocks">
        <div class="msui-block" style="display: grid;">
          <Segmented
            label="Style"
            valueLabel={derive(mock.style, (s) => (s === 'none' ? 'Hidden' : s === 'text' ? 'Text' : 'Tracks'))}
            options={[
              { value: 'tracks' as Style, label: 'Tracks', icon: 'chart-gantt' },
              { value: 'text' as Style, label: 'Text', icon: 'align-left' },
            ]}
            value={derive(mock.style, (s) => (s === 'none' ? undefined : s))}
            iconOnly
            size="lg"
            onChange={(style) => run('sequence.set-style', { style })}
          />
        </div>
        <div class="msui-block" style="display: grid;">
          <Swatches
            label="Letters"
            options={letterOptions}
            value={derive(mock.letters, (l) => l)}
            onChange={(letters) => run('sequence.set-colors', { letters })}
          />
        </div>
        <Chains mock={mock} structure={structure} />
      </ViewStack>
      <TracksWell mock={mock} />
    </ViewStack>
  );
}

const trajectoryParams = {
  mode: PD.Select('loop', [
    ['loop', 'Loop'],
    ['palindrome', 'Palindrome'],
    ['once', 'Once'],
  ]),
  box: PD.Select(
    'file',
    [
      ['file', 'As in the file'],
      ['whole', 'Molecules whole'],
      ['box', 'Into the box'],
      ['jumps', 'No jumps'],
    ],
    { label: 'Periodic box' },
  ),
};

function TrajectoryInspector(props: { mock: SequenceMock; structure: StructureData }) {
  const { mock, structure } = props;
  const t = mock.trajectories.get(structure.id)!;
  const form = new ParamsFormModel(
    trajectoryParams,
    { mode: t.mode.value, box: t.box.value },
    {
      onChange: (next, changed) => {
        const v = next as { mode: PlayMode; box: PeriodicBox };
        if (changed === 'box')
          mock.plugin.commands.run('trajectory.set-periodic', { structure: structure.id, box: v.box });
        // gap: commands.md has no command for the mode apart from playing; this stand-in sets it.
        else mock.plugin.commands.run('trajectory.set-options', { structure: structure.id, mode: v.mode });
      },
    },
  );
  // Play, the scrubber, previous and next and the speed are the tree's TimelineRow; the well keeps the app's own.
  return (
    <Expandable title="Playback" open>
      {() => <ParamsForm form={form} />}
    </Expandable>
  );
}

const kindWord = (n: SceneNode) =>
  n.kind.startsWith('ext:')
    ? 'Extension'
    : n.kind === 'group'
      ? 'Group'
      : n.kind.charAt(0).toUpperCase() + n.kind.slice(1);

function NodeInspector(props: { mock: SequenceMock; id: string }) {
  const { mock, id } = props;
  const run = mock.plugin.commands.run;
  if (id.startsWith('seq:')) {
    const s = id.slice(4);
    const on = sequenceShown(mock, s);
    return (
      <Frame
        title="Sequence"
        // The node's facts in the header's muted part (a representation's kind goes there).
        kind={sequenceFacts(mock, s) as never}
        actions={() => (
          <Button
            variant="ghost"
            size="sm"
            title="Follow, show or hide the sequence"
            icon={
              <Show when={on} fallback={() => <Icon name="eye-off" />}>
                {() => <Icon name="eye" />}
              </Show>
            }
            onClick={() => toggleSequence(mock, s)}
          />
        )}
        view={() => <SequenceInspector mock={mock} structure={mock.structureById(s)} />}
      />
    );
  }
  const n = mock.plugin.models.scene.value.find((x) => x.id === id);
  if (!n) return <span />;
  const visible = derive(mock.plugin.models.scene, (nodes) => !!nodes.find((x) => x.id === id)?.visible);
  const withFrames = n.kind === 'structure' && mock.trajectories.has(id);
  return (
    <Frame
      title={n.label}
      kind={kindWord(n)}
      actions={() => (
        <Button
          variant="ghost"
          size="sm"
          title="Show or hide"
          icon={
            <Show when={visible} fallback={() => <Icon name="eye-off" />}>
              {() => <Icon name="eye" />}
            </Show>
          }
          onClick={() => run('scene.set-visibility', { node: id, visible: !visible.value })}
        />
      )}
      view={() => (
        <ViewStack gap="sections">
          {/* The facts once, as the inspector's facts line (B3): no "Facts" caption on what says itself (B1). */}
          {n.facts ? (
            <div class="msui-block">
              <span class="msui-label">{n.facts}</span>
            </div>
          ) : null}
          {withFrames ? <TrajectoryInspector mock={mock} structure={mock.structureById(id)} /> : null}
        </ViewStack>
      )}
    />
  );
}

/** The Scene view's body: the toolbar and the tree (scrolling), then the inspector of the picked row at a fixed height. */
export function SceneBody(props: { mock: SequenceMock; inspectorHeight?: number }) {
  const { mock } = props;
  const query = new State('');
  return (
    <div data-scene-panel="" style="height: 100%; min-height: 0; display: flex; flex-direction: column;">
      <div style="flex: 1; min-height: 0; display: flex; flex-direction: column;">
        <Frame
          title="Scene"
          head="none"
          view={() => (
            <>
              <SceneToolbar mock={mock} query={query} />
              <SceneTree mock={mock} query={query} />
            </>
          )}
        />
      </div>
      <section
        aria-label="Inspector"
        style={`height: ${props.inspectorHeight ?? 380}px; flex: none; display: flex; flex-direction: column;`}
      >
        <For
          each={derive(mock.picked, (p) => (p ? [p] : []))}
          fallback={() => <Frame title="Inspector" view={() => <ViewEmpty>Pick a row to edit it here.</ViewEmpty>} />}
        >
          {(id) => <NodeInspector mock={mock} id={id} />}
        </For>
      </section>
    </div>
  );
}
