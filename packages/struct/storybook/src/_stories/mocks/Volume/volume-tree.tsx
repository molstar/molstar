/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Scene tree with volumes (views.md, Scene: "then Volumes, ..., Measurements"; F-VOL-1): each volume a root row
// (a map loaded on its own) or a row under its structure's Density (streamed channels, under Other), each of its
// representations a row under it (one level each: two surfaces are two rows). `@molstar/ui`'s `Tree`, as the Scene mock.

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import { Button } from '@molstar/ui/components/button/button';
import { colorToHex } from '@molstar/ui/components/color/color-picker';
import { type ContextMenuItem, openContextMenu } from '@molstar/ui/components/context-menu/context-menu';
import { valueText } from '@molstar/ui/components/histogram/histogram';
import { Icon, type IconName } from '@molstar/ui/components/icon/icon';
import { ColorTile } from '@molstar/ui/components/swatches/swatches';
import { Tree, type TreeRowView } from '@molstar/ui/components/tree/tree';
import { keepRows } from '@molstar/ui/components/virtual-list/virtual-list';
import { For, Show } from '@molstar/ui/dom';
import { ViewEmpty } from '@molstar/ui/shell/view-frame';
import { type Repr, type VolumeData, VolumeMock } from './volume-model.js';
import { colorThemeList, reprLabel, reprTypes } from './volume-params.js';

type Kind = 'structure' | 'group' | 'component' | 'density' | 'volume' | 'repr' | 'measurements' | 'loading';

export interface RowDesc {
  key: string;
  kind: Kind;
  id: string;
  level: number;
  hasKids?: boolean;
}

const same = (a: RowDesc, b: RowDesc) => a.kind === b.kind && a.level === b.level && a.hasKids === b.hasKids;

/** The structure's rows around its Density (the Scene mock's; static here). */
const staticRows: Record<string, { label: string; facts?: string; icon: IconName }> = {
  'static:1cbs': { label: '1CBS', facts: '3,624 atoms · 2 chains', icon: 'structure' },
  'static:components': { label: 'Components', icon: 'folder-open' },
  'static:polymer': { label: 'Polymer', facts: 'Cartoon · Chain ID', icon: 'cartoon' },
  'static:ligand': { label: 'Ligand REA', facts: 'Ball & stick · Element', icon: 'ligand' },
  'static:other': { label: 'Other', icon: 'folder-open' },
  'static:measurements': { label: 'Measurements', facts: 'none', icon: 'measure-distance' },
};

export const reprFacts = (m: VolumeMock, r: Repr) => {
  if (r.type === 'direct-volume') return colorThemeList.find(([k]) => k === r.color.name)?.[1] ?? r.color.name;
  const v = m.volume(r.volume);
  return v ? valueText(m.unit.value, r.value, v.stats) : '';
};

export const volumeFacts = (v: VolumeData) => `${v.grid.join(' × ')} · ${v.voxel.toFixed(2)} Å`;

const viewLabels: Record<string, string> = {
  auto: 'Auto',
  selection: 'Selection',
  camera: 'Camera target',
  off: 'Off',
};

export function densityFacts(m: VolumeMock): ReadonlyState<string> {
  return derive([m.phase, m.streaming], (p, s) =>
    p === 'waiting'
      ? 'Waiting for density'
      : p === 'failed'
        ? 'No density on the server'
        : `${viewLabels[s.view]} · ${s.radius} Å`,
  );
}

/** The visible rows: the tree flattened by what is open; or the matches of a search. */
function rowsOf(m: VolumeMock): ReadonlyState<readonly RowDesc[]> {
  const keep = keepRows<RowDesc>((r) => r.key, same);
  return derive(
    [m.volumes, m.reprs, m.expanded, m.phase, m.streaming, m.query, m.unit],
    (volumes, reprs, open, phase, streaming, query): readonly RowDesc[] => {
      const out: RowDesc[] = [];
      const shown = m.shownVolumes(volumes, streaming);
      const volumeRows = (v: VolumeData, level: number) => {
        const own = reprs.filter((r) => r.volume === v.id);
        out.push({ key: v.id, kind: 'volume', id: v.id, level, hasKids: own.length > 0 });
        if (open.has(v.id)) for (const r of own) out.push({ key: r.id, kind: 'repr', id: r.id, level: level + 1 });
      };
      if (m.streamed) {
        out.push({ key: 'static:1cbs', kind: 'structure', id: 'static:1cbs', level: 0, hasKids: true });
        if (open.has('static:1cbs')) {
          out.push({ key: 'static:components', kind: 'group', id: 'static:components', level: 1, hasKids: true });
          if (open.has('static:components')) {
            out.push({ key: 'static:polymer', kind: 'component', id: 'static:polymer', level: 2 });
            out.push({ key: 'static:ligand', kind: 'component', id: 'static:ligand', level: 2 });
          }
          out.push({ key: 'static:other', kind: 'group', id: 'static:other', level: 1, hasKids: true });
          if (open.has('static:other')) {
            const kids = phase !== 'failed';
            out.push({ key: 'density', kind: 'density', id: 'density', level: 2, hasKids: kids });
            if (open.has('density')) {
              if (phase === 'waiting') out.push({ key: 'density:loading', kind: 'loading', id: '', level: 3 });
              else for (const v of shown) volumeRows(v, 3);
            }
          }
        }
      } else for (const v of volumes) volumeRows(v, 0);
      out.push({ key: 'static:measurements', kind: 'measurements', id: 'static:measurements', level: 0 });
      const q = query.trim().toLowerCase();
      if (!q) return keep(out);
      // A search lists the matching rows flat, open or not.
      const all: RowDesc[] = [];
      for (const v of shown) {
        all.push({ key: `q:${v.id}`, kind: 'volume', id: v.id, level: 0 });
        for (const r of reprs.filter((x) => x.volume === v.id)) {
          all.push({ key: `q:${r.id}`, kind: 'repr', id: r.id, level: 0 });
        }
      }
      const text = (r: RowDesc) => {
        if (r.kind === 'volume') return volumeFacts(m.volume(r.id)!) + m.volume(r.id)!.label;
        const x = reprs.find((y) => y.id === r.id)!;
        return `${reprLabel(x.type)} ${reprFacts(m, x)}`;
      };
      return keep(all.filter((r) => text(r).toLowerCase().includes(q)));
    },
  );
}

const reprIcon = (r: Repr): IconName => reprTypes.find((t) => t.value === r.type)?.icon ?? 'volume';

/** The eye of a row: shown on the row's hover or focus, always while the node is hidden (styles §8.5, `rowState`). */
function Eye(props: { visible: ReadonlyState<boolean>; label: string; onClick(): void }) {
  return (
    <Button
      variant="ghost"
      size="xs"
      title={props.label}
      rowState={derive(props.visible, (v) => !v)}
      onClick={(e) => (e.stopPropagation(), props.onClick())}
      icon={
        <Show when={props.visible} fallback={() => <Icon name="eye-off" />}>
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
      onClick={(e) => {
        e.stopPropagation();
        const el = e.currentTarget as HTMLElement;
        const r = el.getBoundingClientRect();
        openContextMenu(
          el.closest<HTMLElement>('.msui-root') ?? document.body,
          { x: r.left, y: r.bottom },
          props.items(),
        );
      }}
    />
  );
}

/** A level's color as a mark on its row (a data color, `ColorTile` without a press: always shown). */
function LevelColor(props: { color: ReadonlyState<number | undefined> }) {
  return (
    <Show when={derive(props.color, (c) => (c === undefined ? undefined : colorToHex(c)))}>
      {(hex) => <ColorTile colors={[hex]} label="Level color" />}
    </Show>
  );
}

/** A mark that is not a button (a state), always shown, its meaning in its tooltip (the Panel pattern's). */
function Mark(props: { icon: 'loader-circle'; tip: string }) {
  return (
    <span data-tip={props.tip}>
      <Icon name={props.icon} size={12} label={props.tip} />
    </span>
  );
}

export function addItems(m: VolumeMock, volume: string): ContextMenuItem[] {
  return reprTypes.map((t) => ({
    id: `add-${t.value}`,
    label: t.label,
    icon: t.icon,
    run: () => m.run('volume.set-representation', { volume, type: t.value }),
  }));
}

export function volumeMenu(m: VolumeMock, v: VolumeData): ContextMenuItem[] {
  return [
    { id: 'add', label: 'Add representation', icon: 'plus', run: () => {}, items: addItems(m, v.id) },
    {
      id: 'remove',
      label: 'Remove',
      icon: 'trash-2',
      separated: true,
      disabled: v.streamed ? 'A streamed channel: switch it off in Density.' : undefined,
      run: () => m.run('volume.remove', { node: v.id }),
    },
  ];
}

export function reprMenu(m: VolumeMock, r: Repr): ContextMenuItem[] {
  return [{ id: 'remove', label: 'Remove', icon: 'trash-2', run: () => m.run('volume.remove', { node: r.id }) }];
}

function densityMenu(m: VolumeMock): ContextMenuItem[] {
  return [
    {
      id: 'retry',
      label: 'Stream again',
      icon: 'refresh-cw',
      run: () => m.run('volume.set-streaming', { structure: '1cbs', retry: true }),
    },
  ];
}

function rowView(m: VolumeMock, d: RowDesc): TreeRowView {
  if (d.kind === 'loading') return { icon: 'loader-circle', label: 'Loading…', busy: true };
  if (d.kind === 'repr') {
    const repr = m.repr(d.id);
    const r0 = repr.value!;
    const visible = derive(repr, (r) => !!r?.visible);
    return {
      // The icon follows the type (a type change keeps the row).
      icon: (
        <For each={derive(repr, (r) => (r ? [reprIcon(r)] : []))} by={(n) => n}>
          {(n) => <Icon name={n} />}
        </For>
      ),
      label: derive(repr, (r) => (r ? reprLabel(r.type) : '')),
      description: derive([repr, m.unit], (r) => (r ? reprFacts(m, r) : '')),
      muted: derive(visible, (v) => !v),
      trailing: (
        <>
          <LevelColor color={derive(repr, (r) => (r ? VolumeMock.levelColor(r) : undefined))} />
          <Eye
            visible={visible}
            label={`Show or hide ${reprLabel(r0.type)}`}
            onClick={() => m.run('volume.set-visibility', { node: d.id, visible: !visible.value })}
          />
          <More label={`More for ${reprLabel(r0.type)}`} items={() => reprMenu(m, repr.value!)} />
        </>
      ),
    };
  }
  if (d.kind === 'volume') {
    const v = m.volume(d.id)!;
    const visible = derive(m.hidden, (h) => !h.has(v.id));
    return {
      icon: 'volume',
      label: v.label,
      description: volumeFacts(v),
      muted: derive(visible, (x) => !x),
      trailing: (
        <>
          <Eye
            visible={visible}
            label={`Show or hide ${v.label}`}
            onClick={() => m.run('volume.set-visibility', { node: v.id, visible: !visible.value })}
          />
          <More label={`More for ${v.label}`} items={() => volumeMenu(m, v)} />
        </>
      ),
    };
  }
  if (d.kind === 'density') {
    const visible = derive(m.hidden, (h) => !h.has('density'));
    return {
      icon: 'volume',
      label: 'Density',
      description: densityFacts(m),
      muted: derive(visible, (x) => !x),
      trailing: (
        <>
          <Show when={derive(m.phase, (p) => p === 'waiting')}>
            {() => <Mark icon="loader-circle" tip="Streaming" />}
          </Show>
          <Eye
            visible={visible}
            label="Show or hide the density"
            onClick={() => m.run('volume.set-visibility', { node: 'density', visible: !visible.value })}
          />
          <More label="More for Density" items={() => densityMenu(m)} />
        </>
      ),
    };
  }
  const s = staticRows[d.id];
  return { icon: s.icon, label: s.label, description: s.facts };
}

export function VolumeTree(props: { mock: VolumeMock }) {
  const { mock: m } = props;
  const rows = rowsOf(m);
  const setOpen = (id: string, open: boolean) => {
    const next = new Set(m.expanded.value);
    if (open) next.add(id);
    else next.delete(id);
    m.expanded.set(next);
  };
  const pickable = (r: RowDesc) => r.kind !== 'loading';
  const searching = derive(m.query, (q) => !!q.trim());
  const menu = (r: RowDesc, at: { x: number; y: number }, anchor: HTMLElement) => {
    const items =
      r.kind === 'volume'
        ? volumeMenu(m, m.volume(r.id)!)
        : r.kind === 'repr'
          ? reprMenu(m, m.repr(r.id).value!)
          : r.kind === 'density'
            ? densityMenu(m)
            : undefined;
    if (items) openContextMenu(anchor.closest<HTMLElement>('.msui-root') ?? document.body, at, items);
  };
  return (
    <Show when={derive(rows, (r) => (r.length ? 'tree' : 'no-match'))}>
      {(what) =>
        what === 'tree' ? (
          <Tree
            rows={rows}
            rowKey={(r) => r.key}
            level={(r) => r.level}
            expandable={(r) => !!r.hasKids}
            expanded={m.expanded}
            onToggle={(r, open) => setOpen(r.id, open)}
            selected={derive([m.picked, searching], (p, q) => (q && p ? `q:${p}` : p))}
            onPick={(r) => pickable(r) && m.plugin.commands.run('scene.pick', { node: r.id })}
            onMenu={menu}
            aria-label="Scene"
            edge
            render={(r) => rowView(m, r)}
          />
        ) : (
          <ViewEmpty action={<Button onClick={() => m.query.set('')}>Clear</Button>}>
            Nothing matches '{m.query.value}'.
          </ViewEmpty>
        )
      }
    </Show>
  );
}
