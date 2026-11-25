/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Selection mock's views: a fake canvas of clickable residues implementing the gesture matrix, the selection bar
// over it (a toolbar pill with Restore after a clear), and the Selection panel: the selection (a summary block) and the
// actions on it, each a folded well whose Apply runs its command with `{ selection: true }` as the target
// (views.md Selection, selection.md "Acting on the selection"). Drawn only from `@molstar/ui`'s components.

import { colorToHex } from '@molstar/ui/components/color/color-picker';
import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { ActionFooter } from '@molstar/ui/components/action-footer/action-footer';
import { Button } from '@molstar/ui/components/button/button';
import { Caption } from '@molstar/ui/components/caption/caption';
import { type ContextMenuItem, openContextMenu } from '@molstar/ui/components/context-menu/context-menu';
import { Expandable } from '@molstar/ui/components/expandable/expandable';
import { Icon, type IconName } from '@molstar/ui/components/icon/icon';
import { ParamsForm } from '@molstar/ui/components/params/params-form';
import { Segmented, type SegmentedOption } from '@molstar/ui/components/segmented/segmented';
import { ColorTile, type SwatchOption, Swatches } from '@molstar/ui/components/swatches/swatches';
import { TextInput } from '@molstar/ui/components/text-input/text-input';
import {
  Toolbar,
  type ToolbarFace,
  type ToolbarGroup,
  type ToolbarMenuRow,
} from '@molstar/ui/components/toolbar/toolbar';
import { installTooltips } from '@molstar/ui/components/tooltip/tooltip';
import { type Child, domView, effect, For, onCleanup, Show } from '@molstar/ui/dom';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import { ShellModel, type ShellViewDef } from '@molstar/ui/shell/shell-model';
import { ViewEmpty, ViewError, ViewFrame, ViewHeading, ViewRow, ViewStack } from '@molstar/ui/shell/view-frame';
import { StatusLine } from '@molstar/ui/status/status-line';
import {
  addressOf,
  atomsOf,
  byId,
  chainColor,
  type ClickMode,
  focusColor,
  type Granularity,
  hoverColor,
  isMac,
  type Kind,
  type Layer,
  type LayerKind,
  labelOf,
  ligandColor,
  type MeasureKind,
  measureNeeds,
  residues,
  restoreToastMs,
  SelectionMock,
  selectionColor,
  swatchNames,
  swatches,
  themeNames,
  themes,
  withTarget,
} from './selection-mock.js';

const mod = isMac() ? '⌘' : 'Ctrl';

/** The representation types as the type strip (the common types: `viewerSpec.inspector.commonTypes`). */
const kindOptions: SegmentedOption<Kind>[] = [
  { value: 'cartoon', label: 'Cartoon', icon: 'cartoon' },
  { value: 'ball-and-stick', label: 'Ball & stick', icon: 'ball-and-stick' },
  { value: 'spacefill', label: 'Spacefill', icon: 'spacefill' },
  { value: 'molecular-surface', label: 'Surface', icon: 'surface' },
];

const kindNames: [Kind, string][] = kindOptions.map((o) => [o.value, o.label]);

/** The color shortcuts: eight colors and the three themes, as painted tiles (data colors). */
const colorOptions: SwatchOption<string>[] = [
  ...swatches.map((c, i) => ({ value: `c:${c}`, label: swatchNames[i], colors: [c] })),
  { value: 't:chain-id', label: themeNames['chain-id'], colors: [chainColor.A, chainColor.B] },
  { value: 't:residue-name', label: themeNames['residue-name'], colors: swatches.slice(0, 5) },
  { value: 't:uniform', label: themeNames.uniform, colors: ['#bab0ac'], dot: true },
];

const rootOf = (el: Element) => el.closest<HTMLElement>('.msui-root') ?? document.body;

// --- The canvas ---

function look(m: SelectionMock, id: string, layers: readonly Layer[]) {
  const r = byId.get(id)!;
  let color = r.ligand ? ligandColor : chainColor[r.chain];
  let alpha = 1;
  let glow = false;
  for (const l of layers) {
    if (!l.ids.includes(id)) continue;
    if (l.kind === 'color') color = l.theme ? (themes[l.theme] ?? themes['chain-id'])(r) : (l.color ?? color);
    else if (l.kind === 'transparency') alpha = 1 - (l.amount ?? 0);
    else if (l.kind === 'glow') glow = !!l.amount;
  }
  return { color, alpha, glow };
}

function dotStyle(m: SelectionMock, id: string) {
  const r = byId.get(id)!;
  return derive(
    [m.selected, m.layers, m.hidden, m.kinds, m.hover, m.focusIds],
    (sel, layers, hidden, kinds, hover, focus) => {
      const kind = kinds.get(id) ?? (r.ligand ? 'ball-and-stick' : 'cartoon');
      const size =
        kind === 'spacefill' ? 1.9 : kind === 'molecular-surface' ? 2.4 : kind === 'ball-and-stick' ? 1.15 : 1;
      const { color, alpha, glow } = look(m, id, layers);
      const rings = [
        sel.has(id) ? `0 0 0 3px ${selectionColor}` : hover === id ? `0 0 0 3px ${hoverColor}` : '',
        glow ? `0 0 10px 4px ${color}` : '',
      ].filter(Boolean);
      const focused = focus.includes(id) ? `outline: 2px dashed ${focusColor}; outline-offset: 6px;` : '';
      const opacity = hidden.has(id) ? 0.12 : (kind === 'molecular-surface' ? 0.75 : 1) * alpha;
      return `left: ${r.x}%; top: ${r.y}%; width: calc(var(--dot) * ${size}); height: calc(var(--dot) * ${size}); background: ${color}; opacity: ${opacity}; border-radius: ${kind === 'cartoon' ? '3px' : '50%'}; ${rings.length ? `box-shadow: ${rings.join(', ')};` : ''} ${focused}`;
    },
  );
}

/** The fake canvas: residues as dots (data drawn in a 3D region); the pointer's press, drag and click. */
export function FakeCanvas(props: { mock: SelectionMock; dot?: string }) {
  const m = props.mock;
  let el!: HTMLElement;
  let down: { x: number; y: number; id?: string; type: string; moved: number } | undefined;
  let hold: ReturnType<typeof setTimeout> | undefined;
  const drag = new State('translate(0px, 0px)');
  onCleanup(() => clearTimeout(hold));

  const idAt = (e: Event) => (e.target as Element).closest('[data-res]')?.getAttribute('data-res') ?? undefined;
  const slop = (type: string) => (type === 'touch' ? m.touchSlopPx : m.slopPx.value);

  const atomMenu = (at: { x: number; y: number }, id: string | undefined) => {
    if (!id) return openContextMenu(rootOf(el), at, canvasMenu(m));
    m.hover.set(id);
    return openContextMenu(rootOf(el), at, atomMenuItems(m, id));
  };

  return (
    <div
      ref={(e: HTMLElement) => (el = e)}
      tabIndex={0}
      style={`position: relative; flex: 1; min-width: 0; --dot: ${props.dot ?? '14px'}; background: var(--msui-surface-sunken); outline: none; touch-action: none; user-select: none; overflow: hidden;`}
      onPointerDown={(e: PointerEvent) => {
        if (e.button !== 0) return;
        el.focus();
        down = { x: e.clientX, y: e.clientY, id: idAt(e), type: e.pointerType, moved: 0 };
        if (e.pointerType === 'touch') {
          // A long press opens the atom menu on release (interaction.md, Touch and pen).
          hold = setTimeout(() => {
            if (!down || down.moved > slop('touch')) return;
            const d = down;
            down = undefined;
            m.gesture.set('Long press: the atom menu');
            atomMenu({ x: d.x, y: d.y }, d.id);
          }, 500);
        }
      }}
      onPointerMove={(e: PointerEvent) => {
        if (down) {
          down.moved = Math.max(down.moved, Math.hypot(e.clientX - down.x, e.clientY - down.y));
          if (down.moved > slop(down.type)) {
            clearTimeout(hold);
            const dx = Math.max(-40, Math.min(40, e.clientX - down.x));
            const dy = Math.max(-40, Math.min(40, e.clientY - down.y));
            drag.set(`translate(${dx}px, ${dy}px)`);
          }
        }
        const id = idAt(e);
        if (m.hover.value !== id) m.hover.set(id);
      }}
      onPointerLeave={() => m.hover.set(undefined)}
      onPointerUp={(e: PointerEvent) => {
        clearTimeout(hold);
        const d = down;
        down = undefined;
        drag.set('translate(0px, 0px)');
        if (!d || e.button !== 0) return;
        if (d.moved > slop(d.type)) {
          m.gesture.set(
            `Press moved ${Math.round(d.moved)} px (slop ${slop(d.type)} px): a rotate, the selection is untouched`,
          );
          return;
        }
        m.click(d.id, { shift: e.shiftKey, toggle: e.metaKey || e.ctrlKey });
      }}
      onPointerCancel={() => {
        down = undefined;
        clearTimeout(hold);
        drag.set('translate(0px, 0px)');
      }}
      onDblClick={(e: MouseEvent) => {
        const id = idAt(e);
        if (!id) return;
        m.focus(m.expand(id));
        m.gesture.set(`Double-click: focuses ${labelOf(m.expand(id))}`);
      }}
      onContextMenu={(e: MouseEvent) => {
        e.preventDefault();
        const id = idAt(e);
        m.gesture.set(id ? 'Right-click on a residue: the atom menu' : 'Right-click on empty canvas: the canvas menu');
        atomMenu({ x: e.clientX, y: e.clientY }, id);
      }}
      onKeyDown={(e: KeyboardEvent) => {
        // Escape closes the innermost thing (a menu closes itself first), then the selection, with Restore.
        if (e.key === 'Escape') {
          if (m.clear()) m.gesture.set('Escape: selection.clear (the camera is never reset)');
        }
      }}
    >
      <div style={derive(drag, (t) => `position: absolute; inset: 0; transform: ${t}; transition: transform 160ms;`)}>
        <svg
          viewBox="0 0 100 100"
          preserveAspectRatio="none"
          style="position: absolute; inset: 0; width: 100%; height: 100%; pointer-events: none;"
        >
          {['A', 'B'].map((c) => (
            <polyline
              fill="none"
              stroke="var(--msui-line-strong)"
              stroke-width="2"
              vector-effect="non-scaling-stroke"
              points={residues
                .filter((r) => r.chain === c && !r.ligand)
                .map((r) => `${r.x},${r.y}`)
                .join(' ')}
            />
          ))}
        </svg>
        {residues.map((r) => (
          <div
            data-res={r.id}
            style={derive(
              dotStyle(m, r.id),
              (s) => `position: absolute; transform: translate(-50%, -50%); cursor: pointer; ${s}`,
            )}
          />
        ))}
        {/* The ligand's atoms: the residue is the pick at residue granularity. */}
        {[
          [-1.5, 4],
          [1.8, 5],
          [0.2, 7.5],
        ].map(([dx, dy]) => (
          <div
            data-res="A:200"
            style={`position: absolute; left: ${64 + dx}%; top: ${17 + dy}%; width: 8px; height: 8px; transform: translate(-50%, -50%); border-radius: 50%; background: ${ligandColor}; cursor: pointer; opacity: 0.8;`}
          />
        ))}
      </div>
      {/* The hover label: the canvas's own tag (a floating label is the shell's, proposed). */}
      <div style="position: absolute; left: var(--msui-space-3); bottom: var(--msui-space-3); pointer-events: none;">
        <Show when={m.hover}>{(id) => <Caption label={labelOf([id])} value={`${byId.get(id)!.atoms} atoms`} />}</Show>
      </div>
    </div>
  );
}

// --- The menus ---

const colorLayer = (m: SelectionMock, ids: readonly string[], color: string) =>
  m.run('representation.add-layer', withTarget(ids, { kind: 'color', color }));

function colorItems(m: SelectionMock, ids: readonly string[]): ContextMenuItem[] {
  return swatches.map((c, i) => ({ id: `color-${i}`, label: swatchNames[i], run: () => void colorLayer(m, ids, c) }));
}

function atomMenuItems(m: SelectionMock, id: string): ContextMenuItem[] {
  const r = byId.get(id)!;
  const here = [id];
  const chain = residues.filter((x) => x.chain === r.chain && !x.ligand).map((x) => x.id);
  const run = (cmd: string, ids: readonly string[], rest?: object) => () => m.run(cmd, withTarget(ids, rest));
  return [
    // gap: the context menu has no title row; a disabled first row stands in for the hovered target's label.
    { id: 'title', label: labelOf(here), disabled: 'The target under the pointer', run() {}, icon: 'crosshair' },
    { id: 'select', label: 'Select', run: () => m.run('selection.set', m.setArgs(m.expand(id))) },
    { id: 'add', label: 'Add to selection', run: run('selection.add', m.expand(id)) },
    { id: 'focus', label: 'Focus', run: () => m.focus(m.expand(id)) },
    { id: 'around', label: 'Show surroundings', run: () => m.focus(m.expand(id), 5) },
    {
      id: 'color',
      label: 'Color…',
      icon: 'palette',
      run() {},
      items: [
        { id: 'c-res', label: labelOf(here), run() {}, items: colorItems(m, here) },
        ...(r.ligand ? [] : [{ id: 'c-chain', label: `Chain ${r.chain}`, run() {}, items: colorItems(m, chain) }]),
      ],
    },
    {
      id: 'show',
      label: 'Show as…',
      run() {},
      items: kindNames.map(([type, label]) => ({
        id: type,
        label,
        run: run('representation.set', here, { type }),
      })),
    },
    { id: 'measure', label: 'Measure from here', icon: 'ruler', run: run('measurement.start', here) },
    { id: 'component', label: 'Make a component', run: run('component.add', here) },
    {
      id: 'copy',
      label: 'Copy address',
      separated: true,
      icon: 'copy',
      run: run('target.copy-address', here, { address: addressOf(here) }),
    },
    // An extension's row (extensions.md, place "atom menu").
    { id: 'ext', label: 'Validation: 2 issues…', separated: true, run: run('ext:validation.show', here) },
  ];
}

function canvasMenu(m: SelectionMock): ContextMenuItem[] {
  return [
    { id: 'reset', label: 'Reset camera', shortcut: 'R', run: () => m.run('camera.reset') },
    { id: 'back', label: 'Back', run: () => m.run('camera.back') },
    { id: 'all', label: 'Select all', separated: true, run: () => m.selectAll() },
    { id: 'clear', label: 'Clear selection', shortcut: 'Esc', run: () => void m.clear() },
    { id: 'shot', label: 'Screenshot', separated: true, run: () => m.run('canvas.screenshot') },
  ];
}

// --- The toolbar's mode and granularity ---

const pickIcon: Record<Granularity, IconName> = { residue: 'pick-residue', chain: 'pick-chain' };
const cap = (s: string) => s[0].toUpperCase() + s.slice(1);

/** One of a single choice as menu rows: the current one in the picked state. */
function choiceRows<T extends string>(
  value: State<T>,
  group: string,
  heading: string,
  options: readonly (readonly [T, string, IconName?])[],
  set: (v: T) => void,
): ToolbarMenuRow[] {
  return options.map(([id, label, icon], i) => ({
    id: `${group}-${id}`,
    label,
    ...(icon ? { icon } : {}),
    group,
    ...(i === 0 ? { heading } : {}),
    choice: true,
    pressed: derive(value, (v) => v === id),
    run: () => set(id),
  }));
}

/** The click mode and what a click picks: one select button, its picking level a badge, both choices in its menu. */
export function ModeToolbar(props: { mock: SelectionMock }) {
  const m = props.mock;
  const groups: ToolbarGroup[] = [
    {
      id: 'click',
      label: 'Click',
      items: [
        {
          id: 'mode',
          icon: 'mouse-pointer-click',
          title: 'Select',
          face: derive(
            [m.mode, m.granularity],
            (mode, g): ToolbarFace => ({
              icon: 'mouse-pointer-click',
              title: mode === 'select' ? `Select: ${cap(g)}` : 'Interact',
            }),
          ),
          pressed: derive(m.mode, (x) => x === 'select'),
          badge: derive(m.granularity, (g) => pickIcon[g]),
          run: () => m.run('selection.set-mode', { mode: m.mode.value === 'select' ? 'interact' : 'select' }),
          menu: [
            ...choiceRows<ClickMode>(
              m.mode,
              'mode',
              'Click',
              [
                ['select', 'Select'],
                ['interact', 'Interact'],
              ],
              (mode) => void m.run('selection.set-mode', { mode }),
            ),
            ...choiceRows<Granularity>(
              m.granularity,
              'picks',
              'Picks',
              [
                ['residue', 'Residue', 'pick-residue'],
                ['chain', 'Chain', 'pick-chain'],
              ],
              (granularity) => void m.run('selection.set-granularity', { granularity }),
            ),
          ],
        },
      ],
    },
  ];
  return <Toolbar groups={groups} grouping="separators" elevated menuSide="below" aria-label="Selecting" />;
}

// --- The selection bar ---

const structureLines = 3; // viewerSpec.selection.namedStructures

/** The summary's per-structure lines: the first three named, the rest counted. */
export function structureRows(m: SelectionMock): { name: string; text: string }[] {
  const per = m.summary.value.perStructure;
  const rows = per.slice(0, structureLines).map((p) => ({ name: p.structure, text: `${p.structure}: ${p.label}` }));
  if (per.length > structureLines) rows.push({ name: '+', text: `+ ${per.length - structureLines} more structures` });
  return rows;
}

/** The quick subset of the actions, over the canvas; its More opens the matching section of the panel. */
export function SelectionBar(props: { mock: SelectionMock; compact?: boolean }) {
  const m = props.mock;
  // Color and Show as open their section of the Selection tab (the exception to ux-principles §3: the selection has a
  // panel of its own, where the choice is made with its preview and its layers).
  const act = (cmd: string, rest?: object) => m.run(cmd, m.selArgs(rest));

  const bar = derive([m.summary, m.focusIds], (s, focus): ToolbarGroup[] => [
    {
      id: 'selection',
      label: 'Selection',
      items: [
        {
          id: 'summary',
          icon: 'mouse-pointer-2',
          title: s.label,
          ...(props.compact ? {} : { caption: s.label }),
          menu: summaryMenu(m, s.perStructure.length),
        },
      ],
    },
    {
      id: 'actions',
      label: 'Actions',
      items: [
        {
          id: 'color',
          icon: 'palette',
          title: 'Color: opens the Selection tab at Color',
          run: () => m.openSection('color'),
        },
        {
          id: 'show',
          icon: 'box',
          title: 'Show as: opens the Selection tab at Show as',
          run: () => m.openSection('show'),
        },
        { id: 'hide', icon: 'eye-off', title: 'Hide', run: () => act('representation.hide') },
      ],
    },
    {
      id: 'end',
      label: 'Clear',
      items: [
        ...(focus.length
          ? [{ id: 'unfocus', icon: 'scan' as const, title: 'Unfocus', run: () => void m.run('focus.clear') }]
          : []),
        {
          id: 'clear',
          icon: 'x',
          title: 'Clear',
          run: () => m.clear(),
        },
      ],
    },
  ]);

  return (
    <>
      <Show when={derive([m.summary, m.toast], (s, t) => !s.empty && !t)}>
        {() => (
          <div
            style="position: absolute; right: var(--msui-space-3); bottom: var(--msui-space-3);"
            data-mock="selection-bar"
          >
            <Toolbar groups={bar} grouping="separators" elevated menuSide="above" aria-label="Selection actions" />
          </div>
        )}
      </Show>
      <RestoreToast mock={m} />
    </>
  );
}

function summaryMenu(m: SelectionMock, structures: number): ToolbarMenuRow[] {
  return [
    ...structureRows(m).map((r) => ({
      id: `s-${r.name}`,
      label: r.text,
      group: 'structures',
      ...(r.name === structureRows(m)[0]?.name && structures > 0 ? { heading: 'In the selection' } : {}),
      disabled: true,
    })),
    { id: 'focus', label: 'Focus', icon: 'focus' as const, group: 'acts', run: () => void m.focusSelection() },
    { id: 'component', label: 'Make a component', group: 'acts', run: () => m.openSection('component') },
    { id: 'measure', label: 'Measure', icon: 'ruler' as const, group: 'acts', run: () => m.openSection('measure') },
    { id: 'clip', label: 'Clip…', group: 'acts', run: () => m.openSection('clip') },
    {
      id: 'more',
      label: 'More in Selection',
      group: 'more',
      run: () => m.run('view.show-section', { section: 'selection' }),
    },
  ];
}

/** "Selection cleared · Restore", in the bar's place for `config.selection.restoreToastMs` (A5). */
function RestoreToast(props: { mock: SelectionMock }) {
  const m = props.mock;
  const groups: ToolbarGroup[] = [
    {
      id: 'restore',
      label: 'Selection cleared',
      items: [
        {
          id: 'restore',
          icon: 'undo-2',
          title: `Restore the selection (shown for ${restoreToastMs / 1000} s)`,
          caption: 'Selection cleared · Restore',
          run: () => m.restore(),
        },
      ],
    },
  ];
  return (
    <Show when={derive([m.toast, m.summary], (t, s) => t && s.empty)}>
      {() => (
        <div
          style="position: absolute; right: var(--msui-space-3); bottom: var(--msui-space-3);"
          data-mock="restore-toast"
        >
          <Toolbar groups={groups} grouping="separators" elevated menuSide="above" aria-label="Restore" />
        </div>
      )}
    </Show>
  );
}

// --- A docked view ---

let nextView = 0;

/** A real view frame at a docked panel's width (the shell hosts it in the built viewer). */
export function PanelFrame(props: {
  title: string;
  kind?: string | ReadonlyState<string>;
  actions?: () => Child;
  width?: number;
  body: () => Child;
}) {
  const shell = new ShellModel();
  const id = `struct-selection-mock-${nextView++}`;
  const def: ShellViewDef = {
    id,
    title: props.title,
    kind: props.kind,
    icon: 'mouse-pointer-2',
    actions: props.actions ? domView(props.actions) : undefined,
    render: domView(props.body),
  };
  shell.registerViews([def]);
  return (
    <div
      ref={(el: HTMLElement) => onCleanup(installTooltips(el))}
      data-tip-edge="right"
      style={`display: flex; flex-direction: column; flex: none; width: ${props.width ?? 340}px; min-height: 0; background: var(--msui-surface); box-shadow: 1px 0 0 var(--msui-line);`}
    >
      <ViewFrame shell={shell} ref={id} def={def} placement="docked" />
    </div>
  );
}

// --- The Selection panel ---

/**
 * What a section says after its Apply ("Colored 8 residues"), and a check on what was typed (a name left empty: in
 * place, `invalid`); both clear with the selection. A run that failed otherwise (a measure with the wrong number of
 * points, a superposition in one structure) is posted to the stage's status line with its hint and Retry, never in the
 * section (visual-language.md B9).
 */
function outcome(m: SelectionMock) {
  const said = new State<string | undefined>(undefined);
  const failed = new State<string | undefined>(undefined);
  effect(m.summary, () => {
    said.set(undefined);
    failed.set(undefined);
  });
  const run = (id: string, args: object) => {
    const r = m.run(id, args);
    failed.set(r.ok || r.class !== 'invalid' ? undefined : r.message);
    if (!r.ok && r.class !== 'invalid') {
      m.status.post(r.message, 'error', { detail: r.hint, actions: [{ label: 'Retry', run: () => run(id, args) }] });
    }
    said.set(r.ok ? ((r.value as string | undefined) ?? 'Done') : undefined);
    return r;
  };
  /** The footer's quiet line: what was just done, else what the section would act on. */
  const info = derive([said, m.summary], (s, sum) => s ?? (sum.empty ? 'Select something first' : sum.label));
  return { run, info, failed };
}

const Failed = (props: { failed: State<string | undefined> }) => (
  <Show when={props.failed}>{(message) => <ViewError>{message}</ViewError>}</Show>
);

const empty = (m: SelectionMock) => derive(m.summary, (s) => s.empty);

function ColorSection(props: { mock: SelectionMock; open: ReadonlyState<boolean>; onToggle: (o: boolean) => void }) {
  const m = props.mock;
  const { run, info, failed } = outcome(m);
  const kind = new State<LayerKind>('color');
  const pick = new State<string>(colorOptions[0].value);
  // Uniform's own color, set in place from its dotted tile (the color picker over the panel: styles §6).
  const uniform = new State<number>(0xbab0ac);
  const forms = {
    transparency: new ParamsFormModel({
      amount: PD.Numeric(50, { min: 0, max: 100, step: 1 }, { label: 'Transparency' }),
    }),
    glow: new ParamsFormModel({
      glow: PD.Boolean(true, { label: 'Glow' }),
      strength: PD.Numeric(1, { min: 0, max: 3, step: 0.1 }, { label: 'Strength' }),
    }),
    material: new ParamsFormModel({
      material: PD.Select(
        'plastic',
        [
          ['plastic', 'Plastic'],
          ['metallic', 'Metallic'],
          ['matte', 'Matte'],
        ],
        { label: 'Material' },
      ),
    }),
  };
  const apply = () => {
    const k = kind.value;
    if (k === 'color') {
      const v = pick.value;
      run(
        'representation.add-layer',
        m.selArgs(
          v === 't:uniform'
            ? { kind: k, color: colorToHex(uniform.value) }
            : v.startsWith('c:')
              ? { kind: k, color: v.slice(2) }
              : { kind: k, theme: v.slice(2) },
        ),
      );
    } else if (k === 'transparency')
      run('representation.add-layer', m.selArgs({ kind: k, amount: forms.transparency.values.value.amount / 100 }));
    else if (k === 'glow')
      run(
        'representation.add-layer',
        m.selArgs({ kind: k, amount: forms.glow.values.value.glow ? forms.glow.values.value.strength : 0 }),
      );
    else run('representation.add-layer', m.selArgs({ kind: k, material: forms.material.values.value.material }));
  };
  return (
    <Expandable
      title="Color, transparency, glow"
      open={props.open}
      onToggle={props.onToggle}
      trailing={derive(m.layers, (l) => (l.length ? `${l.length} applied` : ''))}
      footer={() => (
        <ActionFooter
          label="Apply"
          info={info}
          disabled={empty(m)}
          onApply={apply}
          onReset={() => {
            pick.set(colorOptions[0].value);
            forms.transparency.reset();
            forms.glow.reset();
            forms.material.reset();
          }}
          secondary={{ label: 'Clear all', onClick: () => void m.run('representation.clear-layers') }}
        />
      )}
    >
      {() => (
        <ViewStack>
          <div class="msui-block">
            <Segmented<LayerKind>
              aria-label="Change"
              options={[
                { value: 'color', label: 'Color' },
                { value: 'transparency', label: 'Transparency' },
                { value: 'glow', label: 'Glow' },
                { value: 'material', label: 'Material' },
              ]}
              value={kind}
            />
          </div>
          <Show when={derive(kind, (k) => k === 'color')}>
            {() => (
              <div class="msui-block">
                <Swatches
                  label="Color"
                  options={colorOptions}
                  value={pick}
                  color={{ value: uniform, onChange: (c) => uniform.set(c) }}
                />
              </div>
            )}
          </Show>
          <Show when={derive(kind, (k) => k === 'transparency')}>
            {() => <ParamsForm form={forms.transparency} units={{ amount: '%' }} />}
          </Show>
          <Show when={derive(kind, (k) => k === 'glow')}>{() => <ParamsForm form={forms.glow} />}</Show>
          <Show when={derive(kind, (k) => k === 'material')}>{() => <ParamsForm form={forms.material} />}</Show>
          <Failed failed={failed} />
          <Show when={derive(m.layers, (l) => l.length > 0)}>
            {() => (
              <>
                <ViewHeading>Layers</ViewHeading>
                <For each={m.layers} by={(l) => l.id}>
                  {(l) => (
                    <ViewRow
                      icon={
                        l.kind === 'color' ? (
                          // The layer's color (a theme's first stop): `ColorTile`, a mark in the row's slot.
                          <ColorTile
                            colors={[l.color ?? themes[l.theme ?? 'chain-id'](byId.get(l.ids[0])!)]}
                            label={`${cap(l.kind)} ${l.value}`}
                          />
                        ) : (
                          <Icon name={l.kind === 'glow' ? 'sparkles' : l.kind === 'material' ? 'layers' : 'eye'} />
                        )
                      }
                      label={l.where}
                      description={`${cap(l.kind)}: ${l.value}`}
                      trailing={
                        <Button
                          size="xs"
                          variant="ghost"
                          icon={<Icon name="x" />}
                          title="Remove"
                          onClick={() => void m.run('representation.remove-layer', { layer: l.id })}
                        />
                      }
                    />
                  )}
                </For>
              </>
            )}
          </Show>
        </ViewStack>
      )}
    </Expandable>
  );
}

function ShowAsSection(props: { mock: SelectionMock; open: ReadonlyState<boolean>; onToggle: (o: boolean) => void }) {
  const m = props.mock;
  const { run, info, failed } = outcome(m);
  const type = new State<Kind>('cartoon');
  const mode = new State<'add' | 'replace'>('replace');
  const modeForm = new ParamsFormModel(
    {
      mode: PD.Select(
        'replace',
        [
          ['replace', 'Replace'],
          ['add', 'Add'],
        ],
        { label: 'Mode' },
      ),
    },
    { mode: 'replace' },
    { onChange: (next) => mode.set((next as { mode: 'add' | 'replace' }).mode) },
  );
  return (
    <Expandable
      title="Show as"
      open={props.open}
      onToggle={props.onToggle}
      footer={() => (
        <ActionFooter
          label={derive(mode, (x) => (x === 'add' ? 'Add' : 'Replace'))}
          info={info}
          disabled={empty(m)}
          onApply={() => void run('representation.set', m.selArgs({ type: type.value, mode: mode.value }))}
          onReset={() => {
            type.set('cartoon');
            modeForm.reset();
            mode.set('replace');
          }}
        />
      )}
    >
      {() => (
        <ViewStack>
          <div class="msui-block">
            <Segmented<Kind> label="Type" options={kindOptions} value={type} iconOnly size="lg" />
          </div>
          {/* Rarely changed: the form's, below the type strip (the quick section holds only the often used). */}
          <ParamsForm form={modeForm} />
          <Failed failed={failed} />
        </ViewStack>
      )}
    </Expandable>
  );
}

function ComponentSection(props: {
  mock: SelectionMock;
  open: ReadonlyState<boolean>;
  onToggle: (o: boolean) => void;
}) {
  const m = props.mock;
  const { run, info, failed } = outcome(m);
  const form = new ParamsFormModel({
    name: PD.Text('', { label: 'Name' }),
    type: PD.Select(
      'none',
      [
        ['none', 'None'],
        ['polymer', 'Polymer'],
        ['ligand', 'Ligand'],
        ['pocket', 'Pocket'],
      ],
      { label: 'Type' },
    ),
  });
  // The name starts from the selection's words ("8 residues").
  effect(m.summary, (s) => form.set('name', s.empty ? '' : s.label));
  return (
    <Expandable
      title="Make a component"
      open={props.open}
      onToggle={props.onToggle}
      footer={() => (
        <ActionFooter
          label="Add"
          info={info}
          disabled={empty(m)}
          onApply={() => void run('component.add', m.selArgs(form.values.value))}
          onReset={() => form.reset()}
        />
      )}
    >
      {() => (
        <ViewStack>
          <ParamsForm form={form} />
          <Failed failed={failed} />
        </ViewStack>
      )}
    </Expandable>
  );
}

const measureKinds: [MeasureKind, string][] = [
  ['distance', 'Distance'],
  ['angle', 'Angle'],
  ['dihedral', 'Dihedral'],
  ['label', 'Label'],
];

function MeasureSection(props: { mock: SelectionMock; open: ReadonlyState<boolean>; onToggle: (o: boolean) => void }) {
  const m = props.mock;
  const { run, failed } = outcome(m);
  const kind = new State<MeasureKind>('distance');
  const count = derive(m.summary, () => m.ids.length);
  // The kind the count fits is picked (a pick of another stays until the selection changes).
  effect(count, (n) => {
    const fit = measureKinds.find(([k]) => measureNeeds[k] === n)?.[0];
    if (fit) kind.set(fit);
  });
  const unmet = derive([kind, count], (k, n) =>
    n === measureNeeds[k]
      ? undefined
      : `A ${k} needs ${measureNeeds[k]} point${measureNeeds[k] > 1 ? 's' : ''}, ${n} picked`,
  );
  return (
    <Expandable
      title="Measure and label"
      open={props.open}
      onToggle={props.onToggle}
      trailing={derive(m.measurements, (x) => (x.length ? `${x.length} made` : ''))}
      footer={() => (
        <ActionFooter
          label="Add"
          info={derive([unmet, m.summary], (u, s) => (s.empty ? 'Select something first' : (u ?? 'Ready')))}
          disabled={derive([unmet, m.summary], (u, s) => s.empty || !!u)}
          onApply={() => void run('measurement.add', m.selArgs({ kind: kind.value }))}
        />
      )}
    >
      {() => (
        <ViewStack>
          <Show when={derive(count, (n) => n > 0)}>
            {() => (
              <>
                <ViewHeading>Points</ViewHeading>
                <For
                  each={derive(m.summary, () => m.ids.slice(0, 4).map((id, i) => ({ id, n: i + 1 })))}
                  by={(p) => `${p.n}${p.id}`}
                >
                  {(p) => (
                    <ViewRow
                      icon="crosshair"
                      label={`${p.n}  ${labelOf([p.id])}`}
                      description={`${byId.get(p.id)!.atoms} atoms`}
                    />
                  )}
                </For>
                <Show when={derive(count, (n) => n > 4)}>
                  {() => <ViewRow label={derive(count, (n) => `+ ${n - 4} more`)} />}
                </Show>
              </>
            )}
          </Show>
          <Show when={count}>
            {(n) => (
              <div class="msui-block">
                <Segmented<MeasureKind>
                  aria-label="Measure"
                  options={measureKinds.map(([value, label]) => ({
                    value,
                    label,
                    disabled:
                      measureNeeds[value] === n
                        ? false
                        : `Needs ${measureNeeds[value]} point${measureNeeds[value] > 1 ? 's' : ''}, ${n} picked`,
                  }))}
                  value={kind}
                />
              </div>
            )}
          </Show>
          <Failed failed={failed} />
          <Show when={derive(m.measurements, (x) => x.length > 0)}>
            {() => (
              <>
                <ViewHeading>Measurements</ViewHeading>
                <For each={m.measurements} by={(x) => x.id}>
                  {(x) => (
                    <ViewRow
                      icon="ruler"
                      label={x.label}
                      description={`${cap(x.kind)} ${x.value}`}
                      trailing={
                        <Button
                          size="xs"
                          variant="ghost"
                          icon={<Icon name="x" />}
                          title="Remove"
                          onClick={() => void m.run('measurement.remove', { measurement: x.id })}
                        />
                      }
                    />
                  )}
                </For>
              </>
            )}
          </Show>
        </ViewStack>
      )}
    </Expandable>
  );
}

function ClipSection(props: { mock: SelectionMock; open: ReadonlyState<boolean>; onToggle: (o: boolean) => void }) {
  const m = props.mock;
  const { run, info, failed } = outcome(m);
  const mode = new State<'clip' | 'exclude'>('clip');
  return (
    <Expandable
      title="Clipping"
      open={props.open}
      onToggle={props.onToggle}
      footer={() => (
        <ActionFooter
          label="Apply"
          info={info}
          disabled={empty(m)}
          onApply={() => void run('clipping.add', m.selArgs({ mode: mode.value }))}
          onReset={() => mode.set('clip')}
        />
      )}
    >
      {() => (
        <ViewStack>
          <div class="msui-block">
            <Segmented<'clip' | 'exclude'>
              aria-label="Clip or exclude"
              options={[
                { value: 'clip', label: 'Clip to it' },
                { value: 'exclude', label: 'Exclude it' },
              ]}
              value={mode}
            />
          </div>
          <Failed failed={failed} />
        </ViewStack>
      )}
    </Expandable>
  );
}

function SuperposeSection(props: {
  mock: SelectionMock;
  open: ReadonlyState<boolean>;
  onToggle: (o: boolean) => void;
}) {
  const m = props.mock;
  const { run, failed } = outcome(m);
  const form = new ParamsFormModel({
    method: PD.Select(
      'sequence',
      [
        ['sequence', 'Sequence alignment'],
        ['structure', 'Structure alignment'],
        ['pairs', 'By residue pairs'],
      ],
      { label: 'Method' },
    ),
  });
  const parts = derive(m.summary, (s) =>
    s.perStructure.slice(0, 5).map((p) => ({
      name: p.structure,
      reason: m.noContribution.has(p.structure) ? 'nothing selected in it' : `contributes ${p.label}`,
      ok: !m.noContribution.has(p.structure),
    })),
  );
  const contributing = derive(parts, (p) => p.filter((x) => x.ok).length);
  const unmet = derive([contributing, m.summary], (n, s) =>
    s.empty ? 'Select something first' : n < 2 ? `Needs 2 structures with a selection, ${n} has one` : undefined,
  );
  return (
    <Expandable
      title="Superpose"
      open={props.open}
      onToggle={props.onToggle}
      footer={() => (
        <ActionFooter
          label="Superpose"
          info={derive(unmet, (u) => u ?? 'Ready')}
          disabled={derive(unmet, (u) => !!u)}
          onApply={() => void run('superposition.run', m.selArgs({ method: form.values.value.method }))}
          onReset={() => form.reset()}
        />
      )}
    >
      {() => (
        <ViewStack>
          <ParamsForm form={form} />
          <For each={parts} by={(p) => p.name + p.reason}>
            {(p) => <ViewRow icon={p.ok ? 'check' : 'circle-alert'} label={p.name} description={p.reason} />}
          </For>
          <Failed failed={failed} />
        </ViewStack>
      )}
    </Expandable>
  );
}

function FocusSection(props: { mock: SelectionMock; open: ReadonlyState<boolean>; onToggle: (o: boolean) => void }) {
  const m = props.mock;
  const { run, info, failed } = outcome(m);
  const form = new ParamsFormModel({
    surroundings: PD.Numeric(5, { min: 0, max: 15, step: 0.5 }, { label: 'Surroundings' }),
    interactions: PD.Boolean(true, { label: 'Show interactions' }),
    dim: PD.Boolean(false, { label: 'Dim the rest' }),
  });
  return (
    <Expandable
      title="Focus"
      open={props.open}
      onToggle={props.onToggle}
      trailing={derive(m.focusIds, (f) => (f.length ? 'focused' : ''))}
      footer={() => (
        <ActionFooter
          label="Focus"
          info={info}
          disabled={empty(m)}
          onApply={() => {
            const r = m.focusSelection({ surroundings: form.values.value.surroundings });
            if (!r.ok) run('focus.set', m.selArgs());
          }}
          onReset={() => form.reset()}
          secondary={{ label: 'Keep this view', onClick: () => void run('focus.keep', {}) }}
        />
      )}
    >
      {() => (
        <ViewStack>
          <ParamsForm form={form} units={{ surroundings: 'Å' }} />
          <Failed failed={failed} />
        </ViewStack>
      )}
    </Expandable>
  );
}

/** The summary's menu: the history, the named selections, and what changes the selection itself. */
function openSummaryMenu(m: SelectionMock, anchor: Element) {
  const history = [...m.history.value].reverse();
  const items: ContextMenuItem[] = [
    {
      id: 'previous',
      label: 'Previous selection',
      icon: 'undo-2',
      disabled: history.length ? undefined : 'No earlier selection yet',
      run: () => void m.run('selection.previous'),
    },
    {
      id: 'history',
      label: 'History',
      icon: 'history',
      disabled: history.length ? undefined : 'No earlier selection yet',
      run() {},
      items: history.map((s, index) => ({
        id: `h-${index}`,
        label: `${s.label} · ${s.perStructure.map((p) => p.structure).join(', ')}`,
        run: () => void m.run('selection.restore', { index }),
      })),
    },
    {
      id: 'named',
      label: 'Named selections',
      icon: 'save',
      run() {},
      items: [
        ...m.named.value.map((n) => ({
          id: `n-${n.name}`,
          label: n.name,
          run() {},
          items: [
            { id: 'apply', label: 'Apply', run: () => void m.run('selection.apply-named', { name: n.name }) },
            { id: 'remove', label: 'Remove', run: () => void m.run('selection.remove-named', { name: n.name }) },
          ],
        })),
        {
          id: 'save',
          label: 'Save as…',
          separated: m.named.value.length > 0,
          disabled: m.summary.value.empty ? 'Select something to name it' : undefined,
          run: () => m.naming.set(true),
        },
      ],
    },
    { id: 'invert', label: 'Invert', separated: true, run: () => void m.run('selection.invert') },
    { id: 'expand', label: 'Expand', run: () => void m.run('selection.expand') },
    { id: 'around', label: 'Around', run: () => void m.run('selection.around', m.selArgs({ radius: 5 })) },
  ];
  const r = anchor.getBoundingClientRect();
  openContextMenu(rootOf(anchor), { x: r.right, y: r.bottom + 4, alignEnd: true } as never, items);
}

/** The "Save as" row: a name and its Save, in the summary block while naming. */
function SaveAs(props: { mock: SelectionMock }) {
  const m = props.mock;
  const name = new State('');
  const save = () => {
    const r = m.run('selection.save-named', { name: name.value });
    if (r.ok) {
      name.set('');
      m.naming.set(false);
    }
  };
  return (
    <Show when={m.naming}>
      {() => (
        <div class="msui-block" style="display: flex; gap: var(--msui-space-2);">
          <TextInput
            size="sm"
            value={name}
            onInput={(v) => name.set(v)}
            placeholder="Name"
            aria-label="Name"
            onSubmit={save}
          />
          <Button size="sm" variant="primary" onClick={save}>
            Save
          </Button>
          <Button
            size="sm"
            variant="ghost"
            icon={<Icon name="x" />}
            title="Cancel"
            onClick={() => m.naming.set(false)}
          />
        </div>
      )}
    </Show>
  );
}

export function SelectionPanel(props: { mock: SelectionMock }) {
  const m = props.mock;
  // One open at a time (`viewerSpec.selection.oneOpen`), the first at the start; a "More" on the bar opens its section.
  const opened = new State<string | undefined>('color');
  effect(m.sectionRequest, (r) => r && opened.set(r.id));
  const section = (id: string) => ({
    open: derive(opened, (o) => o === id),
    onToggle: (open: boolean) => opened.set(open ? id : opened.value === id ? undefined : opened.value),
  });
  const kind = derive(m.summary, (s) =>
    s.empty ? '' : `${s.label} · ${s.perStructure.reduce((n, p) => n + p.count, 0).toLocaleString('en-US')} atoms`,
  );
  return (
    <PanelFrame
      title="Selection"
      kind={kind}
      actions={() => (
        <>
          <Button
            variant="ghost"
            size="sm"
            icon={<Icon name="locate" />}
            title="Focus"
            disabled={empty(m)}
            onClick={() => void m.focusSelection()}
          />
          <Button
            variant="ghost"
            size="sm"
            icon={<Icon name="x" />}
            title="Clear"
            disabled={empty(m)}
            onClick={() => void m.clear()}
          />
          <Button
            variant="ghost"
            size="sm"
            icon={<Icon name="ellipsis" />}
            title="History, named selections and more"
            onClick={(e: MouseEvent) => openSummaryMenu(m, e.currentTarget as Element)}
          />
        </>
      )}
      body={() => (
        <ViewStack gap="sections">
          <ViewStack>
            <Show
              when={derive(m.summary, (s) => !s.empty)}
              fallback={() => (
                <Show
                  when={derive(m.mode, (x) => x === 'interact')}
                  fallback={() => <ViewEmpty>Click atoms or residues, or type a target ({mod}K).</ViewEmpty>}
                >
                  {() => (
                    <ViewEmpty
                      action={
                        <Button
                          size="sm"
                          icon={<Icon name="mouse-pointer-click" />}
                          onClick={() => void m.run('selection.set-mode', { mode: 'select' })}
                        >
                          Select on the canvas
                        </Button>
                      }
                    >
                      Clicks on the canvas focus now. Switch to Select to pick atoms and residues, or pick residues in
                      the sequence.
                    </ViewEmpty>
                  )}
                </Show>
              )}
            >
              {() => (
                <For each={derive(m.summary, () => structureRows(m))} by={(r) => r.name + r.text}>
                  {(r) => (
                    <ViewRow
                      icon={r.name === '+' ? undefined : 'box'}
                      label={r.name === '+' ? r.text : r.name}
                      description={r.name === '+' ? undefined : r.text.slice(r.name.length + 2)}
                    />
                  )}
                </For>
              )}
            </Show>
            <SaveAs mock={m} />
          </ViewStack>
          <ViewStack gap="sections">
            <ColorSection mock={m} {...section('color')} />
            <ShowAsSection mock={m} {...section('show')} />
            <ComponentSection mock={m} {...section('component')} />
            <MeasureSection mock={m} {...section('measure')} />
            <ClipSection mock={m} {...section('clip')} />
            <SuperposeSection mock={m} {...section('superpose')} />
            <FocusSection mock={m} {...section('focus')} />
          </ViewStack>
        </ViewStack>
      )}
    />
  );
}

/** The stage: the canvas, its mode toolbar, the bar and the gesture readout. */
export function SelectionStage(props: { mock: SelectionMock; compact?: boolean }) {
  const m = props.mock;
  return (
    <div
      ref={(el: HTMLElement) => onCleanup(installTooltips(el))}
      style="position: relative; flex: 1; min-width: 0; display: flex;"
    >
      <FakeCanvas mock={m} dot={props.compact ? '9px' : '14px'} />
      <div style="position: absolute; left: var(--msui-space-3); top: var(--msui-space-3);">
        <ModeToolbar mock={m} />
      </div>
      <div
        style="position: absolute; left: var(--msui-space-3); top: 52px; max-width: 60%; pointer-events: none;"
        data-mock="gesture"
      >
        <Caption label="Gesture" value={m.gesture} />
      </div>
      <SelectionBar mock={m} compact={props.compact} />
      {/* The stage's status line, bottom left: a section's failed run is an error here with Retry (B9). */}
      <div style="position: absolute; left: var(--msui-space-3); bottom: var(--msui-space-3);" data-mock="status">
        <StatusLine status={m.status} />
      </div>
    </div>
  );
}

export { atomsOf };
