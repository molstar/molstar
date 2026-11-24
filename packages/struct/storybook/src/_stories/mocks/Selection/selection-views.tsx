/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Selection mock's views: a fake canvas of clickable residues implementing the gesture matrix, the selection bar
// over it (with Restore after a clear), and the Selection panel (history, named selections). Crude on purpose.

import { derive, State } from '@molstar/core/reactive';
import { Button } from '@molstar/ui/components/button/button';
import {
  type ContextMenuItem,
  openContextMenu,
  openMenuBeside,
} from '@molstar/ui/components/context-menu/context-menu';
import { Icon } from '@molstar/ui/components/icon/icon';
import { Segmented } from '@molstar/ui/components/segmented/segmented';
import { TextInput } from '@molstar/ui/components/text-input/text-input';
import { For, onCleanup, Show } from '@molstar/ui/dom';
import { ViewEmpty, ViewHeading, ViewRow, ViewStack } from '@molstar/ui/shell/view-frame';
import {
  addressOf,
  atomsOf,
  byId,
  chainColor,
  type ClickMode,
  type Granularity,
  isMac,
  type Kind,
  labelOf,
  ligandColor,
  residues,
  restoreToastMs,
  SelectionMock,
  swatches,
  themes,
  withTarget,
} from './selection-mock.js';

const mod = isMac() ? '⌘' : 'Ctrl';
const kindNames: [Kind, string][] = [
  ['cartoon', 'Cartoon'],
  ['ball-and-stick', 'Ball & stick'],
  ['spacefill', 'Spacefill'],
  ['molecular-surface', 'Surface'],
];

const floating =
  'position: absolute; display: flex; align-items: center; gap: var(--msui-space-2); padding: var(--msui-space-2); background: var(--msui-surface-raised); border: 1px solid var(--msui-line); border-radius: var(--msui-radius-lg); box-shadow: var(--msui-shadow-float); z-index: 2;';

// --- The canvas ---

function dotStyle(m: SelectionMock, id: string) {
  const r = byId.get(id)!;
  return derive(
    [m.selected, m.paint, m.hidden, m.kinds, m.hover, m.focusIds],
    (sel, paint, hidden, kinds, hover, focus) => {
      const kind = kinds.get(id) ?? (r.ligand ? 'ball-and-stick' : 'cartoon');
      const size =
        kind === 'spacefill' ? 1.9 : kind === 'molecular-surface' ? 2.4 : kind === 'ball-and-stick' ? 1.15 : 1;
      const color = paint.get(id) ?? (r.ligand ? ligandColor : chainColor[r.chain]);
      const ring = sel.has(id)
        ? 'box-shadow: 0 0 0 3px var(--msui-accent), 0 0 0 5px var(--msui-bg);'
        : hover === id
          ? 'box-shadow: 0 0 0 3px var(--msui-text-subtle);'
          : '';
      const focused = focus.includes(id) ? 'outline: 2px dashed var(--msui-warning); outline-offset: 6px;' : '';
      return `left: ${r.x}%; top: ${r.y}%; width: calc(var(--dot) * ${size}); height: calc(var(--dot) * ${size}); background: ${color}; opacity: ${hidden.has(id) ? 0.12 : kind === 'molecular-surface' ? 0.75 : 1}; border-radius: ${kind === 'cartoon' ? '3px' : '50%'}; ${ring} ${focused}`;
    },
  );
}

/** The fake canvas: residues as dots; the pointer's press, drag and click, the matrix's click cells. */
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
    if (!id) return openContextMenu(el, at, canvasMenu(m));
    m.hover.set(id);
    return openContextMenu(el, at, atomMenuItems(m, id));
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
      <span style="position: absolute; left: 64%; top: 8%; transform: translateX(-50%); font-size: var(--msui-text-xs); color: var(--msui-text-subtle); pointer-events: none;">
        REA 200
      </span>
      <Show when={m.hover}>
        {(id) => (
          <span style="position: absolute; left: var(--msui-space-3); bottom: var(--msui-space-3); padding: var(--msui-space-1) var(--msui-space-2); background: var(--msui-surface-raised); border: 1px solid var(--msui-line); border-radius: var(--msui-radius-md); font-size: var(--msui-text-xs); pointer-events: none;">
            {labelOf([id])} · {byId.get(id)!.atoms} atoms
          </span>
        )}
      </Show>
    </div>
  );
}

// --- The menus ---

function colorItems(m: SelectionMock, ids: readonly string[]): ContextMenuItem[] {
  const names = ['Red', 'Orange', 'Yellow', 'Green', 'Blue', 'Purple', 'Brown', 'Gray'];
  return swatches.map((c, i) => ({
    id: `color-${i}`,
    label: names[i],
    run: () => m.run('representation.color', withTarget(ids, { color: c })),
  }));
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

export function ModeStrip(props: { mock: SelectionMock }) {
  const m = props.mock;
  return (
    <div style={`${floating} top: var(--msui-space-3); left: var(--msui-space-3);`}>
      <Segmented<ClickMode>
        label="Click"
        size="sm"
        options={[
          { value: 'select', label: 'Select' },
          { value: 'interact', label: 'Interact' },
        ]}
        value={m.mode}
        onChange={(mode) => m.run('selection.set-mode', { mode })}
      />
      <Segmented<Granularity>
        label="Picks"
        size="sm"
        options={[
          { value: 'residue', label: 'Residue' },
          { value: 'chain', label: 'Chain' },
        ]}
        value={m.granularity}
        onChange={(granularity) => m.run('selection.set-granularity', { granularity })}
      />
    </div>
  );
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

export function SelectionBar(props: { mock: SelectionMock; compact?: boolean; root: () => HTMLElement }) {
  const m = props.mock;
  const tray = new State<'color' | 'show' | undefined>(undefined);
  const sel = () => m.ids;
  const act = (cmd: string, rest?: object) => {
    m.run(cmd, withTarget(sel(), rest));
    tray.set(undefined);
  };
  const compact = props.compact;
  const btn = (
    label: string,
    icon: Parameters<typeof Icon>[0]['name'],
    onClick: (e: MouseEvent) => void,
    pressed?: State<boolean>,
  ) =>
    compact ? (
      <Button size="sm" variant="ghost" icon={<Icon name={icon} />} title={label} onClick={onClick} pressed={pressed} />
    ) : (
      <Button size="sm" variant="ghost" icon={<Icon name={icon} />} onClick={onClick} pressed={pressed}>
        {label}
      </Button>
    );
  return (
    <>
      <Show when={derive([m.summary, m.toast], (s, t) => !s.empty && !t)}>
        {() => (
          <div
            style={`${floating} right: var(--msui-space-3); bottom: var(--msui-space-3); flex-direction: column; align-items: stretch;`}
            data-mock="selection-bar"
          >
            <Show when={tray}>
              {(which) => (
                <div style="display: flex; flex-wrap: wrap; gap: var(--msui-space-2); padding-bottom: var(--msui-space-1);">
                  {which === 'color' ? (
                    <>
                      {swatches.map((c) => (
                        <button
                          type="button"
                          aria-label={`Color ${c}`}
                          style={`width: 20px; height: 20px; border-radius: 50%; border: 1px solid var(--msui-line-strong); background: ${c}; cursor: pointer;`}
                          onClick={() => act('representation.color', { color: c })}
                        />
                      ))}
                      <Button
                        size="sm"
                        onClick={(e: MouseEvent) =>
                          openMenuBeside(
                            props.root(),
                            e.currentTarget as Element,
                            Object.keys(themes).map((theme) => ({
                              id: theme,
                              label: theme,
                              run: () => act('representation.color', { theme }),
                            })),
                          )
                        }
                      >
                        Color by…
                      </Button>
                    </>
                  ) : (
                    <Segmented<Kind>
                      size="sm"
                      aria-label="Show as"
                      options={kindNames.map(([value, label]) => ({ value, label }))}
                      value={'cartoon' as Kind}
                      onChange={(type) => act('representation.set', { type })}
                    />
                  )}
                </div>
              )}
            </Show>
            <div style="display: flex; align-items: center; gap: var(--msui-space-1);">
              <Button
                size="sm"
                onClick={(e: MouseEvent) =>
                  openMenuBeside(props.root(), e.currentTarget as Element, summaryMenu(m, act))
                }
              >
                {derive(m.summary, (s) => s.label)} ▾
              </Button>
              {btn('Color', 'palette', () => tray.set(tray.value === 'color' ? undefined : 'color'))}
              {btn('Show as', 'box', () => tray.set(tray.value === 'show' ? undefined : 'show'))}
              {btn('Hide', 'eye-off', () => act('representation.hide'))}
              <Show when={derive(m.focusIds, (f) => f.length > 0)}>
                {() => btn('Unfocus', 'scan', () => void m.run('focus.clear'))}
              </Show>
              {btn('Clear', 'x', () => {
                tray.set(undefined);
                m.clear();
              })}
            </div>
          </div>
        )}
      </Show>
      <RestoreToast mock={m} />
    </>
  );
}

function summaryMenu(m: SelectionMock, act: (cmd: string, rest?: object) => void): ContextMenuItem[] {
  return [
    ...structureRows(m).map((r) => ({
      id: `s-${r.name}`,
      label: r.text,
      disabled: 'Structures in the selection',
      run() {},
    })),
    { id: 'focus', label: 'Focus', icon: 'focus', separated: true, run: () => m.focus(m.ids) },
    { id: 'scene', label: 'Show in Scene', run: () => act('view.show-section', { section: 'scene' }) },
    { id: 'component', label: 'Make a component', run: () => act('component.add') },
    { id: 'measure', label: 'Measure', icon: 'ruler', run: () => act('measurement.start') },
    { id: 'clip', label: 'Clip…', run: () => act('clipping.add') },
    {
      id: 'more',
      label: 'More in Selection',
      separated: true,
      run: () => act('view.show-section', { section: 'selection' }),
    },
  ];
}

/** "Selection cleared · Restore", in the bar's place for `config.selection.restoreToastMs` (A5). */
function RestoreToast(props: { mock: SelectionMock }) {
  const m = props.mock;
  return (
    <>
      <style>{`@keyframes struct-mock-toast { from { transform: scaleX(1); } to { transform: scaleX(0); } }`}</style>
      <Show when={derive([m.toast, m.summary], (t, s) => t && s.empty)}>
        {() => (
          <div
            style={`${floating} right: var(--msui-space-3); bottom: var(--msui-space-3); overflow: hidden;`}
            data-mock="restore-toast"
          >
            <span style="padding: 0 var(--msui-space-2);">Selection cleared</span>
            <Button size="sm" variant="primary" icon={<Icon name="undo-2" />} onClick={() => m.restore()}>
              Restore
            </Button>
            <span
              style={`position: absolute; left: 0; right: 0; bottom: 0; height: 2px; background: var(--msui-accent); transform-origin: left; animation: struct-mock-toast ${restoreToastMs}ms linear forwards;`}
            />
          </div>
        )}
      </Show>
    </>
  );
}

// --- The Selection panel ---

function StructureLines(props: { mock: SelectionMock }) {
  const m = props.mock;
  return (
    <div style="display: grid; gap: var(--msui-space-1); color: var(--msui-text-muted); padding: 0 var(--msui-space-3);">
      <For each={derive(m.summary, () => structureRows(m))} by={(r) => r.name + r.text}>
        {(r) => <span>{r.text}</span>}
      </For>
    </div>
  );
}

export function SelectionPanel(props: { mock: SelectionMock; emptyHint?: boolean }) {
  const m = props.mock;
  const name = new State('');
  return (
    <div style="width: 300px; flex: none; overflow: auto; border-left: 1px solid var(--msui-line); background: var(--msui-surface);">
      <ViewStack>
        <ViewHeading>Selection</ViewHeading>
        <Show
          when={derive(m.summary, (s) => !s.empty)}
          fallback={() => (
            <ViewEmpty>Nothing selected. Turn on Select and click, or type a target: {mod}K select</ViewEmpty>
          )}
        >
          {() => (
            <>
              <div style="padding: 0 var(--msui-space-3); font-weight: var(--msui-weight-strong);">
                {derive(m.summary, (s) => `${s.label} · ${s.perStructure.reduce((n, p) => n + p.count, 0)} atoms`)}
              </div>
              <StructureLines mock={m} />
              <div style="display: flex; gap: var(--msui-space-2); padding: 0 var(--msui-space-3);">
                <Button size="sm" icon={<Icon name="focus" />} onClick={() => m.focus(m.ids)}>
                  Focus
                </Button>
                <Button size="sm" icon={<Icon name="x" />} onClick={() => void m.clear()}>
                  Clear
                </Button>
              </div>
            </>
          )}
        </Show>

        <ViewHeading>Previous selections</ViewHeading>
        <div class="msui-list">
          <For
            each={derive(m.history, (h) => [...h].reverse().map((s, index) => ({ s, index })))}
            by={(e) => e.s}
            fallback={() => <div style="padding: 0 var(--msui-space-3); color: var(--msui-text-muted);">None yet.</div>}
          >
            {({ s, index }) => (
              <ViewRow
                icon="history"
                label={s.label}
                description={s.perStructure.map((p) => p.structure).join(', ')}
                trailing={
                  <Button
                    size="xs"
                    variant="ghost"
                    icon={<Icon name="undo-2" />}
                    title="Restore"
                    onClick={() => m.run('selection.restore', { index })}
                  />
                }
              />
            )}
          </For>
        </div>

        <ViewHeading>Named selections</ViewHeading>
        <div style="display: flex; gap: var(--msui-space-2); padding: 0 var(--msui-space-3);">
          <TextInput value={name} onInput={(v) => name.set(v)} placeholder="Name" onSubmit={() => save()} />
          <Button
            size="sm"
            variant="primary"
            disabled={derive(m.summary, (s) => s.empty)}
            title={derive(m.summary, (s) =>
              s.empty ? 'Select something to name it' : 'Save the selection under this name',
            )}
            onClick={() => save()}
          >
            Save
          </Button>
        </div>
        <div class="msui-list">
          <For
            each={m.named}
            by={(n) => n.name + n.ids.length}
            fallback={() => (
              <div style="padding: 0 var(--msui-space-3); color: var(--msui-text-muted);">No named selections.</div>
            )}
          >
            {(n) => (
              <ViewRow
                icon="save"
                label={n.name}
                description={addressOf(n.ids)}
                trailing={
                  <>
                    <Button
                      size="xs"
                      variant="ghost"
                      icon={<Icon name="mouse-pointer-2" />}
                      title="Apply"
                      onClick={() => m.run('selection.apply-named', { name: n.name })}
                    />
                    <Button
                      size="xs"
                      variant="ghost"
                      icon={<Icon name="trash-2" />}
                      title="Remove"
                      onClick={() => m.run('selection.remove-named', { name: n.name })}
                    />
                  </>
                }
              />
            )}
          </For>
        </div>
      </ViewStack>
    </div>
  );
  function save() {
    const r = m.run('selection.save-named', { name: name.value });
    if (r.ok) name.set('');
  }
}

/** The stage: the canvas, its mode strip, the bar and the gesture readout. */
export function SelectionStage(props: { mock: SelectionMock; compact?: boolean }) {
  const m = props.mock;
  let stage!: HTMLElement;
  return (
    <div ref={(e: HTMLElement) => (stage = e)} style="position: relative; flex: 1; min-width: 0; display: flex;">
      <FakeCanvas mock={m} dot={props.compact ? '9px' : '14px'} />
      <ModeStrip mock={m} />
      <span
        style="position: absolute; left: var(--msui-space-3); top: 52px; max-width: 60%; font-size: var(--msui-text-xs); color: var(--msui-text-muted); pointer-events: none;"
        data-mock="gesture"
      >
        {m.gesture}
      </span>
      <SelectionBar mock={m} compact={props.compact} root={() => stage} />
    </div>
  );
}

export { atomsOf };
