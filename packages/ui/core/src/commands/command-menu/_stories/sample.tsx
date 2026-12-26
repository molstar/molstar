/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A sample command set over a fake context (no viewer), for the command menu's stories: a sample of strands and
// beads, a few looks, a Select group with a shared mode, formats with completions, an own form and a field editor.

import { State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { CommandManager } from '../../manager.js';
import type { CommandDefinition, CommandFormat, CommandMenuItem, CommandMenuPrefix } from '../../types.js';
import { setAttr, watch } from '../../../dom/index.js';
import type { CommandFieldView, CommandFormView, CommandMenuAssistant } from '../command-menu.js';
import { paramField } from '../../../forms/param-fields.js';

export interface SampleContext {
  loaded: boolean;
  strands: readonly string[];
  selection: string;
  /** The grid's toggle, on or off. */
  grid: boolean;
}

const Colors: readonly (readonly [name: string, hex: string])[] = [
  ['red', '#d1495b'],
  ['orange', '#ed8a3f'],
  ['yellow', '#edae49'],
  ['green', '#3a9e6b'],
  ['teal', '#2a9d8f'],
  ['blue', '#3f7cc0'],
  ['purple', '#7b5ea7'],
  ['grey', '#8a8f98'],
];

/** "A 10-20", "B", "clusters": what a selection reads. */
const selection: CommandFormat<SampleContext> = {
  hint: (ctx) => `A strand (${ctx.strands.join(', ')}), a range (A 10-20), or clusters, haze`,
  check: (text, ctx) => {
    const t = text.trim();
    if (/^(clusters|haze|all)$/i.test(t)) return { ok: true, value: t.toLowerCase() };
    const m = /^([A-Za-z])(?:\s+(\d+)(?:-(\d+))?)?$/.exec(t);
    if (m && ctx.strands.includes(m[1].toUpperCase())) return { ok: true, value: t.toUpperCase() };
    return { ok: false, message: `“${t}” is not a selection.`, hint: 'Try “A 10-20”.', unreadable: true };
  },
  complete: (text, ctx) => {
    const all = [
      ...ctx.strands.map((c) => ({ value: c, label: `Strand ${c}`, detail: 'strand' })),
      { value: 'clusters', label: 'Clusters', detail: '3 beads' },
      { value: 'haze', label: 'Haze', detail: '186 beads' },
      { value: 'A 10-20', label: 'A 10-20', detail: 'an example to edit', fill: true },
    ];
    const q = text.trim().toLowerCase();
    return all.filter((x) => !q || x.label.toLowerCase().includes(q) || x.value.toLowerCase().startsWith(q));
  },
};

const color: CommandFormat<SampleContext> = {
  hint: () => 'A color name or #rrggbb',
  check: (text) => {
    const t = text.trim().toLowerCase();
    if (Colors.some(([n]) => n === t) || /^#[0-9a-f]{6}$/.test(t)) return { ok: true, value: t };
    return { ok: false, message: `“${text}” is not a color.` };
  },
  complete: (text) =>
    Colors.filter(([n]) => n.startsWith(text.trim().toLowerCase())).map(([n, hex]) => ({
      value: n,
      label: n,
      detail: hex,
    })),
};

export const formats = {
  get: (name: string) => ({ selection, color })[name] as CommandFormat<SampleContext> | undefined,
};

function commands(log: (s: string) => void, context: State<SampleContext>): CommandDefinition<SampleContext>[] {
  const done = (message: string) => {
    log(message);
    return { message };
  };
  const loaded = (ctx: SampleContext) => (ctx.loaded ? true : 'Load a sample first.');
  return [
    {
      id: 'file.open',
      title: 'Open a file…',
      category: 'File',
      icon: 'folder-open',
      shortcut: { key: 'o', mod: true },
      run: () => done('Opened.'),
    },
    {
      id: 'file.download',
      title: 'Download sample…',
      category: 'File',
      icon: 'download',
      alias: 'fetch',
      params: () => ({
        id: PD.Text('', { label: 'Archive id' }),
        source: PD.Select('mirror', [
          ['mirror', 'Mirror'],
          ['archive', 'Main archive'],
          ['afdb', 'Model DB'],
        ]),
        layout: PD.Optional(PD.Text('1')) as PD.Any,
      }),
      fields: { source: { before: 'from' }, layout: { before: 'layout' } },
      listValues: 'source',
      presets: () => [{ id: 'afdb', title: 'from Model DB', values: { source: 'afdb' }, keywords: ['predictor'] }],
      action: 'Download',
      run: (args) => done(`Downloaded ${args.id} from ${args.source}.`),
    },
    {
      id: 'view.reset',
      title: 'Reset the camera',
      category: 'View',
      icon: 'rotate-ccw',
      shortcut: { key: 'r' },
      run: () => done('Camera reset.'),
    },
    {
      id: 'view.grid',
      title: 'Grid',
      category: 'View',
      icon: 'layout-grid',
      params: () => ({ on: PD.Boolean(true) }),
      ask: false,
      on: (ctx) => ctx.grid,
      run: () => {
        const grid = !context.value.grid;
        context.set({ ...context.value, grid });
        return done(grid ? 'Grid shown.' : 'Grid hidden.');
      },
    },
    {
      id: 'view.from',
      title: 'Set the camera…',
      category: 'View',
      icon: 'camera',
      params: () => ({ from: PD.Select('front', PD.arrayToOptions(['front', 'side', 'top'])) }),
      ask: false,
      presets: () => [
        { id: 'side', title: 'Side view', alone: true, values: { from: 'side' } },
        { id: 'top', title: 'Top view', alone: true, values: { from: 'top' } },
      ],
      run: (args) => done(`Seen from the ${args.from}.`),
    },
    {
      id: 'view.focus',
      title: 'Focus on…',
      category: 'View',
      icon: 'focus',
      shortcut: { key: 'f' },
      when: loaded,
      params: () => ({ target: PD.Text('') }),
      fields: { target: { format: 'selection' } },
      action: 'Focus',
      run: (args) => done(`Focused on ${args.target}.`),
    },
    {
      id: 'look.show',
      title: 'Show as…',
      category: 'Look',
      icon: 'layers',
      alias: 'show',
      when: loaded,
      params: () => ({
        what: PD.Text(''),
        type: PD.Select('outline', PD.arrayToOptions(['outline', 'surface', 'dots-and-lines', 'filled'])),
        size: PD.Optional(PD.Numeric(1, { min: 0.1, max: 4, step: 0.1 })) as PD.Any,
        quality: PD.Select('auto', PD.arrayToOptions(['auto', 'high', 'medium', 'low'])),
        opacity: PD.Numeric(1, { min: 0, max: 1, step: 0.05 }, { isHidden: false }),
        ignoreHydrogens: PD.Boolean(false, { isHidden: true }),
        material: PD.Group(
          {
            metalness: PD.Numeric(0, { min: 0, max: 1, step: 0.05 }),
            roughness: PD.Numeric(1, { min: 0, max: 1, step: 0.05 }),
          },
          { isFlat: true },
        ),
        tint: PD.Color(0x3f7cc0 as any),
      }),
      fields: {
        what: { format: 'selection' },
        type: { before: 'as' },
        size: { before: 'size', presets: [0.5, 1, [2, '2 (large)']] },
        quality: { before: 'quality' },
        opacity: {
          before: 'opacity',
          presets: [
            [0.4, '40%'],
            [0.6, '60%'],
            [1, 'opaque'],
          ],
        },
      },
      action: 'Show',
      run: (args) => done(`Shown ${args.what} as ${args.type}.`),
    },
    {
      id: 'look.color',
      title: 'Color…',
      category: 'Look',
      icon: 'palette',
      alias: 'color',
      when: loaded,
      params: () => ({ what: PD.Text(''), color: PD.Text('') }),
      fields: { what: { format: 'selection' }, color: { before: 'in', format: 'color' } },
      assist: { instruction: 'What to color and with which color.' },
      action: 'Color',
      run: (args) => done(`Colored ${args.what} ${args.color}.`),
    },
    {
      id: 'look.failing',
      title: 'Export image…',
      category: 'File',
      icon: 'camera',
      params: () => ({ width: PD.Numeric(1920, { min: 64, max: 8192, step: 1 }) }),
      fields: { width: { presets: [1280, 1920, 3840] } },
      view: { title: 'Export › Image', open: () => log('Opened Export › Image.') },
      action: 'Export',
      run: () => {
        throw new Error('The canvas is too small to render at that width.');
      },
    },
    {
      id: 'edit.remove',
      title: 'Remove everything',
      category: 'Edit',
      icon: 'trash-2',
      when: (ctx) => (ctx.loaded ? true : 'Nothing is loaded.'),
      run: () => done('Removed.'),
    },
    {
      id: 'strand.label',
      title: 'Label the strand',
      category: 'Strand',
      icon: 'tag',
      group: 'strand',
      params: () => ({ strand: PD.Text('A') }),
      ask: false,
      run: (args) => done(`Labelled strand ${args.strand}.`),
    },
    {
      id: 'strand.cut',
      title: 'Cut the strand…',
      category: 'Strand',
      icon: 'scissors',
      group: 'strand',
      params: () => ({ strand: PD.Text(''), at: PD.Numeric(10, { min: 1, max: 40, step: 1 }) }),
      fields: { at: { before: 'at' } },
      when: (_ctx, given) => (given?.strand === 'B' ? 'Strand B is locked.' : true),
      action: 'Cut',
      run: (args) => done(`Cut strand ${args.strand} at ${args.at}.`),
    },
    ...['Clusters', 'Haze', 'Body', 'Strand A', 'Strand B'].map(
      (title, i): CommandDefinition<SampleContext> => ({
        id: `select.${title.toLowerCase().replace(' ', '-')}`,
        title,
        category: i < 3 ? 'Components' : 'Strands',
        icon: 'crosshair',
        group: 'select',
        preview: () => title,
        count: async () => `${[3, 186, 1204, 640, 564][i]} beads`,
        run: (args) => done(`Selected ${title} (${args.mode}).`),
      }),
    ),
  ];
}

/** A manager over the sample context, the log of what ran. */
export function sampleManager(options: { loaded?: boolean } = {}) {
  const log = new State<readonly string[]>([]);
  const context = new State<SampleContext>({
    loaded: options.loaded ?? true,
    strands: ['A', 'B'],
    selection: '',
    grid: true,
  });
  const manager = new CommandManager<SampleContext>({
    readParam: paramField,
    context: context.asReadonly,
    formats,
    preview: { set: () => {}, clear: () => {} },
  });
  manager.registerGroups([
    {
      id: 'select',
      title: 'Select',
      icon: 'crosshair',
      shared: {
        name: 'mode',
        title: 'Mode',
        options: [
          ['set', 'Replace'],
          ['add', 'Add'],
          ['remove', 'Subtract'],
        ],
        default: 'set',
      },
    },
    { id: 'strand', title: 'Strand', icon: 'link' },
  ]);
  manager.register(commands((s) => log.set([s, ...log.value].slice(0, 4)), context));
  return { manager, context, log };
}

export const prefixes: readonly CommandMenuPrefix[] = [
  {
    char: '@',
    title: 'Scene',
    placeholder: 'A node of the scene',
    items: (text) =>
      ['s-102 › Body', 's-102 › Clusters', 's-102 › Haze', 'Measurements']
        .filter((x) => x.toLowerCase().includes(text.toLowerCase()))
        .map((label) => ({ id: label, label, icon: 'box' as const, detail: 'scene', run: () => {} })),
  },
  {
    char: '#',
    title: 'Snapshots',
    placeholder: 'A saved snapshot',
    items: () => [{ id: 's1', label: 'Overview', detail: 'snapshot 1', icon: 'camera', run: () => {} }],
  },
];

/** What a text itself is: a sample's id, "s-103". */
export const rowsOf = (text: string): readonly CommandMenuItem[] => {
  const id = /^s-\d+$/i.exec(text.trim())?.[0].toUpperCase();
  return id ? [{ id, label: `Open ${id} from the samples`, icon: 'box', run: () => {} }] : [];
};

/** A fake assistant: words naming a color propose Color…; others are "asked". */
export function fakeAssistant(ready = true): CommandMenuAssistant {
  return {
    ready: () => ready,
    propose: (text) => {
      const c = Colors.find(([n]) => text.toLowerCase().includes(n));
      return c ? { command: 'look.color', tail: `clusters in ${c[0]}` } : undefined;
    },
    ask: () => {},
    setup: () => {},
  };
}

/** A command whose part is not loaded (commands §4.2.1): it says what it takes once it is, a second after it is wanted. */
export function stub(): CommandDefinition<SampleContext> {
  const command: CommandDefinition<SampleContext> = {
    id: 'look.envelope',
    title: 'Show the envelope…',
    category: 'Look',
    icon: 'layout-grid',
    run: () => ({}),
    load: async () => {
      await new Promise((r) => setTimeout(r, 1000));
      delete command.load;
      command.params = () => ({ thickness: PD.Numeric(2, { min: 1, max: 9, step: 1 }) });
      command.run = (args) => ({ message: `Showed the envelope, ${args.thickness} thick.` });
    },
  };
  return command;
}

/** A swatch grid for every field of the `color` format: the arrows move, a click takes. */
export const colorSwatches: CommandFieldView = {
  render: (p) => {
    const buttons: HTMLElement[] = [];
    const current = () => String(p.invocation.state.value.values[p.field] ?? '');
    const el = (
      <div
        role="group"
        aria-label="Colors"
        style="display: grid; grid-template-columns: repeat(8, 24px); gap: var(--msui-space-1); padding-inline-start: calc(var(--msui-icon-slot) + var(--msui-icon-gap));"
      >
        {Colors.map(([name, hex]) => (
          <button
            type="button"
            tabIndex={-1}
            data-tip={name}
            aria-label={name}
            ref={(b: HTMLElement) => buttons.push(b)}
            style={`width: 24px; height: 24px; border-radius: var(--msui-radius-md); background: ${hex};`}
            onClick={() => p.set(name)}
          />
        ))}
      </div>
    );
    watch([p.invocation.state], () => {
      const v = current();
      for (let i = 0; i < buttons.length; i++)
        setAttr(
          buttons[i],
          'style',
          `width: 24px; height: 24px; border-radius: var(--msui-radius-md); background: ${Colors[i][1]};${
            Colors[i][0] === v ? ' box-shadow: 0 0 0 2px var(--msui-surface-raised), 0 0 0 3px var(--msui-text);' : ''
          }`,
        );
    });
    p.keys((e) => {
      if (e.key !== 'ArrowRight' && e.key !== 'ArrowLeft') return false;
      if (p.invocation.state.value.text) return false;
      const i = Colors.findIndex(([n]) => n === current());
      const next = Colors[(i + (e.key === 'ArrowRight' ? 1 : Colors.length - 1) + (i < 0 ? 1 : 0)) % Colors.length];
      p.invocation.set(p.field, next[0], { stay: true });
      return true;
    });
    return el;
  },
};

/** Show as…'s own form: the drawings as tiles (its `type` field), the size under them. */
export const showAsForm: CommandFormView = {
  fields: ['type'],
  render: (p) => {
    const types = ['outline', 'surface', 'dots-and-lines', 'filled'];
    const tiles: HTMLElement[] = [];
    const el = (
      <div style="display: grid; grid-template-columns: repeat(4, 1fr); gap: var(--msui-space-2); padding: var(--msui-space-2) var(--msui-inset);">
        {types.map((t) => (
          <button
            type="button"
            tabIndex={-1}
            ref={(b: HTMLElement) => tiles.push(b)}
            onClick={() => p.invocation.set('type', t)}
            style="display: grid; place-items: center; height: calc(14 * var(--msui-unit)); border-radius: var(--msui-radius-md); background: var(--msui-control); color: var(--msui-text-muted);"
          >
            {t}
          </button>
        ))}
      </div>
    );
    watch([p.invocation.state], () => {
      const s = p.invocation.state.value;
      for (let i = 0; i < tiles.length; i++) {
        const on = s.values.type === types[i];
        tiles[i].style.boxShadow = on ? 'inset 0 0 0 1px var(--msui-accent)' : '';
        tiles[i].style.color = on ? 'var(--msui-accent)' : 'var(--msui-text-muted)';
      }
    });
    return el;
  },
};
