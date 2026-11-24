/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Commands mock's stand-in registry: Struct*-named commands (commands.md, "The commands by area") over the fake
// plugin. Every definition's `run` goes through `plugin.commands.run(id, args)`; a typed failure is thrown as the
// message the menu keeps open. The own forms (Show as's tiles, Color by's painted themes) are `CommandFormView`s.

import { State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { CommandManager } from '@molstar/ui/commands/manager';
import type {
  CommandArgs,
  CommandDefinition,
  CommandFormat,
  CommandResult as UiResult,
  FormatCheck,
} from '@molstar/ui/commands/types';
import type { CommandFormView } from '@molstar/ui/components/command-menu/types';
import { watch } from '@molstar/ui/dom';
import { type CommandResult, FakeStructPlugin, themeLabel, typeLabel } from '../../support/fake-plugin.js';

export interface MockContext {
  loaded: boolean;
  /** A load is running: commits queue, so commits are blocked with the reason (commands §Concurrency). */
  busy: boolean;
  hasSelection: boolean;
  chains: readonly string[];
}

// --- The target format (commands.md, Targets) ---

const Keywords: readonly (readonly [string, string])[] = [
  ['selection', 'the live selection'],
  ['all', 'every visible structure'],
  ['focus', 'the focused part'],
  ['polymer', '2 chains · 3,488 atoms'],
  ['protein', '2 chains · 3,488 atoms'],
  ['ligand', '1 residue · 20 atoms'],
  ['water', '116 residues'],
  ['ions', 'none in 1CBS'],
];

const Queries: readonly { language: string; re: RegExp }[] = [
  { language: 'PyMOL', re: /\b(resn|resi|chain|name|elem|byres|within)\b/i },
  { language: 'MolScript', re: /^\s*\(/ },
  { language: 'VMD', re: /\b(resname|residue|segname|protein|backbone)\b.*\b(and|or|not)\b/i },
];

/** What a query reads as: a fake reader, enough to show "explained", "not found" and "broken". */
function readQuery(text: string, ctx: MockContext): { ok: true; explained: string; count: string } | FormatCheck {
  const open = (text.match(/\(/g) ?? []).length;
  const close = (text.match(/\)/g) ?? []).length;
  if (open > close) {
    const at = text.lastIndexOf('(');
    return {
      ok: false,
      message: `Unclosed “(” at position ${at + 1}.`,
      hint: 'Close the bracket or remove it.',
      unreadable: true,
    };
  }
  const chain = /chain\s+([A-Za-z0-9])/i.exec(text)?.[1]?.toUpperCase();
  if (chain && !ctx.chains.includes(chain)) {
    return {
      ok: false,
      message: `Nothing matches “${text.trim()}” in 1CBS.`,
      hint: `Searched chains ${ctx.chains.join(', ')}; there is no chain ${chain}.`,
    };
  }
  const resn = /resn\s+([A-Za-z0-9]+)/i.exec(text)?.[1]?.toUpperCase();
  if (resn && resn !== 'REA' && resn !== 'HOH' && resn !== 'ALA') {
    return {
      ok: false,
      message: `Nothing matches “${text.trim()}” in 1CBS.`,
      hint: `Searched residue names in 1CBS: REA, HOH and the standard amino acids; there is no ${resn}.`,
    };
  }
  return resn === 'REA'
    ? { ok: true, explained: `residue name REA${chain ? ` in chain ${chain}` : ''}`, count: '1 residue · 20 atoms' }
    : { ok: true, explained: text.trim().replace(/\s+/g, ' '), count: '12 residues · 96 atoms' };
}

export const targetFormat: CommandFormat<MockContext> = {
  hint: () => 'A keyword (ligand), an address (A:12-40), @node, or a query (PyMOL, MolScript, VMD, Jmol)',
  check: (text, ctx) => {
    const t = text.trim();
    if (!t) return { ok: false, message: 'Say what to act on.', unreadable: true };
    if (Keywords.some(([k]) => k === t.toLowerCase())) return { ok: true, value: t.toLowerCase() };
    const address = /^([A-Za-z])(?::(\d+)(?:-(\d+))?(?:\.(\w+))?)?$/.exec(t);
    if (address) {
      const chain = address[1].toUpperCase();
      if (!ctx.chains.includes(chain))
        return {
          ok: false,
          message: `Nothing matches “${t}” in 1CBS.`,
          hint: `Searched chains ${ctx.chains.join(', ')}; there is no chain ${chain}.`,
        };
      return { ok: true, value: t };
    }
    if (/^@\S+/.test(t)) return { ok: true, value: t };
    if (Queries.some((q) => q.re.test(t))) {
      const read = readQuery(t, ctx);
      return 'explained' in read ? { ok: true, value: t } : read;
    }
    return {
      ok: false,
      message: `“${t}” is not a target.`,
      hint: 'Try ligand, A:12-40, @s1 or a query like “resn REA and chain A”.',
      unreadable: true,
    };
  },
  complete: (text, ctx) => {
    const t = text.trim();
    const q = Queries.find((x) => x.re.test(t));
    if (q) {
      // A query is explained as read (its language, its meaning, its count); one that matches nothing lists nothing,
      // and `check` says why.
      const read = readQuery(t, ctx);
      return 'explained' in read ? [{ value: t, label: `${q.language}: ${read.explained}`, detail: read.count }] : [];
    }
    const low = t.toLowerCase();
    const items = [
      ...Keywords.filter(([k]) => k.startsWith(low)).map(([k, detail]) => ({ value: k, label: k, detail })),
      ...ctx.chains
        .filter((c) => c.toLowerCase().startsWith(low))
        .map((c) => ({ value: c, label: `Chain ${c}`, detail: 'address' })),
      ...(low === '' || '@s1'.startsWith(low) ? [{ value: '@s1', label: '@s1  (1CBS)', detail: 'node' }] : []),
    ];
    if (low === '')
      items.push({
        value: 'resn REA and chain A',
        label: 'a query to edit…',
        detail: 'PyMOL example',
        fill: true,
      } as never);
    return items;
  },
};

export const formats = { get: (name: string) => (name === 'target' ? targetFormat : undefined) };

// --- Themes and types (painted tiles) ---

export interface ThemeTile {
  id: string;
  label: string;
  category: string;
  /** A data-color strip. */
  paint: string;
  legend: string;
  extension?: string;
}

export const themeTiles: readonly ThemeTile[] = [
  {
    id: 'chain-id',
    label: 'Chain ID',
    category: 'Structure',
    paint: 'linear-gradient(90deg,#4e79a7 50%,#f28e2b 50%)',
    legend: 'A blue · B orange',
  },
  {
    id: 'entity-id',
    label: 'Entity',
    category: 'Structure',
    paint: 'linear-gradient(90deg,#59a14f 60%,#e15759 60%)',
    legend: '1 protein · 2 ligand',
  },
  {
    id: 'secondary-structure',
    label: 'Secondary structure',
    category: 'Structure',
    paint: 'linear-gradient(90deg,#e15759 35%,#edc948 35% 70%,#bab0ac 70%)',
    legend: 'helix red · strand yellow · coil grey',
  },
  {
    id: 'element-symbol',
    label: 'Element',
    category: 'Atoms',
    paint: 'linear-gradient(90deg,#909090 25%,#3050f8 25% 50%,#ff0d0d 50% 75%,#ffff30 75%)',
    legend: 'C grey · N blue · O red · S yellow',
  },
  {
    id: 'residue-name',
    label: 'Residue name',
    category: 'Atoms',
    paint: 'linear-gradient(90deg,#76b7b2 33%,#b07aa1 33% 66%,#ff9da7 66%)',
    legend: '20 amino acids',
  },
  {
    id: 'ext:pae',
    label: 'PAE',
    category: 'Confidence',
    paint: 'linear-gradient(90deg,#0053d6,#65cbf3,#ffdb13,#ff7d45)',
    legend: 'Predicted aligned error, 0 to 30 Å',
    extension: 'Model Archive',
  },
];

const typeIds = ['cartoon', 'ball-and-stick', 'spacefill', 'molecular-surface', 'gaussian-surface', 'putty', 'line'];

const tileStyle =
  'display: grid; place-items: center; gap: var(--msui-space-1); padding: var(--msui-space-2); min-height: calc(14 * var(--msui-unit)); border-radius: var(--msui-radius-md); background: var(--msui-control); color: var(--msui-text-muted); font-size: var(--msui-text-xs);';

/** A grid of tiles for one field; the arrows move among them while nothing is typed (the input keeps the focus). */
function Tiles(props: {
  p: Parameters<CommandFormView['render']>[0];
  field: string;
  ids: readonly string[];
  columns: number;
  tile: (id: string) => Node;
}) {
  const { p } = props;
  const tiles: HTMLElement[] = props.ids.map((id) => {
    const t = props.tile(id) as HTMLElement;
    t.tabIndex = -1;
    t.setAttribute('data-tile', id);
    t.addEventListener('click', () => p.invocation.set(props.field, id));
    return t;
  });
  watch([p.invocation.state], () => {
    const v = p.invocation.state.value.values[props.field];
    tiles.forEach((t, i) => {
      const on = props.ids[i] === v;
      t.style.boxShadow = on ? 'inset 0 0 0 1px var(--msui-accent)' : '';
      t.style.color = on ? 'var(--msui-accent)' : 'var(--msui-text-muted)';
      t.setAttribute('aria-pressed', String(on));
    });
  });
  p.keys((e) => {
    if (e.key !== 'ArrowRight' && e.key !== 'ArrowLeft') return false;
    if (p.invocation.state.value.text) return false;
    const i = props.ids.indexOf(String(p.invocation.state.value.values[props.field] ?? ''));
    const d = e.key === 'ArrowRight' ? 1 : -1;
    p.invocation.set(
      props.field,
      props.ids[(i + d + (i < 0 && d < 0 ? props.ids.length : 0) + props.ids.length) % props.ids.length],
      {
        stay: true,
      },
    );
    return true;
  });
  return (
    <div
      role="group"
      style={`display: grid; grid-template-columns: repeat(${props.columns}, 1fr); gap: var(--msui-space-2); padding: var(--msui-space-2) var(--msui-inset);`}
    >
      {tiles}
    </div>
  );
}

/** Show as: the types as a tile grid (its `type` field; size, quality and opacity stay in the sentence and the fold). */
export const showAsForm: CommandFormView = {
  fields: ['type'],
  render: (p) => (
    <Tiles
      p={p}
      field="type"
      ids={typeIds}
      columns={4}
      tile={(id) => (
        <button type="button" style={tileStyle}>
          <span
            style={`width: 28px; height: 18px; border-radius: ${id.includes('surface') ? '9px' : id === 'spacefill' ? '50%' : '3px'}; background: color-mix(in srgb, var(--msui-accent) 55%, var(--msui-control));`}
          />
          {typeLabel(id)}
        </button>
      )}
    />
  ),
};

/** Color by: themes grouped by category, painted; the active one's legend; an extension's tile says whose it is and brings its own editor (the cut-off). */
export const colorByForm: CommandFormView = {
  fields: ['theme'],
  render: (p) => {
    const legend = document.createTextNode('');
    const cutoff = (
      <label
        style="display: none; grid-template-columns: auto 1fr auto; gap: var(--msui-space-2); align-items: center; padding: 0 var(--msui-inset) var(--msui-space-2); font-size: var(--msui-text-xs); color: var(--msui-text-muted);"
        data-editor="pae-cutoff"
      >
        PAE cut-off
        <input
          type="range"
          min="1"
          max="30"
          step="1"
          value="5"
          tabIndex={-1}
          onInput={(e: Event) =>
            p.invocation.set('paeCutoff', Number((e.target as HTMLInputElement).value), { stay: true })
          }
        />
        <span data-cutoff>5 Å</span>
      </label>
    ) as HTMLElement;
    watch([p.invocation.state], () => {
      const v = p.invocation.state.value.values.theme;
      const tile = themeTiles.find((t) => t.id === v);
      legend.textContent = tile ? `${tile.label}: ${tile.legend}` : 'Pick a theme.';
      cutoff.style.display = v === 'ext:pae' ? 'grid' : 'none';
      const c = p.invocation.options.value.values.paeCutoff;
      const out = cutoff.querySelector('[data-cutoff]');
      if (out) out.textContent = `${typeof c === 'number' ? c : 5} Å`;
    });
    const categories = [...new Set(themeTiles.map((t) => t.category))];
    return (
      <div>
        {categories.map((cat) => (
          <div>
            <div style="padding: var(--msui-space-1) var(--msui-inset) 0; font-size: var(--msui-text-xs); color: var(--msui-text-muted);">
              {cat}
            </div>
            <Tiles
              p={p}
              field="theme"
              ids={themeTiles.filter((t) => t.category === cat).map((t) => t.id)}
              columns={3}
              tile={(id) => {
                const t = themeTiles.find((x) => x.id === id) as ThemeTile;
                return (
                  <button
                    type="button"
                    style={tileStyle}
                    data-tip={t.extension ? `${t.label} (${t.extension})` : t.label}
                  >
                    <span style={`width: 100%; height: 12px; border-radius: 3px; background: ${t.paint};`} />
                    {t.label}
                    {t.extension ? <em style="font-size: 10px;">{t.extension}</em> : null}
                  </button>
                );
              }}
            />
          </div>
        ))}
        <div style="padding: 0 var(--msui-inset) var(--msui-space-2); font-size: var(--msui-text-xs); color: var(--msui-text-muted);">
          {legend}
        </div>
        {cutoff}
        <div style="display: flex; gap: var(--msui-space-2); padding: 0 var(--msui-inset) var(--msui-space-2); align-items: center; font-size: var(--msui-text-xs); color: var(--msui-text-muted);">
          Uniform
          {['#4e79a7', '#f28e2b', '#59a14f', '#e15759'].map((hex) => (
            <button
              type="button"
              tabIndex={-1}
              aria-label={`Uniform ${hex}`}
              onClick={() => p.invocation.set('theme', 'uniform')}
              style={`width: 20px; height: 20px; border-radius: var(--msui-radius-md); background: ${hex};`}
            />
          ))}
        </div>
      </div>
    );
  },
};

// --- The commands ---

const fail = (r: Extract<CommandResult, { ok: false }>): never => {
  // gap: a failed run reaches the menu as a thrown message only; the hint is folded into it here.
  throw new Error(r.hint ? `${r.message} ${r.hint}` : r.message);
};

export function createMock(options: Partial<MockContext> = {}) {
  const plugin = new FakeStructPlugin();
  const context = new State<MockContext>({
    loaded: true,
    busy: false,
    hasSelection: true,
    chains: ['A', 'B'],
    ...options,
  });
  /** What the stage shows: the looks the commands applied (the fake plugin has no target-based representation edit). */
  const applied = new State<readonly string[]>([]);
  const note = (line: string) => applied.set([line, ...applied.value].slice(0, 4));

  // The plugin side: each command's typed result (commands.md, Results and errors).
  const need = (a: { target?: string }): CommandResult | undefined => {
    const t = a.target ? targetFormat.check(a.target, context.value) : undefined;
    return t && !t.ok
      ? { ok: false, class: 'not-found', message: t.message, hint: t.hint, detail: { code: 'struct.target.not-found' } }
      : undefined;
  };
  plugin.register('data.load-entry', (a: { ids: string; source: string }) => {
    note(`Loaded ${a.ids} from ${a.source}`);
    return { ok: true, changed: true };
  });
  plugin.register('representation.set', (a: { target: string; type: string; opacity?: number }) => {
    const bad = need(a);
    if (bad) return bad;
    note(
      `${a.target}: ${typeLabel(a.type)}${a.opacity !== undefined && a.opacity < 1 ? ` · ${Math.round(a.opacity * 100)}%` : ''}`,
    );
    return { ok: true, changed: true };
  });
  plugin.register('representation.color-by', (a: { target: string; theme: string }) => {
    const bad = need(a);
    if (bad) return bad;
    note(`${a.target}: colored by ${themeLabel(a.theme)}`);
    return { ok: true, changed: true };
  });
  plugin.register('superposition.by-chains', (a: { target: string; reference: string }) => {
    const bad = need({ target: a.target }) ?? need({ target: a.reference });
    if (bad) return bad;
    note(`Superposed ${a.target} onto ${a.reference}`);
    return { ok: true, changed: true };
  });
  plugin.register('selection.set', (a: { target: string; mode?: string }) => {
    const bad = need(a);
    if (bad) return bad;
    note(`Selection (${a.mode ?? 'set'}): ${a.target}`);
    return { ok: true, changed: true };
  });
  plugin.register('view.open', () => ({ ok: true, changed: false }));
  plugin.register('selection.all', () => ({ ok: true, changed: true }));
  plugin.register('selection.invert', () => ({ ok: true, changed: true }));
  plugin.register('camera.frame', () => ({ ok: true, changed: false }));
  plugin.register('camera.reset', () => ({ ok: true, changed: true }));
  plugin.register('history.undo', () => ({ ok: true, changed: true }));
  plugin.register('focus.keep', () => ({ ok: true, changed: true }));
  plugin.register('export.image', (a: { width: number }) =>
    a.width > 4096
      ? {
          ok: false,
          class: 'failed',
          message: `The canvas cannot render ${a.width} px wide in one pass.`,
          hint: 'Try 4096 or less, or tile the export.',
          detail: { code: 'struct.export.too-large' },
        }
      : { ok: true, changed: false },
  );

  const run = (id: string, args: CommandArgs): UiResult => {
    const r = plugin.commands.run(id, args);
    if (!r.ok) return fail(r);
    return { message: r.changed ? `${id} done.` : `${id}: nothing changed.`, undoable: r.changed };
  };
  const when = (ctx: MockContext): true | string =>
    !ctx.loaded ? 'Load a structure first.' : ctx.busy ? 'A load is running; commits wait for it.' : true;
  const withTarget = (ctx: MockContext) => (ctx.hasSelection ? { target: 'selection' } : {});

  const defs: CommandDefinition<MockContext>[] = [
    {
      id: 'data.load-entry',
      title: 'Load structure',
      category: 'Load',
      icon: 'download',
      group: 'load',
      alias: ['load', 'fetch'],
      when: (ctx) => (ctx.busy ? 'A load is running; commits wait for it.' : true),
      params: () => ({
        ids: PD.Text('', { label: 'Id' }),
        source: PD.Select('pdb', [
          ['pdb', 'PDB'],
          ['alphafold', 'AlphaFold DB'],
          ['model-archive', 'Model Archive'],
        ]),
        assembly: PD.Optional(PD.Text('1', { label: 'Assembly' })) as PD.Any,
      }),
      fields: { source: { before: 'from' }, assembly: { before: 'assembly' } },
      presets: () => [
        {
          id: 'alphafold',
          title: 'from AlphaFold DB',
          values: { source: 'alphafold' },
          keywords: ['af', 'prediction'],
        },
      ],
      action: 'Load',
      run: (a) => run('data.load-entry', a),
    },
    {
      id: 'data.load-url',
      title: 'Load from a URL',
      category: 'Load',
      icon: 'download',
      group: 'load',
      when: (ctx) => (ctx.busy ? 'A load is running; commits wait for it.' : true),
      params: () => ({ url: PD.Text('', { label: 'URL' }) }),
      action: 'Load',
      run: (a) => run('data.load-entry', { ids: a.url, source: 'url' }),
    },
    {
      id: 'representation.set',
      title: 'Show as',
      category: 'Representation',
      icon: 'layers',
      alias: 'show',
      when,
      params: () => ({
        target: PD.Text('', { label: 'Target' }),
        type: PD.Select(
          'cartoon',
          PD.arrayToOptions(typeIds).map(([v]) => [v, typeLabel(v as string)] as [string, string]),
        ),
        quality: PD.Select('auto', PD.arrayToOptions(['auto', 'high', 'medium', 'low'])),
        opacity: PD.Numeric(1, { min: 0, max: 1, step: 0.05 }),
        sizeFactor: PD.Optional(PD.Numeric(1, { min: 0.1, max: 4, step: 0.1 })) as PD.Any,
      }),
      fields: {
        target: { format: 'target' },
        type: { before: 'as' },
        quality: { before: 'quality' },
        opacity: {
          before: 'opacity',
          presets: [
            [0.4, '40%'],
            [0.7, '70%'],
            [1, 'opaque'],
          ],
        },
        sizeFactor: { before: 'size' },
      },
      reshapes: ['type'],
      defaults: withTarget,
      presets: () =>
        typeIds.map((t) => ({ id: t, title: `as ${typeLabel(t)}`, values: { type: t }, keywords: [typeLabel(t)] })),
      preview: (a) => `preview ${a.target} as ${a.type}`,
      action: 'Show',
      run: (a) => run('representation.set', a),
    },
    {
      id: 'representation.color-by',
      title: 'Color by',
      category: 'Representation',
      icon: 'palette',
      alias: 'color by',
      when,
      params: () => ({
        target: PD.Text('', { label: 'Target' }),
        theme: PD.Select(
          'chain-id',
          themeTiles.map((t) => [t.id, t.label] as [string, string]),
        ),
        // Edited by the PAE theme's own editor (the form), never offered a second time as a field.
        paeCutoff: PD.Numeric(5, { min: 1, max: 30, step: 1 }, { isHidden: true, label: 'PAE cut-off' }),
      }),
      fields: { target: { format: 'target' }, theme: { before: 'by' } },
      reshapes: ['theme'],
      defaults: withTarget,
      action: 'Color',
      run: (a) => run('representation.color-by', a),
    },
    {
      id: 'superposition.by-chains',
      title: 'Superpose by chains',
      category: 'Superposition',
      icon: 'layers',
      when,
      params: () => ({
        target: PD.Text('', { label: 'Target' }),
        reference: PD.Text('', { label: 'Reference' }),
        method: PD.MappedStatic(
          'rigid',
          {
            rigid: PD.Group({
              iterations: PD.Numeric(5, { min: 1, max: 50, step: 1 }),
              cutoff: PD.Numeric(2, { min: 0.5, max: 10, step: 0.1 }),
              weights: PD.Boolean(false),
            }),
            'tm-align': PD.Group({ seedLength: PD.Numeric(7, { min: 3, max: 20, step: 1 }) }),
          },
          {
            options: [
              ['rigid', 'Rigid (RMSD)'],
              ['tm-align', 'TM-align'],
            ],
            label: 'Method',
          },
        ),
        pairs: PD.ObjectList(
          { a: PD.Text('A', { label: 'Chain' }), b: PD.Text('B', { label: 'Onto' }) },
          (p: { a: string; b: string }) => `${p.a} → ${p.b}`,
          { defaultValue: [{ a: 'A', b: 'B' }], label: 'Chain pairs' },
        ) as PD.Any,
      }),
      fields: { target: { format: 'target' }, reference: { before: 'onto', format: 'target' } },
      action: 'Superpose',
      run: (a) => run('superposition.by-chains', a),
    },
    {
      id: 'export.image',
      title: 'Export image',
      category: 'Export',
      icon: 'camera',
      when: (ctx) => (ctx.loaded ? true : 'Load a structure first.'),
      params: () => ({ width: PD.Numeric(1920, { min: 64, max: 16384, step: 1 }) }),
      fields: { width: { before: 'width', presets: [1920, 3840, 8192] } },
      view: { title: 'Export › Image', open: () => plugin.commands.run('view.open', { id: 'export' }) },
      action: 'Export',
      run: (a) => run('export.image', a),
    },
    {
      id: 'selection.set',
      title: 'Select',
      category: 'Selection',
      icon: 'crosshair',
      group: 'select',
      when: (ctx) => (ctx.loaded ? true : 'Load a structure first.'),
      params: () => ({
        target: PD.Text('', { label: 'Target' }),
        mode: PD.Select('set', [
          ['set', 'Replace'],
          ['add', 'Add'],
          ['remove', 'Subtract'],
          ['intersect', 'Intersect'],
        ]),
      }),
      fields: { target: { format: 'target' } },
      action: 'Select',
      run: (a) => run('selection.set', a),
    },
    ...(
      [
        ['selection.all', 'Select all', 'select', '2 chains · 3,624 atoms'],
        ['selection.invert', 'Invert selection', 'select', '3,604 atoms'],
      ] as const
    ).map(
      ([id, title, group, count]): CommandDefinition<MockContext> => ({
        id,
        title,
        category: 'Selection',
        icon: 'crosshair',
        group,
        when: (ctx) => (ctx.loaded ? true : 'Load a structure first.'),
        count: async () => count,
        run: (a) => run(id, a),
      }),
    ),
    {
      id: 'camera.frame',
      title: 'Frame the selection',
      category: 'Camera',
      icon: 'focus',
      group: 'camera',
      shortcut: { key: 'f' },
      scope: 'canvas',
      when: (ctx) => (ctx.loaded ? true : 'Load a structure first.'),
      run: (a) => run('camera.frame', a),
    },
    {
      id: 'camera.reset',
      title: 'Reset the camera',
      category: 'Camera',
      icon: 'rotate-ccw',
      group: 'camera',
      shortcut: { key: 'r' },
      scope: 'canvas',
      run: (a) => run('camera.reset', a),
    },
    {
      id: 'history.undo',
      title: 'Undo',
      category: 'History',
      icon: 'undo-2',
      shortcut: { key: 'z', mod: true },
      when: (ctx) => (ctx.loaded ? true : 'Nothing to undo.'),
      run: (a) => run('history.undo', a),
    },
    {
      id: 'focus.keep',
      title: 'Keep this view',
      category: 'Focus',
      icon: 'focus',
      when: (ctx) => (!ctx.loaded ? 'Nothing is loaded.' : 'Nothing is focused: pick a residue first.'),
      run: (a) => run('focus.keep', a),
    },
  ];

  const manager = new CommandManager<MockContext>({
    context: context.asReadonly,
    formats,
    preview: { set: () => {}, clear: () => {} },
  });
  manager.registerGroups([
    { id: 'load', title: 'Load', icon: 'download' },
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
          ['intersect', 'Intersect'],
        ],
        default: 'set',
      },
    },
    { id: 'camera', title: 'Camera', icon: 'focus' },
  ]);
  manager.register(defs);
  return { plugin, manager, context, applied };
}
