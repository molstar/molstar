/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The words a picture has beside its color (plugin › Values, Words): `opacity`, `colorBy` and `style`, each by the key
// the panel's row has, and `visible`, the eye of any node.

import { type ReadonlyState, State } from '@molstar/core/reactive';
import { nearest } from '@molstar/core/util/nearest';
import type { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { TxSpec } from '@molstar/ui/commands/transactions';
import { updateOf } from '../../models/overlay.js';
import type { SceneNode } from '../../models/scene-types.js';
import type { StructFeatureContext } from '../../spec.js';
import { joined } from '../../values/joined.js';
import { personRuns } from '../../values/person.js';
import type { StructValueWord, ValueChoice, ValueSource } from '../../values/types.js';
import { themeSpecs, type Theme } from './color-value.js';
import type { SceneNodeParams } from './read-node.js';

type Of = Pick<StructValueWord, 'names'> & { of?(node: SceneNode): boolean };
const namesOf = (own: Of) => (own.names ? { names: own.names } : {});

/** Refuses any option: the word has none. */
export const noOptions = (title: string, line: string) => (o: object) =>
  Object.keys(o).length ? `${title} has no options: ${line}` : undefined;

const paramsOf = (ctx: StructFeatureContext, node: SceneNode) =>
  ctx.engine.state.data.cells.get(node.id)?.transform.params as
    | { type?: { name: string; params?: { alpha?: unknown } } }
    | undefined;

export const OpacityWord = {
  id: 'opacity',
  title: 'an opacity',
  label: 'Opacity',
  kind: 'number',
  aliases: ['alpha', 'transparency', 'transparent'],
  checkOptions: noOptions('An opacity', "plugin.value('ligand', 'opacity')"),
} as const;
const OpacityLimits = { min: 0, max: 1, step: 0.01 };

/** A number from 0 to 1 at a key. */
export function opacitySource(spec: TxSpec<number | undefined>): ValueSource<number, number, number | undefined> {
  return {
    spec,
    limits: () => OpacityLimits,
    read: (now) => now,
    write: (asked) => {
      const n = typeof asked === 'string' && (asked as string).trim() ? Number(asked) : asked;
      return typeof n === 'number' && Number.isFinite(n)
        ? { value: Math.min(1, Math.max(0, n)) }
        : { refused: `'${String(asked)}' is no number: 0 (clear) to 1` };
    },
  };
}

/** The opacity of a picture; of a component, all its pictures' as one. */
export function opacityWord(ctx: StructFeatureContext, own: Of = {}): StructValueWord<number, number> {
  return {
    ...OpacityWord,
    ...namesOf(own),
    joins: 'component',
    has: (n) => (!own.of || own.of(n)) && !!updateOf(n) && typeof paramsOf(ctx, n)?.type?.params?.alpha === 'number',
    source: (nodes) => {
      const specs = nodes.map(
        (n) =>
          ctx.models.scene.paramSpec(n.id, `type:${paramsOf(ctx, n)!.type!.name}/alpha`, updateOf(n)!, () =>
            personRuns(ctx),
          ) as TxSpec<number>,
      );
      const all = joined(
        ctx,
        nodes.map((n) => n.id),
        specs,
        { agree: Object.is, spread: (value) => value },
      );
      return {
        ...opacitySource(all.spec),
        ...(all.keys ? { keys: all.keys } : {}),
        note: (now) =>
          now === undefined && all.mixed() ? 'Its pictures differ in opacity: one here is for all of them' : undefined,
      };
    },
  };
}

export const VisibleWord = {
  id: 'visible',
  title: 'an eye',
  label: 'Shown',
  kind: 'boolean',
  aliases: ['shown', 'show', 'hidden', 'hide', 'visibility', 'eye', 'display'],
  checkOptions: noOptions('Shown or hidden', "plugin.value('ligand', 'visible')"),
} as const;

export const shownSource = (spec: TxSpec<boolean>): ValueSource<boolean, boolean> => ({
  spec,
  read: (now) => now,
  write: (asked) => (typeof asked === 'boolean' ? { value: asked } : { refused: `'${String(asked)}': true or false` }),
});

/** Whether a node is shown: its own eye, what is under it keeping its own. */
export function visibleWord(
  ctx: StructFeatureContext,
  kinds: readonly string[],
  own: Of = {},
): StructValueWord<boolean> {
  return {
    ...VisibleWord,
    ...namesOf(own),
    has: (n) => (!own.of || own.of(n)) && kinds.includes(n.kind),
    source: ([n]) => shownSource(ctx.models.scene.eyeSpec(n.id, () => personRuns(ctx))),
  };
}

/** The choices of a picture's param, as its form lists them: read once it is bound. */
function choicesOf(ctx: StructFeatureContext, node: SceneNode, param: string): ReadonlyState<readonly ValueChoice[]> {
  const choices = new State<readonly ValueChoice[]>([]);
  const { run } = ctx.commands as unknown as {
    run(id: string, args: object): Promise<{ ok: boolean; value?: SceneNodeParams | null }>;
  };
  void run('scene.read-node', { node: node.id }).then((r) => {
    const def = r.ok ? (r.value?.definition[param] as PD.Mapped<PD.NamedParams> | undefined) : undefined;
    if (def?.type === 'mapped')
      choices.set(
        def.select.options.map(([value, label, group]) => (group ? { value, label, group } : { value, label })),
      );
  });
  return choices.asReadonly;
}

/** A mapped param read and written by the name of its case; its own params are the command's defaults. */
function byName(
  title: string,
  read: () => ReadonlyState<readonly ValueChoice[]>,
): Omit<ValueSource<string, string, Theme | undefined>, 'spec'> {
  let state: ReadonlyState<readonly ValueChoice[]> | undefined;
  // (asked for where it is bound, not each time the name is read)
  const choices = () => (state ??= read());
  return {
    choices,
    read: (now) => now?.name,
    write: (asked, now) => {
      const text = String(asked).trim();
      const all = choices().value;
      const small = text.toLowerCase();
      const is = all.find((c) => c.value === text) ?? all.find((c) => c.label.toLowerCase() === small);
      if (now && now.name === (is?.value ?? text)) return { value: now };
      if (is || (!all.length && text)) return { value: { name: is?.value ?? text, params: {} } };
      const near =
        all.find((c) => small.length > 2 && c.value.startsWith(small))?.value ??
        nearest(
          small,
          all.map((c) => c.value),
        );
      return { refused: `No ${title} '${text.slice(0, 40)}'${near ? `: did you mean '${near}'?` : ''}` };
    },
  };
}

const isPicture = (n: SceneNode) => n.kind === 'representation';

/** What a picture is colored by; of a component, all its pictures'. The key is the color's: one theme, whole. */
export function colorByWord(ctx: StructFeatureContext): StructValueWord<string> {
  return {
    id: 'colorBy',
    title: 'a coloring',
    label: 'Color by',
    kind: 'choice',
    aliases: ['coloring', 'colorTheme', 'colorScheme', 'color-by', 'theme', 'scheme'],
    checkOptions: noOptions('A coloring', "plugin.value('polymer', 'colorBy')"),
    joins: 'component',
    has: isPicture,
    source: (nodes) => {
      const all = joined(
        ctx,
        nodes.map((n) => n.id),
        themeSpecs(ctx, nodes),
        {
          agree: (a, b) => a?.name === b?.name,
          spread: (theme, before) => (theme.name === before.name ? before : theme),
        },
      );
      return {
        ...byName('coloring', () => choicesOf(ctx, nodes[0], 'colorTheme')),
        spec: all.spec,
        ...(all.keys ? { keys: all.keys } : {}),
        note: (now) => (!now && all.mixed() ? 'Its pictures are colored differently' : undefined),
      };
    },
  };
}

/** How a picture is drawn: each its own, never a component's several as one. */
export function styleWord(ctx: StructFeatureContext): StructValueWord<string> {
  return {
    id: 'style',
    title: 'a style',
    label: 'Style',
    kind: 'choice',
    aliases: ['type', 'representation', 'repr', 'look', 'showAs', 'drawAs'],
    checkOptions: noOptions('A style', "plugin.value('polymer', 'style')"),
    has: isPicture,
    source: ([node]) => ({
      ...byName('style', () => choicesOf(ctx, node, 'type')),
      spec: ctx.models.scene.paramSpec(node.id, 'type', updateOf(node)!, () => personRuns(ctx)) as TxSpec<
        Theme | undefined
      >,
    }),
  };
}
