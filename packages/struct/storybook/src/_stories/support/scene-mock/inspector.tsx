/** @jsxImportSource @molstar/ui/dom */

// The retired Scene mock's parts that the mocks not yet replaced still use (Particles, Sequence, State tree, Volume,
// Model Archive); they go with the last of them. The built view is `Viewer/Scene`.
//
/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The inspector of the picked row (views.md, The inspector's form; visual-language.md, the inspector example), below
// the tree at a fixed height, a view frame: the node's title and kind, the eye; the quick section (a captioned type
// strip, captioned theme swatches, the theme's own quick view, opacity with its unit), then one select per choice (type,
// color theme) with its params button. Every control is `@molstar/ui`'s; every edit runs a command (commands.md,
// Parameter UI everywhere). The extension's plot is the viewer's part (a provider).

import { derive } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Button } from '@molstar/ui/components/button/button';
import { Icon } from '@molstar/ui/components/icon/icon';
import { Legend } from '@molstar/ui/components/legend/legend';
import { ParamsForm } from '@molstar/ui/components/params/params-form';
import { Segmented } from '@molstar/ui/components/segmented/segmented';
import { Swatches, type SwatchOption } from '@molstar/ui/components/swatches/swatches';
import { type Child, domView, For, Show, watch } from '@molstar/ui/dom';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import { ShellModel, type ShellViewDef } from '@molstar/ui/shell/shell-model';
import { ViewEmpty, ViewFrame, ViewRow, ViewStack } from '@molstar/ui/shell/view-frame';
import type { SceneNode } from '../fake-plugin.js';
import { themeLabel, typeLabel } from '../fake-plugin.js';
import type { SceneCtx } from './context.js';
import { PlddtBands } from '../../extensions/model-archive/ma-data.js';
import { reprTypes, themeOf, type ThemeProvider, typeParams } from './data.js';

/** A self-describing block (a strip under its caption) on the text column: `@molstar/ui`'s `.msui-block`. */
function FullRow(props: { children: Child }) {
  return (
    <div class="msui-block" style="display: grid;">
      {props.children}
    </div>
  );
}

/**
 * A form over a node's params that follows the node (an undo, another command), except while the person is editing it
 * (focus inside its host: EC-42), and edits through a command.
 */
function nodeForm(
  ctx: SceneCtx,
  id: string,
  params: PD.Params,
  read: (n: SceneNode) => Record<string, unknown>,
  write: (n: SceneNode, next: Record<string, unknown>, changed: string) => Record<string, unknown>,
  units?: Record<string, string>,
) {
  const node = ctx.node(id);
  let host: HTMLElement | undefined;
  let applying = false;
  const form = new ParamsFormModel(params, { ...PD.getDefaultValues(params), ...read(node.value!) } as never, {
    onChange: (next, changed) => {
      applying = true;
      try {
        ctx.run('representation.update', { node: id, params: write(node.value!, next, changed) });
      } finally {
        applying = false;
      }
    },
  });
  watch([node], () => {
    const n = node.value;
    if (!n || applying || host?.contains(document.activeElement)) return;
    form.load({ ...PD.getDefaultValues(params), ...read(n) } as never);
  });
  const view = (
    <div ref={(el: HTMLElement) => (host = el)}>
      <ParamsForm form={form} units={units} />
    </div>
  );
  return { form, view };
}

const pick = (params: PD.Params, keys: readonly string[]) => Object.fromEntries(keys.map((k) => [k, params[k]]));

const themeValues = (n: SceneNode) => (n.repr?.params.theme as Record<string, unknown> | undefined) ?? {};
const writeTheme = (n: SceneNode, next: Record<string, unknown>, changed: string) => ({
  theme: { ...themeValues(n), [changed]: next[changed] },
});

const themeName = (t: ThemeProvider) => (t.ext ? `${t.label} (${t.ext})` : t.label);

/** The theme's quick view: its key params, the bands as a legend (an extension's Confidence), or its name and a summary. */
function ThemeQuick(props: { ctx: SceneCtx; id: string; theme: ThemeProvider }) {
  const { ctx, theme } = props;
  if (theme.bands) {
    return (
      <FullRow>
        <Legend items={PlddtBands.map((b) => ({ label: `${b.label} ${b.range}`, color: b.color }))} />
      </FullRow>
    );
  }
  if (!theme.quick.length) {
    // No quick view: its name and the generic summary (EC-250).
    const count = Object.keys(theme.params).length;
    return (
      <ViewRow
        label={theme.label}
        description={`${theme.ext ? `${theme.ext} · ` : ''}${count} option${count === 1 ? '' : 's'}`}
      />
    );
  }
  const { view } = nodeForm(ctx, props.id, pick(theme.params, theme.quick), themeValues, writeTheme, {});
  return view;
}

/** A choice's mapped param: one case per option, each case its own params (its params button opens them in place). */
const mapped = (list: [string, string][], paramsOf: (key: string) => PD.Params, info: { label: string }) =>
  PD.MappedStatic(list[0][0], Object.fromEntries(list.map(([key]) => [key, PD.Group(paramsOf(key))])), {
    ...info,
    options: list,
  });

/** The params that differ from what the node has now (a command carries the changed ones only). */
const changedOnly = (params: PD.Params, next: Record<string, any>, current: Record<string, any>) => {
  const defaults = PD.getDefaultValues(params) as Record<string, any>;
  return Object.fromEntries(
    Object.keys(params)
      .filter((k) => !PD.isParamEqual(params[k], next[k], current[k] ?? defaults[k]))
      .map((k) => [k, next[k]]),
  );
};

/**
 * The full form: a select per choice (type, color theme), each with its params button; a pick runs the choice's
 * command, a param inside runs `representation.update` with what changed.
 */
function ChoiceForm(props: { ctx: SceneCtx; id: string }) {
  const { ctx, id } = props;
  const node = ctx.node(id);
  const typeList = reprTypes.map((t): [string, string] => [t.value, t.label]);
  const themeList = ctx.themes.map((t): [string, string] => [t.id, themeName(t)]);
  const typeCase = (type: string): PD.Params => typeParams[type] ?? {};
  const themeCase = (id: string): PD.Params => themeOf(id)?.params ?? {};
  const params = {
    type: mapped(typeList, typeCase, { label: 'Type' }),
    colorTheme: mapped(themeList, themeCase, { label: 'Color theme' }),
  };
  const valueOf = (n: SceneNode) => {
    const type = n.repr?.type ?? 'cartoon';
    const theme = n.repr?.theme ?? 'uniform';
    const own = Object.fromEntries(Object.entries(n.repr?.params ?? {}).filter(([k]) => k in typeCase(type)));
    return {
      type: { name: type, params: { ...PD.getDefaultValues(typeCase(type)), ...own } },
      colorTheme: {
        name: theme,
        params: { ...PD.getDefaultValues(themeCase(theme)), ...themeValues(n) },
      },
    };
  };
  let host: HTMLElement | undefined;
  let applying = false;
  const form = new ParamsFormModel(params, valueOf(node.value!) as never, {
    onChange: (next: any, changed) => {
      const n = node.value!;
      const cur = valueOf(n) as any;
      applying = true;
      try {
        if (changed === 'type') {
          if (next.type.name !== cur.type.name) ctx.run('representation.set', { node: id, type: next.type.name });
          else {
            const delta = changedOnly(typeCase(next.type.name), next.type.params, cur.type.params);
            ctx.run('representation.update', { node: id, params: delta });
          }
        } else if (changed === 'colorTheme') {
          if (next.colorTheme.name !== cur.colorTheme.name) {
            ctx.run('representation.color-by', { node: id, theme: next.colorTheme.name });
          } else {
            const delta = changedOnly(themeCase(next.colorTheme.name), next.colorTheme.params, cur.colorTheme.params);
            ctx.run('representation.update', { node: id, params: { theme: { ...themeValues(n), ...delta } } });
          }
        }
      } finally {
        applying = false;
      }
    },
  });
  watch([node], () => {
    const n = node.value;
    if (!n || applying || host?.contains(document.activeElement)) return;
    form.load(valueOf(n) as never);
  });
  return (
    <div ref={(el: HTMLElement) => (host = el)}>
      <ParamsForm form={form} />
    </div>
  );
}

function ReprInspector(props: { ctx: SceneCtx; id: string; narrow?: boolean }) {
  const { ctx, id } = props;
  const node = ctx.node(id);
  const type = derive(node, (n) => n?.repr?.type ?? 'cartoon');
  const theme = derive(node, (n) => n?.repr?.theme ?? 'uniform');
  // Opacity in percent, the form's unit; the node keeps 0 to 1.
  const opacity = nodeForm(
    ctx,
    id,
    { opacity: PD.Numeric(100, { min: 0, max: 100, step: 1 }) } as PD.Params,
    (n) => ({ opacity: Math.round(((n.repr?.params.opacity as number | undefined) ?? 1) * 100) }),
    (_n, next) => ({ opacity: (next.opacity as number) / 100 }),
    { opacity: '%' },
  );
  const swatches: SwatchOption<string>[] = ctx.themes.map((t) => ({
    value: t.id,
    label: themeName(t),
    colors: t.swatch,
    dot: t.id === 'uniform',
  }));
  return (
    <ViewStack>
      <ViewStack gap="blocks">
        <FullRow>
          {/* A read-only state is followed; the pick runs the command, and the strip is not re-made (the focus stays). */}
          <Segmented
            label="Type"
            valueLabel={derive(type, (t) => typeLabel(t))}
            options={reprTypes.map((t) => ({ value: t.value as string, label: t.label, icon: t.icon as never }))}
            value={type}
            iconOnly
            size={props.narrow ? 'md' : 'lg'}
            onChange={(t) => ctx.run('representation.set', { node: id, type: t })}
          />
        </FullRow>
        <FullRow>
          <Swatches
            label="Color"
            valueLabel={derive(theme, (t) => themeLabel(t))}
            options={swatches}
            value={theme}
            onChange={(t) => ctx.run('representation.color-by', { node: id, theme: t })}
          />
        </FullRow>
        <For each={derive(theme, (t) => [t])} by={(t) => t}>
          {(t) => {
            const provider = themeOf(t);
            return provider ? <ThemeQuick ctx={ctx} id={id} theme={provider} /> : <span />;
          }}
        </For>
        {opacity.view}
      </ViewStack>
      {/* A type or theme change makes new rows here, in place; the strips above keep the focus (EC-38). */}
      <ChoiceForm ctx={ctx} id={id} />
      {/* A param no editor claims: its value, read-only, and where it is edited (EC-248). */}
      <ViewRow
        label="Label source"
        description="distance #2"
        trailing={
          <Button variant="ghost" size="xs" onClick={() => ctx.run('scene.inspect', { node: 'm1' })}>
            Edit in Measurements ›
          </Button>
        }
      />
    </ViewStack>
  );
}

function PlainFacts(props: { ctx: SceneCtx; node: SceneNode }) {
  const n = props.node;
  const rows: [string, string][] = [];
  if (n.target) rows.push(['Selects', JSON.stringify(n.target.select).replace(/[{}"]/g, '').replace(':', ' ')]);
  if (n.kind === 'component') {
    rows.push(['Made by', n.tags.find((t) => t.startsWith('preset:'))?.replace('preset:', 'preset ') ?? 'you']);
    rows.push(['Shown as', `${props.ctx.nodes.value.filter((c) => c.parent === n.id).length} representation(s)`]);
  }
  if (n.state === 'pending') rows.push(['State', 'Loading']);
  if (n.facts) rows.unshift(['Facts', n.facts]);
  return (
    <ViewStack>
      {n.id === 'x-pae' && n.state !== 'pending' ? (
        <div class="msui-block">
          <Button
            variant="primary"
            icon={<Icon name="chart-gantt" />}
            onClick={() => props.ctx.run('stage-pane.open', { id: 'pae' })}
          >
            Open the PAE plot
          </Button>
        </div>
      ) : null}
      {rows.map(([k, v]) => (
        <ViewRow plain label={k} description={v} />
      ))}
    </ViewStack>
  );
}

const kindWord = (n: SceneNode) =>
  n.repr
    ? 'Representation'
    : n.kind.startsWith('ext:')
      ? 'Extension'
      : n.kind.charAt(0).toUpperCase() + n.kind.slice(1);

/** One view frame in its own shell: the inspector's header (the node's title, its kind muted, the eye) and body. */
export function Frame(props: {
  title: string;
  kind?: string;
  actions?: () => Child;
  view: () => Child;
  /** The view fills its body and scrolls its own parts (the tree; a tree over an inspector). */
  fill?: boolean;
  /** `none`: a frame inside a fill view that the outer header already names. */
  head?: 'header' | 'none';
  /** The docked view's ✕ (shell §3.1: every view has one); a frame nested in it has none. */
  closable?: boolean;
}) {
  const shell = new ShellModel();
  const id = `scene-frame-${props.title}-${props.head ?? 'header'}`;
  const def: ShellViewDef = {
    id,
    title: props.title,
    kind: props.kind,
    icon: 'layers',
    actions: props.actions ? domView(props.actions) : undefined,
    fill: props.fill,
    render: domView(props.view),
  };
  shell.registerViews([def]);
  return (
    <ViewFrame
      shell={shell}
      ref={id}
      def={def}
      placement="docked"
      head={props.head}
      onClose={props.closable ? () => {} : undefined}
    />
  );
}

function NodeInspector(props: { ctx: SceneCtx; id: string; narrow?: boolean }) {
  const { ctx, id } = props;
  const node = ctx.node(id);
  const n0 = node.value!;
  return (
    <Frame
      title={ctx.labels.value.get(id) ?? n0.label}
      kind={kindWord(n0)}
      actions={() => (
        <Button
          variant="ghost"
          size="sm"
          title="Show or hide"
          icon={
            <Show when={derive(node, (n) => !!n?.visible)} fallback={() => <Icon name="eye-off" />}>
              {() => <Icon name="eye" />}
            </Show>
          }
          onClick={() => ctx.run('scene.set-visibility', { node: id, visible: !node.value?.visible })}
        />
      )}
      view={() =>
        n0.repr ? <ReprInspector ctx={ctx} id={id} narrow={props.narrow} /> : <PlainFacts ctx={ctx} node={n0} />
      }
    />
  );
}

/** The inspector at a fixed height; it closes when the picked node goes (EC-37). */
export function Inspector(props: { ctx: SceneCtx; height?: number; narrow?: boolean }) {
  const { ctx } = props;
  return (
    <section
      aria-label="Inspector"
      style={`height: ${props.height ?? 360}px; flex: none; display: flex; flex-direction: column;`}
    >
      <For
        each={derive(ctx.picked, (p) => (p ? [p] : []))}
        fallback={() => <Frame title="Inspector" view={() => <ViewEmpty>Pick a row to edit it here.</ViewEmpty>} />}
      >
        {(id) => <NodeInspector ctx={ctx} id={id} narrow={props.narrow} />}
      </For>
    </section>
  );
}
