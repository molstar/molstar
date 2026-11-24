/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The inspector of the picked row (views.md, The inspector's form), below the tree at a fixed height: header, facts,
// quick settings (the type strip, the theme tiles with the theme's own quick view, opacity), then the full form in
// folds. Every control is `@molstar/ui`'s params form over the engine's `ParamDefinition`s (one form); every edit runs
// a command with the changed path (commands.md, Parameter UI everywhere). The theme tiles and the extension's plot are
// the viewer's parts (providers).

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Button } from '@molstar/ui/components/button/button';
import { Expandable } from '@molstar/ui/components/expandable/expandable';
import { Icon } from '@molstar/ui/components/icon/icon';
import { ParamsForm } from '@molstar/ui/components/params/params-form';
import { Segmented } from '@molstar/ui/components/segmented/segmented';
import { For, Show, watch } from '@molstar/ui/dom';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import type { SceneNode } from '../../support/fake-plugin.js';
import { themeLabel, typeLabel } from '../../support/fake-plugin.js';
import type { SceneCtx } from './context.js';
import {
  atDefault,
  cartoonProfile,
  cartoonProfilePath,
  opacityParams,
  reprTypes,
  themeOf,
  type ThemeProvider,
  typeParams,
  without,
} from './data.js';
import { PaeEditor, PaeThumb } from './plots.js';

const muted = 'color: var(--msui-text-muted);';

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
      <ParamsForm form={form} />
    </div>
  );
  return { form, view };
}

const pick = (params: PD.Params, keys: readonly string[]) => Object.fromEntries(keys.map((k) => [k, params[k]]));
const omit = (params: PD.Params, keys: readonly string[]) =>
  Object.fromEntries(Object.entries(params).filter(([k]) => !keys.includes(k)));

const themeValues = (n: SceneNode) => (n.repr?.params.theme as Record<string, unknown> | undefined) ?? {};
const writeTheme = (n: SceneNode, next: Record<string, unknown>, changed: string) => ({
  theme: { ...themeValues(n), [changed]: next[changed] },
});

/** A painted tile per theme: its swatch strip, the current one ringed. */
function ThemeTiles(props: { ctx: SceneCtx; id: string; theme: ReadonlyState<string> }) {
  const { ctx } = props;
  return (
    <div role="group" aria-label="Color theme" style="display: flex; flex-wrap: wrap; gap: var(--msui-space-1);">
      {ctx.themes.map((t) => (
        <button
          type="button"
          aria-label={t.ext ? `${t.label} (${t.ext})` : t.label}
          aria-pressed={derive(props.theme, (c) => String(c === t.id))}
          data-tip={t.ext ? `${t.label} · ${t.ext}` : t.label}
          style={derive(
            props.theme,
            (c) =>
              `width: 36px; height: 22px; padding: 0; border: 0; border-radius: var(--msui-radius-sm); cursor: pointer; background: linear-gradient(90deg, ${t.swatch.length > 1 ? t.swatch.join(', ') : `${t.swatch[0]}, ${t.swatch[0]}`}); box-shadow: ${c === t.id ? '0 0 0 2px var(--msui-surface), 0 0 0 4px var(--msui-accent)' : 'inset 0 0 0 1px var(--msui-line)'};`,
          )}
          onClick={() => ctx.run('representation.color-by', { node: props.id, theme: t.id })}
        />
      ))}
    </div>
  );
}

/** The theme's quick view: its key params (and its plot), or its name and a generic summary when it has none. */
function ThemeQuick(props: { ctx: SceneCtx; id: string; theme: ThemeProvider }) {
  const { ctx, theme } = props;
  const node = ctx.node(props.id);
  if (!theme.quick.length && !theme.own) {
    // No quick view: its name and the generic summary (EC-250).
    const count = Object.keys(theme.params).length;
    return (
      <div style={`padding-inline: var(--msui-inner); ${muted} font-size: var(--msui-text-xs);`}>
        {theme.label}
        {theme.ext ? ` · ${theme.ext}` : ''} · {count} option{count === 1 ? '' : 's'}
      </div>
    );
  }
  const { view } = nodeForm(ctx, props.id, pick(theme.params, theme.quick), themeValues, writeTheme);
  const cutoff = derive(node, (n) => Number(themeValues(n!).cutoff ?? 5));
  return (
    <div style="display: flex; align-items: center; gap: var(--msui-space-2);">
      <div style="flex: 1; min-width: 0;">{view}</div>
      {theme.own === 'pae' ? (
        <div style="padding-inline-end: var(--msui-inner);">
          <PaeThumb cutoff={cutoff} />
        </div>
      ) : null}
    </div>
  );
}

/** The theme's options fold body: its own editor where it has one, else the generic form (EC-250). */
function ThemeOptions(props: { ctx: SceneCtx; id: string; theme: ThemeProvider }) {
  const { ctx, theme, id } = props;
  const node = ctx.node(id);
  const cutoff = derive(node, (n) => Number(themeValues(n!).cutoff ?? 5));
  const rest = theme.own ? omit(theme.params, ['cutoff']) : theme.params;
  const { view } = nodeForm(ctx, id, rest, themeValues, writeTheme);
  return (
    <div style="display: grid; gap: var(--msui-space-2);">
      {theme.own === 'pae' ? (
        <PaeEditor
          cutoff={cutoff}
          onCommit={(v) =>
            ctx.run('representation.update', {
              node: id,
              params: { theme: { ...themeValues(node.value!), cutoff: v } },
            })
          }
        />
      ) : null}
      {view}
    </div>
  );
}

/** The type's params; a third-level group opens as a page with a back row (EC-251). */
function TypeOptions(props: { ctx: SceneCtx; id: string; type: string }) {
  const { ctx, id, type } = props;
  const node = ctx.node(id);
  const full = typeParams[type];
  const deep = type === 'cartoon';
  const params = deep ? without(full, cartoonProfilePath) : full;
  const main = nodeForm(
    ctx,
    id,
    params,
    (n) => n.repr?.params ?? {},
    (_n, next, changed) => ({ [changed]: next[changed] }),
  );
  const page = new State<boolean>(false);
  const profileOf = (n: SceneNode) => {
    const d = (n.repr?.params.detail as any) ?? {};
    return (d.helix?.profile as Record<string, unknown> | undefined) ?? {};
  };
  const profile = deep
    ? nodeForm(ctx, id, cartoonProfile, profileOf, (n, next) => {
        const d = (n.repr?.params.detail as any) ?? {};
        const defaults = PD.getDefaultValues(full).detail as any;
        const detail = { ...defaults, ...d };
        return { detail: { ...detail, helix: { ...detail.helix, profile: { ...profileOf(n), ...next } } } };
      })
    : undefined;
  const profileCount = derive(node, (n) =>
    atDefault(cartoonProfile, { ...PD.getDefaultValues(cartoonProfile), ...profileOf(n!) }),
  );
  const page$ = (
    <Show
      when={page}
      fallback={() => (
        <div style="display: grid; gap: var(--msui-space-1);">
          {main.view}
          {deep ? (
            <div
              class="msui-row"
              role="button"
              tabIndex={0}
              style="cursor: pointer; padding-inline-start: var(--msui-inner);"
              onClick={() => page.set(true)}
              onKeyDown={(e: KeyboardEvent) => e.key === 'Enter' && page.set(true)}
            >
              <span class="msui-slot">
                <Icon name="chevron-right" />
              </span>
              <span>Detail › Helix › Profile ({derive(profileCount, (c) => `${c.same} at default`)})</span>
            </div>
          ) : null}
          {/* A param no editor claims: its value, read-only, and where it is edited (EC-248). */}
          <div class="msui-form" style="padding-block: var(--msui-space-1);">
            <span class="msui-label">Label source</span>
            <span class="msui-value" style="display: flex; gap: var(--msui-space-2); align-items: center;">
              <span style={muted}>distance #2</span>
              <Button variant="ghost" size="xs" onClick={() => ctx.run('scene.pick', { node: 'm1' })}>
                Edit in Measurements ›
              </Button>
            </span>
          </div>
        </div>
      )}
    >
      {() => (
        <div style="display: grid; gap: var(--msui-space-1);">
          <div
            class="msui-row"
            role="button"
            tabIndex={0}
            style="cursor: pointer; padding-inline-start: var(--msui-inner);"
            onClick={() => page.set(false)}
            onKeyDown={(e: KeyboardEvent) => e.key === 'Enter' && page.set(false)}
          >
            <span class="msui-slot">
              <Icon name="chevron-left" />
            </span>
            <span>{typeLabel(type)} options</span>
          </div>
          <div style={`padding-inline: var(--msui-inner); ${muted} font-size: var(--msui-text-xs);`}>
            Detail › Helix › Profile
          </div>
          {profile?.view}
        </div>
      )}
    </Show>
  );
  return page$;
}

function ReprInspector(props: { ctx: SceneCtx; id: string }) {
  const { ctx, id } = props;
  const node = ctx.node(id);
  const type = derive(node, (n) => n?.repr?.type ?? 'cartoon');
  const theme = derive(node, (n) => n?.repr?.theme ?? 'uniform');
  const opacity = nodeForm(
    ctx,
    id,
    opacityParams,
    (n) => ({ opacity: n.repr?.params.opacity ?? 1 }),
    (_n, next) => ({ opacity: next.opacity }),
  );
  const optionsOpen = new State(!!ctx.options.optionsOpen);
  const themeOpen = new State(false);
  const count = derive(node, (n) => {
    const t = n?.repr?.type ?? 'cartoon';
    return atDefault(typeParams[t], { ...PD.getDefaultValues(typeParams[t]), ...(n?.repr?.params ?? {}) });
  });
  const themeCount = derive(node, (n) => {
    const t = themeOf(n?.repr?.theme ?? '');
    return t ? atDefault(t.params, { ...PD.getDefaultValues(t.params), ...themeValues(n!) }) : { same: 0, total: 0 };
  });
  return (
    <div style="display: grid; gap: var(--msui-space-2);">
      <div class="msui-form">
        <span class="msui-label">Show as</span>
        {/* A read-only state is followed; the pick runs the command, and the strip is not re-made (the focus stays). */}
        <Segmented
          options={reprTypes.map((t) => ({ value: t.value as string, label: t.label, icon: t.icon as never }))}
          value={type}
          iconOnly
          size="md"
          aria-label="Representation type"
          onChange={(t) => ctx.run('representation.set', { node: id, type: t })}
        />
        <span class="msui-label">Color</span>
        <ThemeTiles ctx={ctx} id={id} theme={theme} />
      </div>
      <For each={derive(theme, (t) => [t])} by={(t) => t}>
        {(t) => {
          const provider = themeOf(t);
          return provider ? <ThemeQuick ctx={ctx} id={id} theme={provider} /> : <span />;
        }}
      </For>
      {opacity.view}
      <Expandable
        variant="flat"
        open={optionsOpen}
        title={derive([type, count], (t, c) => `${typeLabel(t)} options (${c.same} at default)`)}
      >
        {() => (
          // A type change makes new rows here, in place; the strip above keeps the focus (EC-38).
          <For each={derive(type, (t) => [t])} by={(t) => t}>
            {(t) => <TypeOptions ctx={ctx} id={id} type={t} />}
          </For>
        )}
      </Expandable>
      <Expandable
        variant="flat"
        open={themeOpen}
        title={derive([theme, themeCount], (t, c) => `${themeLabel(t)} options (${c.same} at default)`)}
      >
        {() => (
          <For each={derive(theme, (t) => [t])} by={(t) => t}>
            {(t) => {
              const provider = themeOf(t);
              return provider ? <ThemeOptions ctx={ctx} id={id} theme={provider} /> : <span />;
            }}
          </For>
        )}
      </Expandable>
    </div>
  );
}

function PlainFacts(props: { ctx: SceneCtx; node: SceneNode }) {
  const n = props.node;
  const rows: [string, string][] = [['Kind', n.kind]];
  if (n.target) rows.push(['Selects', JSON.stringify(n.target.select).replace(/[{}"]/g, '').replace(':', ' ')]);
  if (n.kind === 'component') {
    rows.push(['Made by', n.tags.find((t) => t.startsWith('preset:'))?.replace('preset:', 'preset ') ?? 'you']);
    rows.push(['Shown as', `${props.ctx.nodes.value.filter((c) => c.parent === n.id).length} representation(s)`]);
  }
  if (n.state === 'pending') rows.push(['State', 'Loading']);
  return (
    <div class="msui-form">
      {rows.map(([k, v]) => (
        <>
          <span class="msui-label">{k}</span>
          <span class="msui-value">{v}</span>
        </>
      ))}
    </div>
  );
}

function NodeInspector(props: { ctx: SceneCtx; id: string }) {
  const { ctx, id } = props;
  const node = ctx.node(id);
  const n0 = node.value!;
  return (
    <div style="display: flex; flex-direction: column; min-height: 0; height: 100%;">
      <div style="display: flex; align-items: center; gap: var(--msui-space-2); padding: var(--msui-space-2) var(--msui-inner) 0; font-weight: var(--msui-weight-strong);">
        <span
          style="flex: 1; min-width: 0; overflow: hidden; text-overflow: ellipsis; white-space: nowrap;"
          data-tip-overflow=""
        >
          {derive(ctx.labels, (m) => m.get(id) ?? n0.label)}
        </span>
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
      </div>
      <div style={`padding: 0 var(--msui-inner) var(--msui-space-1); ${muted} font-size: var(--msui-text-xs);`}>
        {derive(node, (n) => (n ? ctx.facts(n) : ''))}
      </div>
      <div style="flex: 1; min-height: 0; overflow-y: auto; padding-bottom: var(--msui-space-2);">
        {n0.repr ? <ReprInspector ctx={ctx} id={id} /> : <PlainFacts ctx={ctx} node={n0} />}
      </div>
    </div>
  );
}

/** The inspector at a fixed height; it closes when the picked node goes (EC-37). */
export function Inspector(props: { ctx: SceneCtx; height?: number }) {
  const { ctx } = props;
  return (
    <section
      aria-label="Inspector"
      style={`height: ${props.height ?? 320}px; flex: none; overflow: hidden; border-top: 1px solid var(--msui-line); background: var(--msui-surface);`}
    >
      <For
        each={derive(ctx.picked, (p) => (p ? [p] : []))}
        fallback={() => (
          <div style={`padding: var(--msui-space-3) var(--msui-inner); ${muted}`}>Pick a row to edit it here.</div>
        )}
      >
        {(id) => <NodeInspector ctx={ctx} id={id} />}
      </For>
    </section>
  );
}
