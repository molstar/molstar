/** @jsxImportSource @molstar/prism-ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * Developed in collaboration with Anyfold <https://anyfold.ai/>
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { bind, domView, Dynamic, onCleanup, ParamsForm, SectionList } from '@molstar/prism-ui';
import { derive } from '@molstar/prism-ui/reactive/state';
import type { Child } from '@molstar/prism-ui/dom/jsx-types';
import { ParamsFormModel } from '@molstar/prism-ui/forms/params-form';
import type { IconName } from '@molstar/prism-ui/core';
import type { ViewerExtensionUI, ViewerUIContext } from '../../spec.js';
import type { CanvasState } from '../../sources/viewer-sources.js';
import type { EffectStatus } from '@molstar/graphics/canvas3d/effects/effect';
import { For } from '@molstar/prism-ui/dom/control-flow';
import { classes } from './_generated/status.module.css.js';
import { debounce } from '../../ui/debounce.js';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import {
  BackendLabels,
  backgroundSectionParams,
  type CanvasSection,
  canvasSectionDisabled,
  canvasSectionParams,
  sectionValues,
} from './operations.js';

// The Canvas card (parity.md §4; the mock's `registerMockCanvasSettings`): one section per group of Canvas3D's params,
// each a form over the canvas's props, applying through `canvas.settings` as the person; it follows the canvas when it
// changes elsewhere (Undo, a session, a command). Other extensions add sections to the same slot.

const Sections: readonly { id: CanvasSection; title: string; icon: IconName }[] = [
  { id: 'background', title: 'Background', icon: 'palette' },
  { id: 'lighting', title: 'Lighting & effects', icon: 'lightbulb' },
  { id: 'camera', title: 'Camera', icon: 'camera' },
  { id: 'clipping', title: 'Clipping', icon: 'scan' },
  { id: 'xr', title: 'XR', icon: 'glasses' },
  { id: 'advanced', title: 'Advanced', icon: 'sliders-horizontal' },
  // the effects not built in (an extension's), shown where the canvas draws any
  { id: 'effects', title: 'Effects', icon: 'sparkles' },
];

/** A section's form as the canvas has it: its params, and the fields shown disabled with their reasons */
type SectionView = { readonly params: PD.Params; readonly disabled: Readonly<Record<string, string>> };

/** The views by params and disabled fields: the same object for the same ones, so a form is made again only then */
const sectionViews = new WeakMap<PD.Params, Map<string, SectionView>>();

/**
 * A section's view as the canvas has it: the effects it does not draw and the passes the context does not compose
 * hidden (the Effects section: its effects not built in), the features the device can't draw disabled with the reason
 */
function viewOf(section: CanvasSection, canvas: CanvasState | undefined): SectionView {
  const params =
    section === 'effects'
      ? (canvas?.outsideEffects ?? {})
      : section === 'background'
        ? backgroundSectionParams(canvas?.underlays ?? {})
        : canvasSectionParams(section, canvas?.effects, canvas?.passes);
  const disabled: Record<string, string> = {};
  // the effects not built in (the Effects section's, the Background section's underlays): what the device can't draw
  const outside = section === 'effects' ? params : section === 'background' ? (canvas?.underlays ?? {}) : {};
  for (const id of Object.keys(outside)) {
    const reason = canvas?.unsupported[id];
    if (reason) disabled[id] = `${reason[0].toUpperCase()}${reason.slice(1)}.`;
  }
  if (section !== 'effects') Object.assign(disabled, canvasSectionDisabled(section, canvas?.unsupported));
  const key = JSON.stringify(disabled);
  let views = sectionViews.get(params);
  if (!views) sectionViews.set(params, (views = new Map()));
  let view = views.get(key);
  if (!view) views.set(key, (view = { params, disabled }));
  return view;
}

/** An underlay's status as the Background section says it: its label, what it waits for or why it fails, its errors */
interface UnderlayStatusLine {
  readonly label: string;
  readonly status: EffectStatus;
}

const sameLines = (a: readonly UnderlayStatusLine[], b: readonly UnderlayStatusLine[]) =>
  a.length === b.length && a.every((l, i) => l.label === b[i].label && l.status === b[i].status);

/**
 * The Background section's underlays that wait or fail (`ApiSources.effectStatus`: a shader background compiling, its
 * code's errors by line), under its form; nothing where they draw
 */
function UnderlayStatus(props: { ctx: ViewerUIContext }) {
  const { ctx } = props;
  const lines = derive(
    [ctx.sources.effectStatus, ctx.sources.canvas],
    (status, canvas): readonly UnderlayStatusLine[] => {
      const underlays = canvas?.underlays ?? {};
      const out: UnderlayStatusLine[] = [];
      for (const [id, param] of Object.entries(underlays)) {
        if (status[id]) out.push({ label: param.label ?? id, status: status[id] });
      }
      return out;
    },
    sameLines,
  );
  return (
    <For each={lines} by={(l) => l.status}>
      {({ label, status }) => (
        <div class={status.state === 'error' ? `${classes.status} ${classes.error}` : classes.status} role="status">
          <span>{`${label}: ${status.message}`}</span>
          {status.errors?.length ? (
            <ul class={classes.errors}>
              {status.errors.map((e) => (
                <li>{`${e.line !== undefined ? `Line ${e.line}${e.column !== undefined ? `:${e.column}` : ''}: ` : ''}${e.message}`}</li>
              ))}
            </ul>
          ) : null}
        </div>
      )}
    </For>
  );
}

/**
 * The display range in effect, said under the Lighting section's form (`CanvasState.hdr`): not in its params, so the
 * form stays as it is when the range or the screen changes
 */
function HdrStatus(props: { ctx: ViewerUIContext }) {
  const said = derive(props.ctx.sources.canvas, (c) => c?.hdr ?? '');
  return (
    <div class={classes.status} role="status">
      <span>{said}</span>
    </div>
  );
}

/**
 * The graphics backend's section: a choice of the backends the viewer has (shown only with more than one), switched
 * through `canvas.backend` as the person; it follows the canvas (a fallback, a command).
 */
function backendSection(ctx: ViewerUIContext, order: number) {
  const backends = () => ctx.sources.canvas.value?.backends ?? [];
  return {
    id: 'canvas-settings.section.backend',
    slot: 'canvas-settings' as const,
    title: 'Graphics backend',
    icon: 'monitor-cog' as const,
    keywords: ['backend', 'webgpu', 'webgl', 'renderer'],
    order,
    when: () => backends().length > 1,
    whenChanged: ctx.sources.canvas,
    render: domView(() => {
      const params = {
        backend: PD.Select<string>(
          ctx.sources.canvas.value?.backend ?? '',
          backends().map((id) => [id, BackendLabels[id] ?? id] as [string, string]),
          { description: 'Switching keeps the scene; its representations are made again' },
        ),
      };
      const f = new ParamsFormModel(
        params,
        { backend: ctx.sources.canvas.value?.backend ?? '' },
        {
          onChange: ({ backend }) => {
            if (backend && backend !== ctx.sources.canvas.value?.backend) {
              // Back to what the canvas has where the switch did not happen (the device cannot create it).
              void ctx.api.run('canvas.backend', { backend }).finally(() => {
                const c = ctx.sources.canvas.value;
                if (c) f.load({ backend: c.backend });
              });
            }
          },
        },
      );
      bind(ctx.sources.canvas, (c) => c && f.load({ backend: c.backend }));
      return <ParamsForm form={f} />;
    }),
  };
}

export function canvasSettingsUI(ctx: ViewerUIContext): ViewerExtensionUI {
  // A section's form: edits wait for the debounce, then go through `canvas.settings`; what the canvas has is loaded
  // into the form unless the person's edit is still on its way (waiting, or sent and not yet applied), so a drag is
  // not pulled back to the value of a moment ago. Only the fields edited are sent: the others, as the form last
  // loaded them, may be older than the canvas's (another writer's change meanwhile), and are kept as the canvas has them.
  const form = (section: CanvasSection, { params, disabled }: SectionView) => {
    let sending = 0;
    let edited: Record<string, unknown> = {};
    const show = () => {
      const c = ctx.sources.canvas.value;
      if (c) f.load(sectionValues(section, c.props, params, c.displayRange) as never);
    };
    const send = debounce(() => {
      const values = edited;
      edited = {};
      sending++;
      void ctx.api.run('canvas.settings', { section, values }).finally(() => {
        sending--;
        if (!sending && !send.pending) show();
      });
    });
    onCleanup(() => send.dispose());
    const c = ctx.sources.canvas.value;
    const f = new ParamsFormModel(
      params,
      (c ? sectionValues(section, c.props, params, c.displayRange) : undefined) as never,
      {
        onChange: (values, changed) => {
          edited[changed] = values[changed];
          send();
        },
        disabled,
      },
    );
    return { form: f, editing: () => send.pending || sending > 0, show };
  };
  return {
    overlays: [
      {
        id: 'canvas-settings.overlay.canvas',
        title: 'Canvas',
        render: domView(({ ctx: view }) => (
          <SectionList shell={view.shell} slot="canvas-settings" focus={view.focus} />
        )),
      },
    ],
    sections: [
      ...Sections.map((s, order) => ({
        id: `canvas-settings.section.${s.id}`,
        slot: 'canvas-settings' as const,
        title: s.title,
        icon: s.icon,
        order,
        ...(s.id === 'effects' && {
          when: () => Object.keys(ctx.sources.canvas.value?.outsideEffects ?? {}).length > 0,
          whenChanged: ctx.sources.canvas,
        }),
        render: domView(() => {
          // The effects the canvas does not draw and the passes the context does not compose hidden (the Effects
          // section: those it draws not built in), what the device can't draw disabled: the form made again when they
          // change (its params are fixed).
          const view = derive(ctx.sources.canvas, (c) => viewOf(s.id, c));
          // one component per view: `derive` computes again on a resume (a folded section unfolded), and a new
          // function would make the form again (`Dynamic` keeps the one it shows)
          const components = new WeakMap<SectionView, () => Child>();
          const componentOf = (v: SectionView) => {
            let component = components.get(v);
            if (!component) {
              component = () => {
                const p = v.params;
                const f = form(s.id, v);
                // The canvas changed elsewhere: the form follows, without reporting it as an edit.
                // Bound, not subscribed: a folded section holds no subscription (prism AGENTS.md, hidden UI).
                bind(
                  ctx.sources.canvas,
                  (c) => c && !f.editing() && f.form.load(sectionValues(s.id, c.props, p, c.displayRange) as never),
                );
                return <ParamsForm form={f.form} />;
              };
              components.set(v, component);
            }
            return component;
          };
          const component = derive(view, componentOf);
          // the Background section's underlays: where they wait or fail, under the form
          if (s.id === 'background') {
            return (
              <>
                <Dynamic component={component} />
                <UnderlayStatus ctx={ctx} />
              </>
            );
          }
          // the Lighting section's display range in effect, under the form
          if (s.id === 'lighting') {
            return (
              <>
                <Dynamic component={component} />
                <HdrStatus ctx={ctx} />
              </>
            );
          }
          return <Dynamic component={component} />;
        }),
      })),
      backendSection(ctx, Sections.length),
    ],
    toolbar: [
      {
        id: 'canvas-settings.toolbar.canvas',
        icon: 'monitor-cog',
        title: 'Canvas settings',
        group: 'scene',
        overlay: 'canvas-settings.overlay.canvas',
      },
    ],
  };
}
