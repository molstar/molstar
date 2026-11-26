/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Export view (viewer › Export): Prism's Export tab, its sections as expandable wells: Image & animation (the
// strip, the preview with the dashed crop box and Auto-crop, the options' one form, the footer's output line, Copy and
// Download), Camera (v5's facts, copy as MolViewSpec, save and load the viewport), Session & state, Upload to the state
// server, Geometry, Models; extensions' `export` sections after. Each action a command; what it did in the status line.
// A chunk of its own (`export-view.ts`): the app's start carries none of it.

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { ActionFooter } from '@molstar/ui/components/action-footer/action-footer';
import { Button } from '@molstar/ui/components/button/button';
import { Expandable, ExpandableList } from '@molstar/ui/components/expandable/expandable';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { FormGroup, ParamsForm } from '@molstar/ui/components/params/params-form';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import { Segmented } from '@molstar/ui/components/segmented/segmented';
import { TextInput } from '@molstar/ui/components/text-input/text-input';
import { type Child, domView, effect, onCleanup, Show } from '@molstar/ui/dom';
import { SectionList } from '@molstar/ui/shell/section-list';
import { ViewEmpty, ViewStack } from '@molstar/ui/shell/view-frame';
import type { StructPlugin } from '@molstar/struct-plugin';
import { defineStyles } from '@molstar/ui/styles/registry';
import type { StructViewContext } from '../../spec.js';
import { ViewerRoot } from '../../theme.js';
import { type CropBox, cameraFacts, ExportFilesModel, ExportImageModel, type ExportPorts } from './export-model.js';

// The preview and the camera's facts (layout only, viewer › Visual language): the preview at the panel's width in the
// frame's aspect, the crop dashed with the outside dimmed, the chip at its corner; the facts on two columns, a value cut
// with an ellipsis (its title the whole).
const R = `[${ViewerRoot}]`;
defineStyles(
  'struct-viewer/export',
  `@layer msui.components {
  ${R} [data-export-preview] {
    position: relative;
    margin-inline: var(--msui-inner);
    min-height: calc(40 * var(--msui-unit));
    overflow: hidden;
    border-radius: var(--msui-radius-md);
    background: var(--msui-surface-sunken);
    touch-action: none;
    cursor: crosshair;
  }
  ${R} [data-export-preview] img {
    display: block;
    width: 100%;
    height: auto;
    pointer-events: none;
  }
  ${R} [data-export-crop] {
    position: absolute;
    border: 1px dashed var(--msui-text);
    box-shadow: 0 0 0 100vmax color-mix(in oklab, var(--msui-bg), transparent 45%);
    cursor: move;
  }
  ${R} [data-export-autocrop] {
    position: absolute;
    top: var(--msui-space-1);
    right: var(--msui-space-1);
  }
  ${R} [data-export-camera] {
    display: grid;
    grid-template-columns: auto minmax(0, 1fr);
    gap: var(--msui-space-1) var(--msui-space-3);
    margin: 0;
    padding-inline: var(--msui-inner);
    font-size: var(--msui-text-sm);
  }
  ${R} [data-export-camera] dt {
    color: var(--msui-text-muted);
  }
  ${R} [data-export-camera] dd {
    margin: 0;
    min-width: 0;
    overflow: hidden;
    font-family: var(--msui-font-mono);
    white-space: nowrap;
    text-overflow: ellipsis;
  }
  ${R} [data-export-note] {
    margin: 0;
    padding-inline: var(--msui-inner);
  }
  ${R} [data-export-camera-actions] {
    display: flex;
    flex-wrap: wrap;
    gap: var(--msui-space-2);
    padding-inline: var(--msui-inner);
  }
}`,
);

/** The page's ports: a download, the clipboard (where it takes images). */
export function browserPorts(): ExportPorts {
  const clip = typeof navigator !== 'undefined' ? navigator.clipboard : undefined;
  const ClipItem = (globalThis as { ClipboardItem?: typeof ClipboardItem }).ClipboardItem;
  return {
    save(file) {
      const url = URL.createObjectURL(
        new Blob([file.bytes as BlobPart], { type: file.type ?? 'application/octet-stream' }),
      );
      const a = document.createElement('a');
      a.href = url;
      a.download = file.name;
      a.click();
      setTimeout(() => URL.revokeObjectURL(url), 1000);
    },
    ...(clip && ClipItem
      ? {
          copyImage: (bytes: Uint8Array) =>
            clip.write([new ClipItem({ 'image/png': new Blob([bytes as BlobPart], { type: 'image/png' }) })]),
        }
      : {}),
    ...(clip ? { copyText: (text: string) => clip.writeText(text) } : {}),
  };
}

/** A section's open state kept for the session (the shell's per view). */
function opened(ctx: StructViewContext, id: string, first: boolean) {
  const open = new State(ctx.shell.sectionOpen(ctx.ref, id) ?? first);
  return { open, onToggle: (o: boolean) => ctx.shell.setSectionOpen(ctx.ref, id, o) };
}

/** The preview: the frame's picture at the panel's width, the dashed crop box over it, the Auto-crop chip. */
function Preview(props: { model: ExportImageModel; image: ReadonlyState<string | undefined> }) {
  const { model } = props;
  let surface!: HTMLElement;
  const box = derive([model.crop, model.autoCrop], (c, auto) => (auto ? undefined : c));
  const at = (e: PointerEvent) => {
    const r = surface.getBoundingClientRect();
    return { x: r.width ? (e.clientX - r.left) / r.width : 0, y: r.height ? (e.clientY - r.top) / r.height : 0 };
  };
  // a drag with no box starts one; on the box, moves it
  const down = (e: PointerEvent) => {
    const start = at(e);
    const was = model.crop.value;
    const inside =
      was && start.x >= was.x && start.x <= was.x + was.width && start.y >= was.y && start.y <= was.y + was.height;
    surface.setPointerCapture?.(e.pointerId);
    const move = (m: PointerEvent) => {
      const p = at(m);
      if (inside && was) model.setCrop({ ...was, x: was.x + p.x - start.x, y: was.y + p.y - start.y });
      else
        model.setCrop({
          x: Math.min(start.x, p.x),
          y: Math.min(start.y, p.y),
          width: Math.abs(p.x - start.x),
          height: Math.abs(p.y - start.y),
        });
    };
    const up = () => {
      surface.removeEventListener('pointermove', move);
      surface.removeEventListener('pointerup', up);
    };
    surface.addEventListener('pointermove', move);
    surface.addEventListener('pointerup', up);
  };
  const key = (e: KeyboardEvent) => {
    const step = e.shiftKey ? 0.1 : 0.01;
    const d = { ArrowLeft: [-step, 0], ArrowRight: [step, 0], ArrowUp: [0, -step], ArrowDown: [0, step] }[e.key];
    if (d) {
      e.preventDefault();
      model.nudge(d[0], d[1]);
    } else if (e.key === 'Delete' || e.key === 'Backspace') model.setCrop(undefined);
  };
  const pc = (v: number) => `${+(v * 100).toFixed(3)}%`;
  const style = (c: CropBox) => `left: ${pc(c.x)}; top: ${pc(c.y)}; width: ${pc(c.width)}; height: ${pc(c.height)}`;
  surface = (
    <div
      data-export-preview=""
      tabIndex={0}
      aria-label="The frame: drag to crop, arrows move the crop, Delete clears it"
      onPointerDown={down}
      onKeyDown={key}
    >
      <Show when={props.image}>{(src) => <img src={src} alt="" draggable={false} />}</Show>
      <Show when={box}>{(c) => <div data-export-crop="" style={style(c)} />}</Show>
      <span data-export-autocrop="" onPointerDown={(e: PointerEvent) => e.stopPropagation()}>
        <Button size="xs" pressed={model.autoCrop} onClick={() => model.autoCrop.set(!model.autoCrop.value)}>
          Auto-crop
        </Button>
      </span>
    </div>
  ) as HTMLElement;
  return surface;
}

function ImageSection(props: { ctx: StructViewContext; model: ExportImageModel; say: (t: string) => void }) {
  const { model, ctx } = props;
  const plugin = ctx.plugin;
  const image = new State<string | undefined>(undefined);
  let url: string | undefined;
  let busy = false;
  // the preview through the one image path, small: again after the view rests (a camera's move, a size's change)
  const refresh = async () => {
    if (busy || !plugin.commands.get('export.image') || !ctx.viewer.stage) return;
    const plan = model.plan.value;
    if (!('width' in plan)) return;
    busy = true;
    try {
      const k = 320 / Math.max(plan.width, plan.height);
      const bytes = await model.render({
        size: { width: Math.max(16, Math.round(plan.width * k)), height: Math.max(16, Math.round(plan.height * k)) },
        format: 'png',
      });
      if (typeof URL !== 'undefined' && URL.createObjectURL) {
        if (url) URL.revokeObjectURL(url);
        url = URL.createObjectURL(new Blob([bytes as BlobPart], { type: 'image/png' }));
        image.set(url);
      }
    } catch {
      // no view, or the lane busy: the last picture stays
    } finally {
      busy = false;
    }
  };
  let timer: ReturnType<typeof setTimeout> | undefined;
  const later = () => {
    if (timer) clearTimeout(timer);
    timer = setTimeout(() => void refresh(), 300);
  };
  const camera = (plugin.models as { camera?: { view(id: string): ReadonlyState<unknown> } }).camera;
  if (camera) effect(camera.view('main'), later);
  effect(model.plan, later);
  effect(model.request, () => void model.check());
  onCleanup(() => {
    if (timer) clearTimeout(timer);
    if (url) URL.revokeObjectURL(url);
  });
  const run = (f: () => Promise<string>) => () => void f().then(props.say, (e: unknown) => props.say(String(e)));
  return (
    <ViewStack>
      {model.animation ? (
        <Segmented
          options={[
            { value: 'image', label: 'Image', icon: 'image' },
            { value: 'animation', label: 'Animation', icon: 'play' },
          ]}
          value={model.mode}
          aria-label="Image or animation"
        />
      ) : null}
      <Preview model={model} image={image} />
      <FormGroup>
        <ParamsForm form={model.form} />
      </FormGroup>
      <ActionFooter
        label="Download"
        info={model.output}
        disabled={derive(model.reason, (r) => r !== undefined)}
        reason={model.reason}
        onApply={run(() => model.download())}
        secondary={{ label: 'Copy', onClick: run(() => model.copy()) }}
      />
    </ViewStack>
  );
}

function CameraSection(props: { plugin: StructPlugin; files: ExportFilesModel; say: (t: string) => void }) {
  const { plugin, files } = props;
  const camera = (plugin.models as unknown as { camera?: { view(id: string): ReadonlyState<never> } }).camera;
  const facts = camera ? derive(camera.view('main'), (c) => cameraFacts(c)) : undefined;
  // Load viewport: ui's file field (v5's), read and set as the camera
  const load = new ParamsFormModel(
    { viewport: PD.File({ accept: '.json,application/json', label: 'Load viewport' }) },
    { viewport: null as never },
    {
      onChange: (v) => {
        const f = (v.viewport as { file?: File } | null)?.file;
        if (f)
          void f
            .text()
            .then((t) => files.loadViewport(t))
            .then(props.say);
      },
    },
  );
  return (
    <ViewStack>
      {facts ? (
        <dl data-export-camera="">
          {derive(facts, (f) =>
            f.rows.map(([k, v]) => (
              <>
                <dt>{k}</dt>
                <dd title={v}>{v}</dd>
              </>
            )),
          )}
        </dl>
      ) : null}
      <div data-export-camera-actions="">
        <Button size="sm" onClick={() => facts && void files.copyCamera(facts.value.mvs).then(props.say)}>
          Copy MVS camera
        </Button>
        <Button size="sm" onClick={() => void files.saveViewport().then(props.say)}>
          Save viewport
        </Button>
      </div>
      <ParamsForm form={load} />
    </ViewStack>
  );
}

/** A section's action through a command, greyed with the command's reason. */
function Action(props: {
  files: ExportFilesModel;
  command: string;
  label: string;
  run: () => Promise<string>;
  say: (t: string) => void;
  secondary?: { label: string; onClick(): void };
  info?: string;
}) {
  const reason = new State(props.files.reason(props.command));
  return (
    <ActionFooter
      label={props.label}
      disabled={derive(reason, (r) => r !== undefined)}
      reason={reason}
      onApply={() => void props.run().then(props.say, (e: unknown) => props.say(String(e)))}
      {...(props.secondary ? { secondary: props.secondary } : {})}
      {...(props.info ? { info: props.info } : {})}
    />
  );
}

function Section(props: {
  ctx: StructViewContext;
  id: string;
  title: string;
  first?: boolean;
  footer?: () => Child;
  children: () => Child;
}) {
  const o = opened(props.ctx, props.id, !!props.first);
  const el = (
    <Expandable
      title={props.title}
      open={o.open}
      onToggle={o.onToggle}
      {...(props.footer ? { footer: props.footer } : {})}
    >
      {() => <ViewStack>{props.children()}</ViewStack>}
    </Expandable>
  ) as HTMLElement;
  el.setAttribute('data-section', props.id);
  return el;
}

export const ExportPanel = domView<StructViewContext>(({ ctx }) => {
  const { plugin, viewer } = ctx;
  const ports = browserPorts();
  const say = (t: string) => viewer.status.post(t);
  const image = new ExportImageModel(plugin, ports);
  const files = new ExportFilesModel(plugin, ports);
  const has = (id: string) => plugin.commands.get(id) !== undefined;
  const text = (s: State<string>, label: string, placeholder?: string) => (
    <TextInput
      value={s}
      aria-label={label}
      {...(placeholder ? { placeholder } : {})}
      onInput={(v: string) => s.set(v)}
    />
  );
  return (
    <ExpandableList>
      <Section ctx={ctx} id="image" title={image.animation ? 'Image & animation' : 'Image'} first>
        {() => <ImageSection ctx={ctx} model={image} say={say} />}
      </Section>
      <Section ctx={ctx} id="camera" title="Camera">
        {() => <CameraSection plugin={plugin} files={files} say={say} />}
      </Section>
      <Section
        ctx={ctx}
        id="session"
        title="Session & state"
        footer={() => (
          <Action
            files={files}
            command="session.save"
            label="Save session"
            info="mod+S"
            run={() => files.saveSession('archive')}
            say={say}
            secondary={{ label: 'Save state', onClick: () => void files.saveSession('tree').then(say) }}
          />
        )}
      >
        {() => (
          <>
            {text(files.sessionName, 'Name', 'From the loaded entries')}
            <ParamsForm form={files.session} />
            <p class="msui-muted" data-export-note="">
              A session keeps the data in the file; a state says how to build the scene again (the data load from where
              they came from).
            </p>
          </>
        )}
      </Section>
      <Section
        ctx={ctx}
        id="upload"
        title="Upload to the state server"
        footer={() => (
          <Action files={files} command="session.upload" label="Upload" run={() => files.upload()} say={say} />
        )}
      >
        {() => (
          <>
            {text(files.uploadName, 'Name')}
            {text(files.uploadDescription, 'Description')}
          </>
        )}
      </Section>
      <Section ctx={ctx} id="geometry" title="Geometry">
        {() => (
          <ViewEmpty>
            {has('export.geometry')
              ? 'glTF, STL, OBJ: what the canvas shows.'
              : 'Not in this viewer: the geometry exporters (glTF, STL, OBJ) are the geo-export extension’s.'}
          </ViewEmpty>
        )}
      </Section>
      <Section
        ctx={ctx}
        id="models"
        title="Models"
        footer={() => (
          <Action files={files} command="export.models" label="Export" run={() => files.exportModels()} say={say} />
        )}
      >
        {() => (
          <>
            <Segmented
              options={[
                { value: 'mmcif', label: 'mmCIF' },
                { value: 'bcif', label: 'BinaryCIF' },
              ]}
              value={files.modelFormat}
              aria-label="Format"
            />
            <Segmented
              options={[
                { value: 'all', label: 'Structures' },
                { value: 'selection', label: 'Selection' },
              ]}
              value={derive(files.modelSelection, (s) => (s ? 'selection' : 'all'))}
              onChange={(v: string) => files.modelSelection.set(v === 'selection')}
              aria-label="What"
            />
          </>
        )}
      </Section>
      <SectionList shell={ctx.shell} slot="export" ctx={ctx} collapsed />
    </ExpandableList>
  );
});
