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
import { ViewEmpty, ViewHost, ViewStack } from '@molstar/ui/shell/view-frame';
import type { StructPlugin } from '@molstar/struct-plugin';
import { defineStyles } from '@molstar/ui/styles/registry';
import type { StructViewContext } from '../../spec.js';
import { ViewerRoot } from '../../theme.js';
import { browserPorts } from './browser-ports.js';
import {
  type CropBox,
  type CropHandle,
  CropHandles,
  cameraFacts,
  ExportFilesModel,
  ExportImageModel,
  type ImageFormat,
  outputsTitle,
  pngDataUrl,
} from './export-model.js';

// The preview and the camera's facts (layout only, viewer › Visual language): the preview at the panel's width in the
// frame's aspect, the crop dashed with the outside dimmed, the chip at its corner; the facts on two columns, a value cut
// with an ellipsis (its whole text a tooltip while cut: `data-tip-overflow`).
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
    /* a drag takes no selection: the page's selection over the picture tinted it as if selected */
    user-select: none;
    -webkit-user-select: none;
    -webkit-tap-highlight-color: transparent;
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
  /* the handles inside the box (never past the frame): the corners and the edges' middles */
  ${R} [data-export-handle] {
    position: absolute;
    width: calc(2 * var(--msui-unit));
    height: calc(2 * var(--msui-unit));
    border: 1px solid var(--msui-text);
    background: var(--msui-surface);
    box-sizing: border-box;
  }
  ${R} [data-export-handle*='n'] { top: 0; }
  ${R} [data-export-handle*='s'] { bottom: 0; }
  ${R} [data-export-handle*='w'] { left: 0; }
  ${R} [data-export-handle*='e'] { right: 0; }
  ${R} [data-export-handle='n'], ${R} [data-export-handle='s'] { left: calc(50% - var(--msui-unit)); }
  ${R} [data-export-handle='e'], ${R} [data-export-handle='w'] { top: calc(50% - var(--msui-unit)); }
  ${R} [data-export-autocrop] {
    position: absolute;
    display: flex;
    gap: var(--msui-space-1);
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
  ${R} [data-export-copy-fallback] {
    display: grid;
    gap: var(--msui-space-2);
    justify-items: start;
  }
  ${R} [data-export-copy-fallback] img {
    display: block;
    max-width: calc(100% - 2 * var(--msui-inner));
    margin-inline: var(--msui-inner);
    border-radius: var(--msui-radius-md);
  }
  ${R} [data-export-copy-fallback] > button {
    margin-inline-start: var(--msui-inner);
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

/** The formats this page encodes: PNG and JPEG everywhere, WebP where the browser writes it (Safari before 14 did not). */
export function imageFormats(doc: Document | undefined = globalThis.document): ImageFormat[] {
  let webp = false;
  try {
    webp = !!doc && doc.createElement('canvas').toDataURL('image/webp').startsWith('data:image/webp');
  } catch {
    webp = false;
  }
  return webp ? ['png', 'jpeg', 'webp'] : ['png', 'jpeg'];
}

/** A section's open state kept for the session (the shell's per view). */
function opened(ctx: StructViewContext, id: string, first: boolean) {
  const open = new State(ctx.shell.sectionOpen(ctx.ref, id) ?? first);
  return { open, onToggle: (o: boolean) => ctx.shell.setSectionOpen(ctx.ref, id, o) };
}

/** A handle's cursor: the compass's resize, the box's move. */
const HandleCursor: Record<Exclude<CropHandle, 'move'>, string> = {
  n: 'ns-resize',
  s: 'ns-resize',
  e: 'ew-resize',
  w: 'ew-resize',
  ne: 'nesw-resize',
  sw: 'nesw-resize',
  nw: 'nwse-resize',
  se: 'nwse-resize',
};

/**
 * The preview: the frame's picture at the panel's width, the dashed crop box over it with a handle on each edge and
 * corner, the Auto-crop chip. A drag on a handle resizes the box, inside it moves it, outside draws a new one; the
 * pointer's down takes no selection (the page's selection over the picture was the "selected" tint).
 */
function Preview(props: { model: ExportImageModel; image: ReadonlyState<string | undefined> }) {
  const { model } = props;
  let surface!: HTMLElement;
  // Auto-crop's box once claimed (a settled preview's), else the drawn one
  const box = derive([model.crop, model.autoCrop, model.autoBox], () => model.shownCrop());
  const at = (e: PointerEvent) => {
    const r = surface.getBoundingClientRect();
    return { x: r.width ? (e.clientX - r.left) / r.width : 0, y: r.height ? (e.clientY - r.top) / r.height : 0 };
  };
  const down = (e: PointerEvent) => {
    if (e.button > 0) return;
    // no text or image selection and no native drag from the press; the keys still reach the frame
    e.preventDefault();
    surface.focus({ preventScroll: true });
    const start = at(e);
    const from = box.value;
    const handle = (e.target as Element | null)?.closest?.('[data-export-handle]')?.getAttribute('data-export-handle');
    const inside =
      from &&
      start.x >= from.x &&
      start.x <= from.x + from.width &&
      start.y >= from.y &&
      start.y <= from.y + from.height;
    const grip = (handle as CropHandle | null) ?? (inside ? 'move' : undefined);
    surface.setPointerCapture?.(e.pointerId);
    const move = (m: PointerEvent) => {
      const p = at(m);
      if (grip && from) model.dragCrop(from, grip, p.x - start.x, p.y - start.y);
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
      surface.removeEventListener('pointercancel', up);
    };
    surface.addEventListener('pointermove', move);
    surface.addEventListener('pointerup', up);
    surface.addEventListener('pointercancel', up);
  };
  // the design's keys: arrows move the box a frame pixel (Shift: 10), Alt+arrows its right and bottom edges
  const key = (e: KeyboardEvent) => {
    const step = e.shiftKey ? 10 : 1;
    const d = { ArrowLeft: [-step, 0], ArrowRight: [step, 0], ArrowUp: [0, -step], ArrowDown: [0, step] }[e.key];
    if (d) {
      e.preventDefault();
      if (e.altKey) model.resizeCrop(d[0], d[1]);
      else model.nudge(d[0], d[1]);
    } else if (e.key === 'Delete' || e.key === 'Backspace') model.setCrop(undefined);
  };
  const pc = (v: number) => `${+(v * 100).toFixed(3)}%`;
  const style = (c: CropBox) => `left: ${pc(c.x)}; top: ${pc(c.y)}; width: ${pc(c.width)}; height: ${pc(c.height)}`;
  surface = (
    <div
      data-export-preview=""
      tabIndex={0}
      aria-label="The frame: drag to crop, drag the crop's edges and corners to resize it, arrows move it, Delete clears it"
      onPointerDown={down}
      onKeyDown={key}
    >
      <Show when={props.image}>{(src) => <img src={src} alt="" draggable={false} />}</Show>
      <Show when={box}>
        {(c) => (
          <div data-export-crop="" style={style(c)}>
            {CropHandles.map((h) => (
              <span data-export-handle={h} style={`cursor: ${HandleCursor[h]}`} />
            ))}
          </div>
        )}
      </Show>
      <span data-export-autocrop="" onPointerDown={(e: PointerEvent) => e.stopPropagation()}>
        <Button size="xs" pressed={model.autoCrop} onClick={() => model.autoCrop.set(!model.autoCrop.value)}>
          Auto-crop
        </Button>
        <Button size="xs" onClick={() => void model.cropToContent()}>
          Crop
        </Button>
        {/* Reset crop while the crop is not a new export's (Auto-crop) */}
        <Show when={derive([model.crop, model.autoCrop], (c, a) => !!c || !a)}>
          {() => (
            <Button size="xs" onClick={() => model.resetCrop()}>
              Reset crop
            </Button>
          )}
        </Show>
      </span>
    </div>
  ) as HTMLElement;
  return surface;
}

/**
 * The Image section: the image's body, or with `export-output` parts (an animation, slice-3) the Image | … switch over
 * the image's body and each output's view (viewer › Export › Image).
 */
function ImageSection(props: { ctx: StructViewContext; model: ExportImageModel; say: (t: string) => void }) {
  const { ctx, model } = props;
  const outputs = ctx.shell.sections('export-output');
  // the picked output's part, none for the image (nor for a part no longer there)
  const picked = derive([model.mode, outputs], (m, o) => o.find((s) => s.id === m));
  return (
    <ViewStack>
      <Show when={derive(outputs, (o) => (o.length ? o : undefined))}>
        {(o) => (
          <Segmented
            options={[{ value: 'image', label: 'Image' }, ...o.map((s) => ({ value: s.id, label: s.title }))]}
            value={model.mode}
            aria-label="Output"
          />
        )}
      </Show>
      <Show when={derive(picked, (p) => !p)}>{() => <ImageBody {...props} />}</Show>
      <Show when={picked}>{(part) => <ViewHost renderer={part.render} ctx={ctx} />}</Show>
    </ViewStack>
  );
}

function ImageBody(props: { ctx: StructViewContext; model: ExportImageModel; say: (t: string) => void }) {
  const { model } = props;
  // the preview kept current while the section is shown (the model's: viewer › Export › Image); its picture as a URL
  const image = new State<string | undefined>(undefined);
  let url: string | undefined;
  const stop = model.watch();
  effect(model.previewImage, (img) => {
    if (!img || typeof document === 'undefined' || typeof URL === 'undefined' || !URL.createObjectURL) return;
    const canvas = document.createElement('canvas');
    canvas.width = img.width;
    canvas.height = img.height;
    const c2d = canvas.getContext?.('2d');
    if (!c2d) return;
    c2d.putImageData(new ImageData(new Uint8ClampedArray(img.data), img.width, img.height), 0, 0);
    canvas.toBlob((blob) => {
      if (!blob) return;
      if (url) URL.revokeObjectURL(url);
      url = URL.createObjectURL(blob);
      image.set(url);
    });
  });
  effect(model.request, () => void model.check());
  onCleanup(() => {
    stop();
    if (url) URL.revokeObjectURL(url);
  });
  const run = (f: () => Promise<string>) => () => void f().then(props.say, (e: unknown) => props.say(String(e)));
  return (
    <ViewStack>
      <Preview model={model} image={image} />
      <Show when={model.copyFallback}>
        {(png) => (
          <div data-export-copy-fallback="">
            <p class="msui-muted" data-export-note="">
              No clipboard for images here: copy the image by hand (right-click, Copy image), or Download.
            </p>
            <img src={pngDataUrl(png)} alt="The image to copy" />
            <Button size="sm" onClick={() => model.copyFallback.set(undefined)}>
              Done
            </Button>
          </div>
        )}
      </Show>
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
                <dd data-tip-overflow="">{v}</dd>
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
  const reason = props.files.reasonOf(props.command);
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
  title: string | ReadonlyState<string>;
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
  const maxWaitMs = viewer.spec.export?.frame?.maxWaitMs;
  const image = new ExportImageModel(plugin, ports, {
    formats: imageFormats(),
    ...(maxWaitMs !== undefined ? { maxWaitMs } : {}),
  });
  onCleanup(() => image.dispose());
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
      <Section
        ctx={ctx}
        id="image"
        title={derive(ctx.shell.sections('export-output'), (o) => outputsTitle(o.map((s) => s.title)))}
        first
      >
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
      {has('export.geometry') ? (
        <Section
          ctx={ctx}
          id="geometry"
          title="Geometry"
          footer={() => (
            <Action
              files={files}
              command="export.geometry"
              label="Export"
              run={() => files.exportGeometry()}
              say={say}
            />
          )}
        >
          {() => (
            <>
              <Segmented
                options={[
                  { value: 'glb', label: 'glTF' },
                  { value: 'stl', label: 'STL' },
                  { value: 'obj', label: 'OBJ' },
                  { value: 'usdz', label: 'USDZ' },
                ]}
                value={files.geometryFormat}
                aria-label="Format"
              />
              <p class="msui-muted" data-export-note="">
                What the canvas shows, as a 3D file: glTF for most 3D tools, STL for printing, USDZ for AR.
              </p>
            </>
          )}
        </Section>
      ) : (
        <Section ctx={ctx} id="geometry" title="Geometry">
          {() => (
            <ViewEmpty>
              Not in this viewer: the geometry exporters (glTF, STL, OBJ, USDZ) are the geo-export extension’s.
            </ViewEmpty>
          )}
        </Section>
      )}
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
      <SectionList shell={ctx.shell} slot="export-section" ctx={ctx} collapsed />
    </ExpandableList>
  );
});
