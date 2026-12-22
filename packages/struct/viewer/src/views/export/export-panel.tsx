/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The Export view (viewer › Export): the Export tab, its sections as expandable wells: Image & animation (the
// strip, the preview with the dashed crop box and Auto-crop, the options' one form, the footer's output line, Copy and
// Download), Camera (v5's facts, copy as MolViewSpec), Session & state, Upload to the state
// server, Geometry, Models; extensions' `export` sections after. Each action a command; what it did in the status line.
// A chunk of its own (`export-view.ts`): the app's start carries none of it.

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { ActionFooter } from '@molstar/ui/components/action-footer/action-footer';
import { Button } from '@molstar/ui/components/button/button';
import { Expandable, ExpandableList } from '@molstar/ui/components/expandable/expandable';
import { FormGroup } from '@molstar/ui/components/field/row';
import { ParamsForm } from '@molstar/ui/forms/params/params-form';
import { segmentedFits } from '@molstar/ui/components/segmented/fits';
import type { IconName } from '@molstar/ui/components/icon/icon';
import { Segmented } from '@molstar/ui/components/segmented/segmented';
import { type Child, domView, effect, onActive, onCleanup, Show } from '@molstar/ui/dom';
import { SectionList } from '@molstar/ui/shell/section-list';
import { ViewEmpty, ViewStack } from '@molstar/ui/components/view/blocks';
import { ViewHost } from '@molstar/ui/shell/view-frame';
import type { StructPlugin } from '@molstar/struct-plugin';
import { defineStyles } from '@molstar/ui/styles/registry';
import type { ExportOutputContext, StructViewContext } from '../../spec.js';
import { ViewerRoot } from '../../root.js';
import { Choice } from '../field-row.js';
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
  /* the well: the picture centred in it, at most 80 units high (a tall frame narrower, never off to a side) */
  ${R} [data-export-well] {
    display: flex;
    justify-content: center;
    align-items: center;
    margin-inline: var(--msui-inner);
    min-height: calc(40 * var(--msui-unit));
    overflow: hidden;
    border-radius: var(--msui-radius-md);
    background: var(--msui-surface-sunken);
  }
  ${R} [data-export-preview] {
    position: relative;
    flex: none;
    max-width: 100%;
    overflow: hidden;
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
    height: 100%;
    pointer-events: none;
  }
  /* the region encoded where it is not the box moved (an Expand, an animation's fitted box): quieter, not a target */
  ${R} [data-export-encoded] {
    position: absolute;
    border: 1px dotted var(--msui-text-muted);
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
  /* the crop's controls a row under the well (v5's), never over the picture or the box's handles: the switch at the
     start, Crop and Reset crop at the end */
  ${R} [data-export-crop-controls] {
    display: flex;
    align-items: center;
    gap: var(--msui-space-1);
    margin-inline: var(--msui-inner);
    min-height: var(--msui-control-height, calc(5 * var(--msui-unit)));
  }
  ${R} [data-export-crop-controls] > [data-export-spacer] {
    flex: 1;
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

/**
 * The formats this page encodes: PNG, JPEG and JPEG HDR (a JPEG with its gain map) everywhere, WebP where the browser
 * writes it (Safari before 14 did not).
 */
export function imageFormats(doc: Document | undefined = globalThis.document): ImageFormat[] {
  let webp = false;
  try {
    webp = !!doc && doc.createElement('canvas').toDataURL('image/webp').startsWith('data:image/webp');
  } catch {
    webp = false;
  }
  return webp ? ['png', 'jpeg', 'jpeg-hdr', 'webp'] : ['png', 'jpeg', 'jpeg-hdr'];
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

/** The preview's most height: the well's 80 units (a tall frame's picture narrower, centred). */
const PreviewMostHeight = 'calc(80 * var(--msui-unit))';

/**
 * The preview: the frame's picture centred in its well, the dashed crop box over it with a handle on each edge and
 * corner, the region encoded where it differs (`encoded`) a quieter dotted outline; under the well, the crop's controls (v5's `CropControls`): the Auto-crop switch, and with it off Crop and,
 * while the box is not the whole frame, Reset crop. A drag on a handle resizes the box, inside it moves it, outside
 * draws a new one (a manual crop: Auto-crop off); the pointer's down takes no selection (the page's selection over the
 * picture was the "selected" tint).
 */
export function Preview(props: { model: ExportImageModel; image: ReadonlyState<string | undefined> }) {
  const { model } = props;
  let surface!: HTMLElement;
  // Auto-crop's box once claimed (a settled preview's), else the manual one
  const box = derive([model.crop, model.autoCrop, model.autoBox], () => model.shownCrop());
  // the picture's size in the well: the frame's aspect, the well's width or its most height, whichever is less
  const size = derive(model.previewImage, (img) => {
    if (!img) return '';
    const ratio = +(img.width / img.height).toFixed(4);
    return `aspect-ratio: ${img.width} / ${img.height}; width: min(100%, calc(${PreviewMostHeight} * ${ratio}))`;
  });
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
      style={size}
      // focusable once it has a picture (a size): before, a 0 × 0 stop in the tab order
      tabIndex={derive(model.previewImage, (img) => (img ? 0 : undefined))}
      aria-label="The frame: drag to crop, drag the crop's edges and corners to resize it, arrows move it, Delete clears it"
      onPointerDown={down}
      onKeyDown={key}
    >
      <Show when={props.image}>{(src) => <img src={src} alt="" draggable={false} />}</Show>
      <Show when={model.encoded}>{(c) => <div data-export-encoded="" style={style(c)} />}</Show>
      <Show when={box}>
        {(c) => (
          <div data-export-crop="" style={style(c)}>
            {CropHandles.map((h) => (
              <span data-export-handle={h} style={`cursor: ${HandleCursor[h]}`} />
            ))}
          </div>
        )}
      </Show>
    </div>
  ) as HTMLElement;
  const off = derive(model.autoCrop, (on) => !on);
  return (
    <div class="msui-block" style="display: grid; gap: var(--msui-space-1);">
      <div data-export-well="">{surface}</div>
      <div data-export-crop-controls="" role="toolbar" aria-label="Crop">
        {/* v5's switch, its state in its label ("Auto-crop On", "Auto-crop Off") and pressed */}
        <Button size="xs" icon="crop" pressed={model.autoCrop} onClick={() => model.setAutoCrop(!model.autoCrop.value)}>
          {derive(model.autoCrop, (on) => `Auto-crop ${on ? 'On' : 'Off'}`)}
        </Button>
        <span data-export-spacer="" />
        <Show when={off}>
          {() => (
            <Button size="xs" onClick={() => void model.cropToContent()}>
              Crop
            </Button>
          )}
        </Show>
        <Show when={model.cropped}>
          {() => (
            <Button size="xs" onClick={() => model.resetCrop()}>
              Reset crop
            </Button>
          )}
        </Show>
      </div>
    </div>
  );
}

/**
 * The Image section: the shared frame (the preview with its crop, Resolution, Axes, Scale, Legend: viewer › Export,
 * Outputs) for every output, then the image's own options and footer, or with `export-output` parts (an animation)
 * the Image | … switch over them and each output's view below the frame.
 */
function ImageSection(props: { ctx: StructViewContext; model: ExportImageModel; say: (t: string) => void }) {
  const { ctx, model } = props;
  const outputs = ctx.shell.sections('export-output');
  // the picked output's part, none for the image (nor for a part no longer there)
  const picked = derive([model.mode, outputs], (m, o) => o.find((s) => s.id === m));
  effect(outputs, (o) => model.offerOutputs(o.map((s) => s.id)));
  const outputCtx: ExportOutputContext = { ...ctx, exportFrame: model.frameForm };
  return (
    <ViewStack>
      <Show when={derive(outputs, (o) => (o.length ? o : undefined))}>
        {(o) => (
          <OutputSwitch options={[['image', 'Image'], ...o.map((s) => [s.id, s.title] as const)]} value={model.mode} />
        )}
      </Show>
      <SharedFrame model={model} />
      <Show when={derive(picked, (p) => !p)}>{() => <ImageBody {...props} />}</Show>
      {/* the output's view draws the frame's rows on its form's columns (`ExportOutputContext.exportFrame`) */}
      <Show when={picked}>{(part) => <ViewHost renderer={part.render} ctx={outputCtx} />}</Show>
    </ViewStack>
  );
}

/**
 * Image | an output: a mode flipped, a strip while its names fit (ui styles §5, when a strip fits), else a labelled
 * select.
 */
function OutputSwitch(props: { options: readonly (readonly [string, string])[]; value: State<string> }) {
  // an icon and a label on each, as the other strips (the image's; an output's a film: an animation, a turntable)
  const options = props.options.map(([value, label]) => ({
    value,
    label,
    icon: (value === 'image' ? 'image' : 'film') as IconName,
  }));
  return segmentedFits(options) ? (
    <Segmented options={options} value={props.value} aria-label="Output" />
  ) : (
    <FormGroup>
      <Choice label="Output" options={props.options} value={props.value} onChange={(v) => props.value.set(v)} />
    </FormGroup>
  );
}

/**
 * The shared frame's preview, kept current while shown, and its crop; its rows (`frameForm`) are drawn by each output on
 * its own form's columns (one `FormGroup`: the rows of a section share one value column).
 */
function SharedFrame(props: { model: ExportImageModel }) {
  const { model } = props;
  // the preview kept current while the section is shown (the model's: viewer › Export › Image); its picture as a URL
  const image = new State<string | undefined>(undefined);
  let url: string | undefined;
  // live only while shown: a hidden tab (the scope inactive) or a folded section (unmounted) pauses it
  let stop: (() => void) | undefined;
  onActive((active) => {
    stop?.();
    stop = active ? model.watch() : undefined;
  });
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
  onCleanup(() => {
    stop?.();
    if (url) URL.revokeObjectURL(url);
  });
  return <Preview model={model} image={image} />;
}

/** The image's own options (Format, Transparent, Name, the path tracer's) and its footer (Download, Copy). */
function ImageBody(props: { ctx: StructViewContext; model: ExportImageModel; say: (t: string) => void }) {
  const { model } = props;
  effect(model.request, () => void model.check());
  const run = (f: () => Promise<string>) => () => void f().then(props.say, (e: unknown) => props.say(String(e)));
  return (
    <ViewStack>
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
        <ParamsForm form={model.frameForm} />
        <ParamsForm form={model.imageForm} />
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
  return (
    <ViewStack>
      {facts ? (
        <dl data-export-camera="">
          {/* a render function, not made nodes: fragments are emptied by the first insert, and a view paused and
              resumed (another tab, then Export again) draws its reactive children again */}
          {derive(
            facts,
            (f) => () =>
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
      </div>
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
  // `view.export { output }` (its subject): that output picked (the command menu's "Export a video…")
  const pick = (subject: unknown) => {
    const output = (subject as { output?: unknown } | undefined)?.output;
    if (typeof output === 'string') image.mode.set(output);
  };
  pick(ctx.subject.value);
  onCleanup(ctx.subject.listen(pick));
  const files = new ExportFilesModel(plugin, ports);
  const has = (id: string) => plugin.commands.get(id) !== undefined;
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
            run={() => files.saveSession('archive')}
            say={say}
            secondary={{ label: 'Save state', onClick: () => void files.saveSession('tree').then(say) }}
          />
        )}
      >
        {() => (
          <>
            <ParamsForm form={files.session} />
            <p class="msui-muted" data-export-note="">
              A session keeps the data in the file; a state says how to build the scene again (the data load from where
              they came from). To prepare the session (how it shows, for how long), use Snapshots: a snapshot with the
              default settings is made otherwise.
            </p>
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
              {/* a format picked once: a select (ui styles §5, when a strip fits) */}
              <ParamsForm form={files.geometry} />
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
        {() => <ParamsForm form={files.models} />}
      </Section>
      <SectionList shell={ctx.shell} slot="export-section" ctx={ctx} collapsed />
    </ExpandableList>
  );
});
