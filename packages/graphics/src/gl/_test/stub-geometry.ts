/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The stub device with memory: buffers hold their bytes, queue writes and copies land in the queue's order, and a
// submission reads the triangles its draws would draw, from the ranges bound then (`GeometryDevice.takeDrawn`). So a
// test sees what the GPU sees of writes made between commands recorded and submitted. Direct draws only.

import { createStubDevice } from './stub-gpu.js';

export interface GeometryDevice {
  readonly device: GPUDevice;
  /**
   * per draw of the submissions since the last call that binds the attribute at `location`, its first component at each
   * vertex drawn, by the triangles, or at each instance; a submission throws where a draw reads past a range bound
   */
  takeDrawn(location: number): number[][];
  /** `size` bytes of `buffer` now */
  read(buffer: GPUBuffer, offset: number, size: number): Uint8Array;
}

type Bound = { buffer: GPUBuffer; offset: number; size: number };
type State = { pipeline?: GPURenderPipelineDescriptor; vertex: Bound[]; index?: Bound };
type Draw = { state: State; indexed: boolean; count: number; instances: number; first: number; base: number };
type Command = (state: State, draws: Draw[]) => void;

export function createGeometryDevice(limits: Partial<Record<keyof GPUSupportedLimits, number>> = {}): GeometryDevice {
  const device = createStubDevice() as any;
  device.limits = { ...device.limits, ...limits };
  const memory = new WeakMap<object, Uint8Array>();
  const pipelines = new WeakMap<object, GPURenderPipelineDescriptor>();
  const bundles = new WeakMap<object, Command[]>();
  const submitted = new WeakMap<object, (() => void)[]>();
  const drawn: { read: (location: number) => number[] | undefined }[] = [];

  const own = (o: any, methods: object) => Object.assign(o, methods);
  const createBuffer = device.createBuffer;
  device.createBuffer = (desc: GPUBufferDescriptor) => {
    const buffer = createBuffer(desc);
    memory.set(buffer, new Uint8Array(desc.size));
    return own(buffer, { destroy: () => memory.delete(buffer) });
  };
  const createAsync = device.createRenderPipelineAsync;
  device.createRenderPipelineAsync = async (desc: GPURenderPipelineDescriptor) => {
    const pipeline = await createAsync(desc);
    pipelines.set(pipeline, desc);
    return pipeline;
  };

  const bytesOf = (buffer: GPUBuffer) => {
    const bytes = memory.get(buffer);
    if (!bytes) throw new Error(`a destroyed buffer read (${buffer.label})`);
    return bytes;
  };
  const viewOf = ({ buffer, offset, size }: Bound) => {
    const bytes = bytesOf(buffer);
    return new DataView(bytes.buffer, bytes.byteOffset + offset, size);
  };

  /** the encoder of a pass or a bundle, its commands into `commands` */
  const recorder = (encoder: any, commands: Command[]) =>
    own(encoder, {
      setPipeline: (p: object) => commands.push((s) => (s.pipeline = pipelines.get(p))),
      setVertexBuffer: (slot: number, buffer: GPUBuffer, offset = 0, size = buffer.size - offset) =>
        commands.push((s) => (s.vertex[slot] = { buffer, offset, size })),
      setIndexBuffer: (buffer: GPUBuffer, _: string, offset = 0, size = buffer.size - offset) =>
        commands.push((s) => (s.index = { buffer, offset, size })),
      draw: (count: number, instances = 1, first = 0, base = 0) =>
        commands.push((s, d) =>
          d.push({ state: { ...s, vertex: [...s.vertex] }, indexed: false, count, instances, first, base }),
        ),
      drawIndexed: (count: number, instances = 1, first = 0, _vertex = 0, base = 0) =>
        commands.push((s, d) =>
          d.push({ state: { ...s, vertex: [...s.vertex] }, indexed: true, count, instances, first, base }),
        ),
      executeBundles: (list: Iterable<object>) => {
        for (const b of [...list]) {
          const recorded = bundles.get(b);
          if (recorded) commands.push((_, d) => run(recorded, d));
        }
      },
    });
  const run = (commands: readonly Command[], draws: Draw[]) => {
    const state: State = { vertex: [] };
    for (const c of commands) c(state, draws);
  };

  const readDraw = ({ state, indexed, count, instances, first, base }: Draw) => {
    const descriptor = state.pipeline;
    if (!descriptor) return;
    const vertices: number[] = [];
    if (indexed) {
      const { index } = state;
      if (!index || (first + count) * 4 > index.size) throw new Error('indices drawn past their range');
      const view = viewOf(index);
      for (let i = 0; i < count; ++i) vertices.push(view.getUint32((first + i) * 4, true));
    } else {
      for (let i = 0; i < count; ++i) vertices.push(first + i);
    }
    // read at the submission: the memory then
    const read = new Map<number, number[]>();
    const buffers = [...(descriptor.vertex.buffers ?? [])] as GPUVertexBufferLayout[];
    buffers.forEach((layout, slot) => {
      const bound = state.vertex[slot];
      const instanced = layout.stepMode === 'instance';
      if (instanced && (base + instances) * layout.arrayStride > bound.size) {
        throw new Error('instances drawn past their range');
      }
      const view = viewOf(bound);
      const items = instanced ? Array.from({ length: instances }, (_, i) => base + i) : vertices;
      for (const a of layout.attributes) {
        read.set(
          a.shaderLocation,
          items.map((v) => {
            const at = v * layout.arrayStride + a.offset;
            return at + 4 <= bound.size ? view.getFloat32(at, true) : NaN;
          }),
        );
      }
    });
    drawn.push({ read: (location) => read.get(location) });
  };

  const createBundleEncoder = device.createRenderBundleEncoder;
  device.createRenderBundleEncoder = (desc: unknown) => {
    const commands: Command[] = [];
    const encoder = createBundleEncoder(desc);
    const finish = encoder.finish;
    return own(recorder(encoder, commands), {
      finish: () => {
        const bundle = finish();
        bundles.set(bundle, commands);
        return bundle;
      },
    });
  };
  const createEncoder = device.createCommandEncoder;
  device.createCommandEncoder = (desc: unknown) => {
    const work: (() => void)[] = [];
    const encoder = createEncoder(desc);
    const { beginRenderPass, finish } = encoder;
    return own(encoder, {
      beginRenderPass: (d: unknown) => {
        const commands: Command[] = [];
        work.push(() => {
          const draws: Draw[] = [];
          run(commands, draws);
          for (const d of draws) readDraw(d);
        });
        return recorder(beginRenderPass(d), commands);
      },
      copyBufferToBuffer: (from: GPUBuffer, fromOffset: number, to: GPUBuffer, toOffset: number, size: number) =>
        work.push(() => bytesOf(to).set(bytesOf(from).slice(fromOffset, fromOffset + size), toOffset)),
      finish: () => {
        const buffer = finish();
        submitted.set(buffer, work);
        return buffer;
      },
    });
  };
  device.queue.writeBuffer = (
    buffer: GPUBuffer,
    offset: number,
    data: ArrayBuffer | ArrayBufferView,
    dataOffset = 0,
    size?: number,
  ) => {
    // offset and size in elements of a typed array, in bytes of a buffer
    const view = ArrayBuffer.isView(data);
    const bpe = view ? ((data as Uint8Array).BYTES_PER_ELEMENT ?? 1) : 1;
    const length = size !== undefined ? size * bpe : data.byteLength - dataOffset * bpe;
    const source = view
      ? new Uint8Array(data.buffer, data.byteOffset + dataOffset * bpe, length)
      : new Uint8Array(data as ArrayBuffer, dataOffset, length);
    bytesOf(buffer).set(source, offset);
  };
  device.queue.submit = (list: Iterable<object>) => {
    for (const b of list) for (const w of submitted.get(b) ?? []) w();
  };

  return {
    device,
    read: (buffer, offset, size) => bytesOf(buffer).slice(offset, offset + size),
    takeDrawn: (location) => {
      const out: number[][] = [];
      for (const d of drawn) {
        const values = d.read(location);
        if (values) out.push(values);
      }
      drawn.length = 0;
      return out;
    },
  };
}
