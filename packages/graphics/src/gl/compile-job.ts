/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { PendingWork } from './pending-work.js';

/** A pipeline, program or kernel to compile while no frame needs it (`GraphicsResources.collectCompiles`) */
export interface CompileJob {
  readonly label: string;
  /** Begins compiling without being pending work: no frame waits for it. Resolves once settled, a failure reported */
  start(): Promise<void>;
  /** Forgotten where it has not begun: the next request for it compiles anew */
  drop(): void;
}

/**
 * A compile as a backend keeps it, by its key, until it settles. A frame's request needs it (`need`): pending work from
 * then on, begun now if it only waited for idle time
 */
export class Compile implements CompileJob {
  private work: Promise<unknown> | undefined;
  private isNeeded = false;
  private isDropped = false;

  /** `onDrop`: takes it from the backend's compiles, where dropped before it began */
  constructor(
    readonly label: string,
    private readonly compile: () => Promise<unknown>,
    private readonly onDrop: () => void,
  ) {}

  private begin() {
    this.work ??= this.run();
    return this.work;
  }

  /** (what throws as it begins a failure too: whoever counts it as running is told) */
  private async run() {
    await this.compile();
  }

  start(): Promise<void> {
    if (this.isDropped) return Promise.resolve();
    return this.begin().then(
      () => {},
      (e) => {
        // else reported as pending work
        if (!this.isNeeded) console.error(`'${this.label}' failed`, e);
      },
    );
  }

  drop() {
    if (this.work || this.isDropped) return;
    this.isDropped = true;
    this.onDrop();
  }

  need(pending: PendingWork) {
    if (this.isNeeded) return;
    this.isNeeded = true;
    pending.track(this.begin(), this.label, { compiles: true });
  }
}
