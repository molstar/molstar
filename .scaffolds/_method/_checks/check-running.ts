/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A Vitest reporter: the test files under way, each with when it began (ms), kept in the file `CHECK_RUNNING` names, so
// that a run past its time can be stopped and the file it hung in named.
import { writeFileSync } from "node:fs";

interface Module {
  moduleId: string;
}

export default class {
  private readonly at = new Map<string, number>();
  private write() {
    writeFileSync(process.env.CHECK_RUNNING!, JSON.stringify(Object.fromEntries(this.at)));
  }
  onTestModuleQueued(m: Module) {
    this.at.set(m.moduleId, Date.now());
    this.write();
  }
  onTestModuleEnd(m: Module) {
    this.at.delete(m.moduleId);
    this.write();
  }
}
