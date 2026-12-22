/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { Child } from '../../dom/index.js';
import type { FieldBinding } from '../../components/field/field-binding.js';
import type { ParamsFormLabels } from './labels.js';

/** What an editor is given for a row: the param, its value's binding, and the names the row's label carries. */
export interface ParamEditorContext {
  /** The param's name and its path in the form (`group/name`, as `ParamsFormModel.error`'s). */
  name: string;
  path: string;
  /** The row's label text, and the id of the node that has it (name the control by it: `aria-labelledby`). */
  label: string;
  labelId: string;
  param: PD.Any;
  binding: FieldBinding;
  labels: ParamsFormLabels;
}

/** A control for a param, drawn on the value column of its row in place of the default one. */
export type ParamEditor = (context: ParamEditorContext) => Child;

/** One key of the registry: a param type, a field format, or a provider (`registry:name`). */
export type ParamEditorKey = { type: string } | { format: string } | { provider: string };

/** What a form knows about a row to find its editor with: the param's type, and what its host says about it. */
export interface ParamEditorMatch {
  type: string;
  format?: string;
  provider?: string;
}

/**
 * The editor registry (commands.md, Parameter UI everywhere): the form draws a row with the editor registered for its
 * provider, else its format, else its type, else its own control. Read by every form given it, so a param looks and
 * edits the same wherever it appears.
 */
export class ParamsEditors {
  readonly #byProvider = new Map<string, ParamEditor>();
  readonly #byFormat = new Map<string, ParamEditor>();
  readonly #byType = new Map<string, ParamEditor>();

  /** Registers an editor (a later one for the same key replaces it); returns what removes it. */
  register(key: ParamEditorKey, editor: ParamEditor): () => void {
    const [map, id] =
      'provider' in key
        ? ([this.#byProvider, key.provider] as const)
        : 'format' in key
          ? ([this.#byFormat, key.format] as const)
          : ([this.#byType, key.type] as const);
    map.set(id, editor);
    return () => {
      if (map.get(id) === editor) map.delete(id);
    };
  }

  /** The editor for a row: its provider's, else its format's, else its type's. */
  find(match: ParamEditorMatch): ParamEditor | undefined {
    return (
      (match.provider !== undefined ? this.#byProvider.get(match.provider) : undefined) ??
      (match.format !== undefined ? this.#byFormat.get(match.format) : undefined) ??
      this.#byType.get(match.type)
    );
  }
}
