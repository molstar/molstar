## Graphics: marking fully transparent parts

- `Canvas3DParams.marking.markInvisible` (on by default, v5's behaviour): a marked part of opacity 0 keeps its
  outline. Off, a part hidden by transparency shows no mark (its fill was already none). In the Struct\* viewer:
  Settings › Marking › Mark invisible.
- `Renderer.renderMarkingMask` takes it as an optional fourth argument; the global uniform `uMarkInvisible`.
