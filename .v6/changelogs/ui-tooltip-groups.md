## UI: tooltip groups

- A tooltip, once shown, hands off to the next anchor of its group at once (the nearest `data-tip-group`, else a toolbar, menu, tree, list, tab strip, grid); another group waits again. `data-tip-group="none"` opts out.
- `CommandRefusal` takes `field?`: a `check` that refuses names the param, carried to the outcome's `field` and the form's.
