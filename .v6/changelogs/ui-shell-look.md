## UI: the shell

- Titles, tabs and other strong labels use weight 500 (was 600, which drew Helvetica Neue's Bold on macOS); a view's
  title is 12 px, as a tab is (was 14).
- The button that brings the rail back shows the app's own Home icon (its view at the rail's head); the Mol\* star only
  for an app without one.
- The active pane's accent line is off by default; an app names the panes that are peers (`ShellView`'s `paneMark`), and
  the line shows only while two or more of them do. A panel beside the content no longer draws it.
- The main area's panes keep the content at its least size when a view is split or moved into it (they were clamped
  only on a resize).
- A docked group with nowhere to fold to no longer disappears when its open tab is pressed; a stored layout holding one
  folded comes back unfolded.
- A view moved back into a folded group after a layout is restored shows its body again.
