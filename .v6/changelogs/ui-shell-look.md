## UI: the shell

- Titles, tabs and other strong labels use weight 500 (was 600, which drew Helvetica Neue's Bold on macOS); a view's
  title is 12 px, as a tab is (was 14).
- The button that brings the rail back shows the app's own Home icon (its view at the rail's head); the Mol\* star only
  for an app without one.
- The active pane's accent line is off by default; an app names the panes that are peers (`ShellView`'s `paneMark`), and
  the line shows only while two or more of them do. A panel beside the content no longer draws it.
