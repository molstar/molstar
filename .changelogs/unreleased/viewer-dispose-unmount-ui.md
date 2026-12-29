## Plugin UI

- [5.x] Fix the classic UI staying mounted after its plugin is disposed (`Viewer.dispose()`): `renderReact18` returns a
  function that unmounts it, and a custom `render` of `createPluginUI` can return one
