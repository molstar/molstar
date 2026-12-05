## Plugin: attach a canvas after load

- `PluginContext.attachCanvas3d(canvas3d, context)` attaches a canvas before or after a load, adding the representations that exist (rolled back if it fails); `detachCanvas3d()` detaches it keeping the scene. `initViewer` after a load now draws what is loaded.
- `behaviors.canvas3d.attached`: each canvas attached (`undefined` after a detach); particle tiles and the animation loop's wake follow the canvas attached now.
- `PluginContext.pendingWork`: what the engine started and has not finished (tasks, commands by id, focus representation, volume streaming, scheduled immediates and timers); `TaskManager.runningCount`, `PluginCommandManager.inFlight`.
