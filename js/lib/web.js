import init, { smoothGeometries } from "../pkg-web/geoagro_smooth_js.js";
import { createApi } from "./api.js";

let loaded = false;
/** Resolves when the engine (WebAssembly) is loaded: `await ready` before the first call. */
export const ready = init().then(() => {
  loaded = true;
});
export const { smooth, smoothWithStats } = createApi((...args) => {
  if (!loaded) throw new Error("geoagro-smooth is still loading: `await ready` first");
  return smoothGeometries(...args);
});
