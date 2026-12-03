import { createRequire } from "node:module";
import { createApi } from "./api.js";

const require = createRequire(import.meta.url);
const wasm = require("../pkg-node/geoagro_smooth_js.js");

/** Resolves when the engine is loaded (in Node it is loaded right away). */
export const ready = Promise.resolve();
export const { smooth, smoothWithStats } = createApi(wasm.smoothGeometries);
