// Shared API on top of the wasm
// `smoothGeometries(geometries, scaleM, mode, reduceVertices, smoothOutline, pinCorners, minAreaM2)`.

const MODES = ["smooth", "simplify"];

function checkCrs(input) {
  const name = input?.crs?.properties?.name;
  if (name && !/(EPSG::?4326|CRS84)$/i.test(name)) {
    throw new Error(
      `geoagro-smooth only supports WGS84 (EPSG:4326), got ${name}; reproject the layer first`,
    );
  }
}

const isGeometry = (g) => g == null || g.type === "Polygon" || g.type === "MultiPolygon";

/**
 * @param {(geoms: any[], scale: number, mode: string, reduceVertices: boolean, smoothOutline: boolean, pinCorners: boolean, minAreaM2: number) => {geometries: any[], swappedAreaM2: number}} smoothGeometries
 */
export function createApi(smoothGeometries) {
  function smoothWithStats(input, { scale, mode = "smooth", reduceVertices, smoothOutline = false, pinCorners = false, minArea = 0 } = {}) {
    if (typeof scale !== "number") throw new TypeError("options.scale (meters) is required");
    if (!MODES.includes(mode)) throw new TypeError(`options.mode must be one of ${MODES.join(", ")}`);
    if (reduceVertices !== undefined && typeof reduceVertices !== "boolean") {
      throw new TypeError("options.reduceVertices must be a boolean");
    }
    if (typeof smoothOutline !== "boolean") throw new TypeError("options.smoothOutline must be a boolean");
    if (typeof pinCorners !== "boolean") throw new TypeError("options.pinCorners must be a boolean");
    if (typeof minArea !== "number" || !(minArea >= 0) || !Number.isFinite(minArea)) {
      throw new TypeError("options.minArea must be a number >= 0 (square meters)");
    }
    if (mode === "simplify" && reduceVertices === false) {
      throw new TypeError('mode "simplify" always reduces vertices; to keep them, use mode "smooth"');
    }
    checkCrs(input);

    let features = null; // Features whose geometries we smooth, if any.
    let geoms;
    if (input?.type === "FeatureCollection") features = input.features;
    else if (input?.type === "Feature") features = [input];
    else if (Array.isArray(input) && input.some((x) => x?.type === "Feature")) features = input;
    if (features) geoms = features.map((f) => f.geometry ?? null);
    else geoms = Array.isArray(input) ? input : [input];

    const bad = geoms.find((g) => !isGeometry(g));
    if (bad) throw new TypeError(`only Polygon and MultiPolygon are supported, got ${bad.type}`);

    const { geometries, swappedAreaM2 } = smoothGeometries(geoms, scale, mode, reduceVertices ?? false, smoothOutline, pinCorners, minArea);
    let data;
    if (!features) data = Array.isArray(input) ? geometries : geometries[0];
    else {
      const out = features.map((f, i) => ({ ...f, geometry: geometries[i] }));
      if (input.type === "FeatureCollection") data = { ...input, features: out };
      else if (input.type === "Feature") data = out[0];
      else data = out;
    }
    return { data, swappedAreaM2 };
  }

  /**
   * Smooth (or simplify) the borders shared between polygons. Returns the
   * same shape as the input (a copy); properties are kept.
   */
  function smooth(input, options) {
    return smoothWithStats(input, options).data;
  }

  return { smooth, smoothWithStats };
}
