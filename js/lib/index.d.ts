import type { Feature, FeatureCollection, MultiPolygon, Polygon } from "geojson";

export type PolygonalGeometry = Polygon | MultiPolygon;
export type Input =
  | FeatureCollection<PolygonalGeometry | null>
  | Feature<PolygonalGeometry | null>
  | Feature<PolygonalGeometry | null>[]
  | PolygonalGeometry
  | (PolygonalGeometry | null)[];

export interface Options {
  /**
   * Meters. For "smooth", the smoothing scale (3 to 5 times the pixel size
   * works well); for "simplify", the Douglas-Peucker tolerance. 0 returns
   * the input unchanged.
   */
  scale: number;
  /** "smooth" (default): curved borders; "simplify": fewer vertices, straight borders. */
  mode?: "smooth" | "simplify";
}

/** Resolves when the WebAssembly engine is loaded. */
export const ready: Promise<void>;

/**
 * Smooth (or simplify) the borders shared between polygons, so neighbors
 * keep fitting together. WGS84 (EPSG:4326) only. Returns a copy with the
 * same shape as the input; properties are kept.
 */
export function smooth<T extends Input>(input: T, options: Options): T;

/** Like `smooth`, plus the area (m²) that moved from a polygon to a neighbor. */
export function smoothWithStats<T extends Input>(input: T, options: Options): { data: T; swappedAreaM2: number };
