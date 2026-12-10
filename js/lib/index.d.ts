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
  /**
   * In "smooth" mode, drop the vertices the smoothed curve does not need.
   * By default (false) every shared border keeps at least as many vertices
   * as it had, spread along the curve. "simplify" always reduces vertices.
   */
  reduceVertices?: boolean;
  /**
   * Also reshape the borders used by a single polygon: the outline of the
   * layer and the holes no polygon covers (default: false, they are left
   * exactly as they are). The area gained or lost there counts in
   * swappedAreaM2. Where an outline touches another polygon without sharing
   * vertices (field boundaries drawn separately), only the stretch around
   * the contact is left as it was.
   */
  smoothOutline?: boolean;
  /**
   * Keep fixed the vertices where polygons only touch, like two pixels
   * joined by a corner or a hole touching the edge of its polygon
   * (default: false). Fixed, each part is rounded hanging from that point;
   * free, the borders run past it and the parts come apart a little.
   * Vertices where different polygons meet along borders are always fixed,
   * except in a checkerboard of two zones (four parts around a vertex, each
   * zone's two in diagonal): with this off, when smoothing, the pair with
   * more area stays joined through the corner and the other comes apart.
   */
  pinCorners?: boolean;
  /**
   * In square meters. Before reshaping, merge every polygon smaller than
   * this into the neighbor it shares the longest border with, smallest
   * first (the sieve of a classified raster). Single pixels and small specks
   * pin the borders at every corner where three or four zones meet; without
   * them the borders come out rounder. Polygons that touch no other stay.
   * The merged area counts in swappedAreaM2. Default: 0 (off).
   */
  minArea?: number;
}

/** Resolves when the WebAssembly engine is loaded. */
export const ready: Promise<void>;

/**
 * Smooth (or simplify) the borders shared between polygons, so neighbors
 * keep fitting together. WGS84 (EPSG:4326) only. Returns a copy with the
 * same shape as the input; properties are kept.
 */
export function smooth<T extends Input>(input: T, options: Options): T;

/**
 * Like `smooth`, plus the area (m²) that moved from a polygon to a neighbor
 * (and, with `smoothOutline`, the area gained or lost at the outline).
 */
export function smoothWithStats<T extends Input>(input: T, options: Options): { data: T; swappedAreaM2: number };
