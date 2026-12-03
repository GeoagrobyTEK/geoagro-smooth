import { test } from "node:test";
import assert from "node:assert/strict";
import { readFileSync } from "node:fs";
import { ready, smooth, smoothWithStats } from "../lib/node.js";

// 2 m pixels near -36° latitude.
const DLAT = 2 / 111319.49;
const DLON = DLAT / Math.cos((36 * Math.PI) / 180);
const px = ([x, y]) => [-61 + x * DLON, -36 + y * DLAT];

/** Two zones split by a pixel staircase, with a vertex on every pixel corner. */
function twoZones() {
  const border = [[0, 10]];
  for (let k = 0; k < 10; k++) {
    const y = 10 + 2 * (k % 2);
    for (let i = 1; i <= 4; i++) border.push([4 * k + i, y]);
    const next = 10 + 2 * ((k + 1) % 2);
    if (k < 9) border.push([4 * (k + 1), (y + next) / 2], [4 * (k + 1), next]);
  }
  const end = border.at(-1);
  const south = [[0, 0], [40, 0], ...border.slice().reverse(), [0, 0]];
  const north = [...border, [end[0], 20], [0, 20], border[0]];
  const feature = (ring, clase) => ({
    type: "Feature",
    properties: { clase },
    geometry: { type: "Polygon", coordinates: [ring.map(px)] },
  });
  return { type: "FeatureCollection", features: [feature(south, 1), feature(north, 2)] };
}

const vertexCount = (g) =>
  g.type === "Polygon" ? g.coordinates.flat().length : g.coordinates.flat(2).length;

test("neighbors keep sharing the smoothed border", async () => {
  await ready;
  const fc = twoZones();
  const { data, swappedAreaM2 } = smoothWithStats(fc, { scale: 6 });
  assert.equal(data.type, "FeatureCollection");
  assert.deepEqual(data.features.map((f) => f.properties.clase), [1, 2]);
  const [s, n] = data.features.map((f) => f.geometry);
  assert.equal(s.type, "Polygon");
  assert.ok(vertexCount(s) < vertexCount(fc.features[0].geometry) / 2);
  // Every vertex of the south zone off its outline is also a vertex of the north zone.
  const key = ([x, y]) => `${x},${y}`;
  const north = new Set(n.coordinates[0].map(key));
  const inner = s.coordinates[0].filter(([x, y]) => y > -36 + 1e-7);
  assert.ok(inner.length > 3);
  for (const p of inner) assert.ok(north.has(key(p)), `missing ${p}`);
  assert.ok(swappedAreaM2 > 0);
  // The input is not modified.
  assert.deepEqual(fc, twoZones());
});

test("input shapes are kept", () => {
  const fc = twoZones();
  const geoms = fc.features.map((f) => f.geometry);
  const out = smooth([...geoms, null], { scale: 6, mode: "simplify" });
  assert.equal(out.length, 3);
  assert.equal(out[2], null);
  assert.equal(smooth(geoms[0], { scale: 6 }).type, "Polygon");
  const multi = { type: "MultiPolygon", coordinates: [geoms[1].coordinates] };
  assert.equal(smooth([geoms[0], multi], { scale: 6 })[1].type, "MultiPolygon");
  assert.equal(smooth(fc.features[0], { scale: 6 }).type, "Feature");
  assert.deepEqual(smooth(geoms, { scale: 0 }), geoms.map((g) => ({ ...g, coordinates: g.coordinates })));
});

test("bad input is rejected", () => {
  const square = { type: "Polygon", coordinates: [[[500000, 6000000], [500010, 6000000], [500010, 6000010], [500000, 6000000]]] };
  assert.throws(() => smooth([square], { scale: 5 }), /EPSG:4326/);
  assert.throws(() => smooth([twoZones().features[0].geometry], { scale: 5, mode: "blur" }), /mode/);
  assert.throws(() => smooth([], {}), /scale/);
  assert.throws(() => smooth([{ type: "Point", coordinates: [0, 0] }], { scale: 5 }), /Polygon/);
  const fc = { ...twoZones(), crs: { type: "name", properties: { name: "urn:ogc:def:crs:EPSG::32720" } } };
  assert.throws(() => smooth(fc, { scale: 5 }), /WGS84/);
});

test("real layer", { skip: !process.env.GEOAGRO_SMOOTH_GEOJSON }, () => {
  const fc = JSON.parse(readFileSync(process.env.GEOAGRO_SMOOTH_GEOJSON, "utf8"));
  const before = fc.features.reduce((a, f) => a + vertexCount(f.geometry), 0);
  for (const scale of [2, 5, 10]) {
    const t = performance.now();
    const { data, swappedAreaM2 } = smoothWithStats(fc, { scale });
    const after = data.features.reduce((a, f) => a + vertexCount(f.geometry), 0);
    console.log(`${scale} m: ${before} -> ${after} vertices, swapped ${(swappedAreaM2 / 1e4).toFixed(3)} ha, ${(performance.now() - t).toFixed(0)} ms`);
  }
});
