// Generates Tests/ManpoGeorefTests/Fixtures/geodesic.json from the pinned
// reference implementation geographiclib-geodesic 2.1.1 (MIT, Charles Karney).
//
// Usage (from this folder): node gen-geodesic.mjs
//
// Deterministic: uses a seeded PRNG (no Math.random). Numbers are written with
// JSON.stringify, which round-trips doubles exactly; -0 is written as the
// string "-0" (JSON cannot represent it) and decoded back by the Swift test.
//
// Layout:
//   inverse: [lat1, lon1, lat2, lon2,  lat1o, lon1o, lat2o, lon2o, s12, azi1, azi2, a12]
//   direct:  [lat1, lon1, azi1, s12,   lat1o, lon1o, azi1o, s12o, lat2, lon2, azi2, a12]
// where the first four are the inputs and the rest are the properties of the
// object returned by Geodesic.WGS84.Inverse / .Direct with the default outmask.

import { createRequire } from "node:module";
import { writeFileSync, mkdirSync } from "node:fs";
import { dirname, join } from "node:path";
import { fileURLToPath } from "node:url";

const require = createRequire(import.meta.url);
const geodesicPkg = require("geographiclib-geodesic");
const pkgJson = require("geographiclib-geodesic/package.json");
if (pkgJson.version !== "2.1.1") {
  throw new Error(`expected geographiclib-geodesic 2.1.1, found ${pkgJson.version}`);
}
const geod = geodesicPkg.Geodesic.WGS84;

const here = dirname(fileURLToPath(import.meta.url));
const outPath = join(here, "..", "..", "Tests", "ManpoGeorefTests", "Fixtures", "geodesic.json");

// ---- deterministic PRNG (mulberry32, two draws per 53-bit double) ----
function mulberry32(seed) {
  let a = seed >>> 0;
  return function () {
    a = (a + 0x6d2b79f5) >>> 0;
    let t = a;
    t = Math.imul(t ^ (t >>> 15), t | 1);
    t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
    return (t ^ (t >>> 14)) >>> 0;
  };
}
const next32 = mulberry32(0x9e3779b9);
function rand() { // [0, 1) with 53 random bits
  const hi = next32() >>> 5, lo = next32() >>> 6;
  return (hi * 67108864 + lo) / 9007199254740992;
}
const uniform = (lo, hi) => lo + (hi - lo) * rand();
const pick = (arr) => arr[Math.floor(rand() * arr.length)];
const roundTo = (x, d) => Number(x.toFixed(d));
// Mix of full-precision values and values with typical decimal precision.
function maybeRound(x) {
  const r = rand();
  if (r < 0.4) return x;
  if (r < 0.7) return roundTo(x, 6);
  if (r < 0.9) return roundTo(x, 8);
  return roundTo(x, 4);
}
function wrapLat(lat) { // reflect over the poles so |lat| <= 90
  if (lat > 90) return 180 - lat;
  if (lat < -90) return -180 - lat;
  return lat;
}

// Map-like centers (incl. southern hemisphere and near the poles).
const centers = [
  [35.68, 139.76], [35.0116, 135.7681], [43.0621, 141.3544], [26.2124, 127.6809],
  [51.5074, -0.1278], [40.7128, -74.006], [-33.8688, 151.2093], [-54.8019, -68.303],
  [-22.9068, -43.1729], [1.2903, 103.8519], [0.0123, 32.58], [-0.004, -78.5],
  [64.1466, -21.9426], [78.2232, 15.6267], [89.0, 10.0], [-89.3, -120.0],
  [89.95, 179.9], [-77.85, 166.67], [60.17, 24.94], [-45.87, 170.5],
];

const inverse = [];
const direct = [];

function addInverse(lat1, lon1, lat2, lon2) {
  const r = geod.Inverse(lat1, lon1, lat2, lon2);
  const keys = Object.keys(r).sort().join(",");
  if (keys !== "a12,azi1,azi2,lat1,lat2,lon1,lon2,s12") throw new Error("unexpected Inverse keys " + keys);
  inverse.push([lat1, lon1, lat2, lon2, r.lat1, r.lon1, r.lat2, r.lon2, r.s12, r.azi1, r.azi2, r.a12]);
}
function addDirect(lat1, lon1, azi1, s12) {
  const r = geod.Direct(lat1, lon1, azi1, s12);
  const keys = Object.keys(r).sort().join(",");
  if (keys !== "a12,azi1,azi2,lat1,lat2,lon1,lon2,s12") throw new Error("unexpected Direct keys " + keys);
  direct.push([lat1, lon1, azi1, s12, r.lat1, r.lon1, r.azi1, r.s12, r.lat2, r.lon2, r.azi2, r.a12]);
}

// ---------------- Inverse ----------------
// 1. Short, city-map distances (0.1 - 20 km, log-uniform) around the centers.
for (let i = 0; i < 1200; i++) {
  const [clat, clon] = pick(centers);
  const lat1 = wrapLat(clat + uniform(-0.3, 0.3));
  let lon1 = clon + uniform(-0.3, 0.3);
  const d = Math.exp(uniform(Math.log(100), Math.log(20000)));
  const th = uniform(0, 2 * Math.PI);
  const coslat = Math.max(Math.cos(lat1 * Math.PI / 180), 0.01);
  const lat2 = wrapLat(lat1 + d * Math.cos(th) / 111320);
  const lon2 = lon1 + d * Math.sin(th) / (111320 * coslat);
  addInverse(maybeRound(lat1), maybeRound(lon1), maybeRound(lat2), maybeRound(lon2));
}
// 2. Very short distances (mm - 100 m).
for (let i = 0; i < 150; i++) {
  const [clat, clon] = pick(centers);
  const lat1 = wrapLat(clat + uniform(-0.1, 0.1)), lon1 = clon + uniform(-0.1, 0.1);
  const d = Math.exp(uniform(Math.log(0.001), Math.log(100)));
  const th = uniform(0, 2 * Math.PI);
  const coslat = Math.max(Math.cos(lat1 * Math.PI / 180), 0.01);
  addInverse(lat1, lon1, wrapLat(lat1 + d * Math.cos(th) / 111320),
             lon1 + d * Math.sin(th) / (111320 * coslat));
}
// 3. Global random pairs.
for (let i = 0; i < 250; i++) {
  addInverse(maybeRound(uniform(-90, 90)), maybeRound(uniform(-180, 180)),
             maybeRound(uniform(-90, 90)), maybeRound(uniform(-180, 180)));
}
// 4. Near-antipodal (exercises InverseStart's astroid branch and Newton).
for (let i = 0; i < 120; i++) {
  const lat1 = uniform(-60, 60), lon1 = uniform(-180, 180);
  const dl = Math.pow(10, uniform(-6, 0)) * (rand() < 0.5 ? -1 : 1);
  const dp = Math.pow(10, uniform(-6, 0.5)) * (rand() < 0.5 ? -1 : 1);
  addInverse(lat1, lon1, -lat1 + dl, lon1 + 180 + dp);
}
// Exactly antipodal and classic hard cases from GeographicLib comments.
for (const [a, b, c, d] of [
  [0, 0, 0, 180], [10, 20, -10, -160], [45, 0, -45, 180], [30, 0, -30, 180],
  [88.202499451857, 0, -88.202499451857, 179.981022032992859592],
  [89.262080389218, 0, -89.262080389218, 179.992207982775375662],
  [89.333123580033, 0, -89.333123580032997687, 179.99295812360148422],
  [48.522876735459, 0, -48.52287673545898293, 179.599720456223079643],
  [20.001, 0, 20.001, 0], [90, 0, 90, 180], [0, 0, 0.5, 179.5], [0, 0, 0, 179.7],
  [0, 0, 0, 179.4], [-0.000001, 0, 0.000001, 179.6], [5e-200, 10, -3e-201, 20],
]) addInverse(a, b, c, d);
// 5. Meridional (same lon or lon + 180).
for (let i = 0; i < 60; i++) {
  const lon = maybeRound(uniform(-180, 180));
  const other = rand() < 0.5 ? lon : lon + 180;
  addInverse(maybeRound(uniform(-90, 90)), lon, maybeRound(uniform(-90, 90)), other);
}
// 6. Equatorial and near-equatorial.
for (let i = 0; i < 60; i++) {
  const lat1 = i % 3 === 0 ? 0 : uniform(-1e-9, 1e-9) * (i % 3 === 1 ? 1 : 1e-6);
  const lat2 = i % 2 === 0 ? 0 : uniform(-1e-9, 1e-9);
  addInverse(lat1, maybeRound(uniform(-180, 180)), lat2, maybeRound(uniform(-180, 180)));
}
// 7. Coincident points.
for (let i = 0; i < 40; i++) {
  const lat = i < 4 ? [0, 90, -90, 45][i] : maybeRound(uniform(-90, 90));
  const lon = maybeRound(uniform(-180, 180));
  addInverse(lat, lon, lat, i % 5 === 0 ? lon + 360 : lon);
}
// 8. Longitude wrap around +-180 and unnormalized longitudes.
for (let i = 0; i < 80; i++) {
  const lat1 = maybeRound(uniform(-80, 80));
  const lon1 = (rand() < 0.5 ? 180 : -180) - (rand() < 0.5 ? 1 : -1) * uniform(0, 0.05);
  const lat2 = lat1 + uniform(-0.05, 0.05);
  const lon2 = (rand() < 0.5 ? 180 : -180) + (rand() < 0.5 ? 1 : -1) * uniform(0, 0.05);
  const k = [0, 0, 360, -360, 720, 540][i % 6];
  addInverse(lat1, lon1 + k, lat2, lon2);
}
// 9. Poles and special angles (exercise sincosd's 30/45 exact branches).
for (let i = 0; i < 40; i++) {
  addInverse(pick([90, -90, 89.999999, -89.999999]), maybeRound(uniform(-180, 180)),
             maybeRound(uniform(-90, 90)), maybeRound(uniform(-180, 180)));
}
const special = [-90, -60, -45, -30, -15, 0, 15, 30, 45, 60, 90];
const specialLon = [-180, -135, -90, -45, -30, 0, 30, 45, 90, 135, 180, 270, -270];
for (let i = 0; i < 60; i++) {
  addInverse(pick(special), pick(specialLon), pick(special), pick(specialLon));
}

// ---------------- Direct ----------------
// 1. Short distances around the centers.
for (let i = 0; i < 600; i++) {
  const [clat, clon] = pick(centers);
  const lat1 = maybeRound(wrapLat(clat + uniform(-0.3, 0.3)));
  const lon1 = maybeRound(clon + uniform(-0.3, 0.3));
  const azi1 = maybeRound(rand() < 0.8 ? uniform(-180, 180) : uniform(0, 360));
  const s12 = maybeRound(Math.exp(uniform(Math.log(0.1), Math.log(20000))));
  addDirect(lat1, lon1, azi1, s12);
}
// 2. Global / long distances (up to ~ half circumference and beyond).
for (let i = 0; i < 200; i++) {
  addDirect(maybeRound(uniform(-90, 90)), maybeRound(uniform(-180, 180)),
            maybeRound(uniform(-180, 180)), maybeRound(uniform(0, 4e7)));
}
// 3. Zero and negative distances.
for (let i = 0; i < 50; i++) {
  addDirect(maybeRound(uniform(-90, 90)), maybeRound(uniform(-180, 180)),
            maybeRound(uniform(-180, 180)), i < 10 ? 0 : -maybeRound(uniform(0, 1e6)));
}
// 4. From the poles / near-poles.
for (let i = 0; i < 50; i++) {
  addDirect(pick([90, -90, 89.99999, -89.99999]), maybeRound(uniform(-180, 180)),
            maybeRound(uniform(-180, 180)), maybeRound(uniform(0, 2e7)));
}
// 5. Special azimuths / latitudes, meridional and equatorial lines.
const specialAzi = [-180, -135, -90, -45, -30, 0, 30, 45, 90, 135, 180, 360, 450, -540];
for (let i = 0; i < 60; i++) {
  addDirect(pick(special), pick(specialLon), pick(specialAzi),
            pick([1, 1000, 12345.678, 1e6, 1.0001965729e7, 2.0003931458e7, 3e7]));
}
for (let i = 0; i < 40; i++) {
  addDirect(0, maybeRound(uniform(-180, 180)), pick([90, -90, 89.9999, 0, 180]),
            maybeRound(uniform(0, 4e7)));
}
// 6. Longitude wrap (start near +-180, unnormalized lon1).
for (let i = 0; i < 50; i++) {
  const lon1 = pick([179.999, -179.999, 180, -180, 539.5, -900.25]);
  addDirect(maybeRound(uniform(-80, 80)), lon1, maybeRound(uniform(-180, 180)),
            maybeRound(uniform(10, 50000)));
}

// -0 cannot be represented in JSON; encode it as the string "-0".
const json = JSON.stringify(
  {
    source: "geographiclib-geodesic 2.1.1 (Geodesic.WGS84, default outmask)",
    inverseColumns: ["lat1", "lon1", "lat2", "lon2", "lat1o", "lon1o", "lat2o", "lon2o", "s12", "azi1", "azi2", "a12"],
    directColumns: ["lat1", "lon1", "azi1", "s12", "lat1o", "lon1o", "azi1o", "s12o", "lat2", "lon2", "azi2", "a12"],
    inverse,
    direct,
  },
  (k, v) => (typeof v === "number" && Object.is(v, -0) ? "-0" : v),
);
for (const row of inverse.concat(direct)) {
  for (const v of row) {
    if (typeof v !== "number" || !Number.isFinite(v)) throw new Error("non-finite value in row " + row);
  }
}
mkdirSync(dirname(outPath), { recursive: true });
writeFileSync(outPath, json + "\n");
console.log(`wrote ${inverse.length} inverse + ${direct.length} direct cases to ${outPath} (${json.length} bytes)`);
