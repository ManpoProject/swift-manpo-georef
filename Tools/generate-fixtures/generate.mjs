// Generates the golden fixtures that the Swift tests compare against, by running the
// reference JavaScript library `manpo-georeflib` (pinned in package.json, with its
// dependencies pinned to the versions in the JS repository's own lockfile).
//
// Usage (from this folder):   npm ci && npm run generate
// The JS library is installed from GitHub at a pinned commit (see package.json); it pins its
// own dependencies exactly since 0.2.0.
//
// Output: Tests/ManpoGeorefTests/Fixtures/georef.json (plus geodesic.json via gen-geodesic.mjs).
//
// Deterministic: a seeded PRNG is used everywhere (no Math.random), so re-running gives a
// byte-identical file. Numbers are written with JSON.stringify, which round-trips doubles
// exactly. Values JSON cannot represent are written as strings: "-0", "NaN", "Infinity",
// "-Infinity". The Swift tests decode them back.

import { writeFileSync, readFileSync, mkdirSync } from 'node:fs'
import { dirname, join } from 'node:path'
import { fileURLToPath } from 'node:url'
import { PointGeoreferencer, GeometryLib, ProjectionLib, Crs } from 'manpo-georeflib'
import Delaunator from 'delaunator'

const here = dirname(fileURLToPath(import.meta.url))
const outPath = join(here, '..', '..', 'Tests', 'ManpoGeorefTests', 'Fixtures', 'georef.json')

const versions = {}
for (const pkg of ['manpo-georeflib', 'delaunator', 'mathjs', 'geographiclib-geodesic', 'robust-predicates']) {
  versions[pkg] = JSON.parse(readFileSync(join(here, 'node_modules', pkg, 'package.json'), 'utf-8')).version
}
const expected = { 'manpo-georeflib': '0.2.0', delaunator: '5.0.1', mathjs: '15.2.0', 'geographiclib-geodesic': '2.1.1', 'robust-predicates': '3.0.2' }
for (const [k, v] of Object.entries(expected)) {
  if (versions[k] !== v) throw new Error(`expected ${k}@${v}, found ${versions[k]} — run npm ci`)
}

// ---------------------------------------------------------------- PRNG
function mulberry32 (seed) {
  let a = seed >>> 0
  return function () {
    a = (a + 0x6D2B79F5) >>> 0
    let t = a
    t = Math.imul(t ^ (t >>> 15), t | 1)
    t ^= t + Math.imul(t ^ (t >>> 7), t | 61)
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296
  }
}
let rand = mulberry32(20261209)
const uniform = (a, b) => a + (b - a) * rand()

// ---------------------------------------------------------------- encoding
function enc (v) {
  if (typeof v === 'number') {
    if (Object.is(v, -0)) return '-0'
    if (Number.isNaN(v)) return 'NaN'
    if (v === Infinity) return 'Infinity'
    if (v === -Infinity) return '-Infinity'
    return v
  }
  if (v === undefined) return null
  if (v === null || typeof v === 'boolean' || typeof v === 'string') return v
  if (ArrayBuffer.isView(v)) return Array.from(v, enc)
  if (Array.isArray(v)) return v.map(enc)
  if (v instanceof Set) return [...v].sort((a, b) => a - b).map(enc)
  if (typeof v.toArray === 'function') return enc(v.toArray()) // mathjs Matrix
  const o = {}
  for (const k of Object.keys(v)) o[k] = enc(v[k])
  return o
}

function errorInfo (e) {
  return { name: e?.name ?? 'Error', message: String(e?.message ?? e) }
}

function attempt (fn) {
  try {
    return { r: enc(fn()) }
  } catch (e) {
    return { error: errorInfo(e) }
  }
}

// ---------------------------------------------------------------- datasets
function loadSample () {
  const data = JSON.parse(readFileSync(join(here, 'data', 'test-data-sample.json'), 'utf-8'))
  const [map1, map2] = data.maps
  const byId = new Map(data.maps.map(m => [m.name, new Map(m.points.map(p => [p.id, p]))]))
  const toArr = (c, type) => type === 'latlng' ? [c.lng, c.lat] : [c.x, c.y]
  const p1 = [], p2 = []
  for (const corr of data.correspondences) {
    const r1 = corr.points.find(p => p.mapName === map1.name)
    const r2 = corr.points.find(p => p.mapName === map2.name)
    if (!r1 || !r2) continue
    const a = byId.get(map1.name)?.get(r1.id), b = byId.get(map2.name)?.get(r2.id)
    if (!a || !b) continue
    p1.push(toArr(a.coordinates, a.type))
    p2.push(toArr(b.coordinates, b.type))
  }
  return {
    name: 'sample',
    description: 'test-data-sample.json from the JS repository (akita-modern latlng → akita-1888-scan xy)',
    crs1: map1.coordinateSystem === 'xy' ? 'Simple' : 'Geographic',
    crs2: map2.coordinateSystem === 'xy' ? 'Simple' : 'Geographic',
    ctrlPts1: p1,
    ctrlPts2: p2
  }
}

/** Smooth non-linear warp from lon/lat to an image with y pointing down. */
function geoToImage (lon, lat, c, scale, wobble) {
  const x = (lon - c[0]) * scale
  const y = -(lat - c[1]) * scale
  return [
    1200 + x + wobble * Math.sin(y / 300) * 40 + 0.00002 * x * y,
    900 + y + wobble * Math.cos(x / 250) * 30 - 0.00001 * x * x
  ]
}

function geoDataset (name, description, center, n, spread, opts = {}) {
  const p1 = [], p2 = []
  for (let i = 0; i < n; i++) {
    const lon = center[0] + uniform(-spread, spread)
    const lat = center[1] + uniform(-spread * 0.8, spread * 0.8)
    p1.push([lon, lat])
    p2.push(geoToImage(lon, lat, center, 20000 / spread, opts.wobble ?? 1))
  }
  return { name, description, crs1: 'Geographic', crs2: 'Simple', ctrlPts1: p1, ctrlPts2: p2 }
}

function datasets () {
  const list = []
  list.push(loadSample())

  list.push(geoDataset('tokyo-image', 'Geographic → image (y down) with a smooth non-linear warp, 24 points around Tokyo',
    [139.76, 35.68], 24, 0.03))

  // Folded: swap the image coordinates of two neighbouring correspondences. This creates
  // triangles whose orientation disagrees with the majority (orientation outliers) and an
  // inverse image of the TIN that folds over itself.
  {
    const d = geoDataset('tokyo-folded', 'tokyo-image variant with two correspondences swapped in image space (folded TIN)',
      [139.70, 35.66], 20, 0.02, { wobble: 0.5 })
    // swap the pair of points closest to each other, which guarantees a local fold
    let best = [0, 1], bestD = Infinity
    for (let i = 0; i < d.ctrlPts1.length; i++) {
      for (let j = i + 1; j < d.ctrlPts1.length; j++) {
        const dd = Math.hypot(d.ctrlPts1[i][0] - d.ctrlPts1[j][0], d.ctrlPts1[i][1] - d.ctrlPts1[j][1])
        if (dd < bestD) { bestD = dd; best = [i, j] }
      }
    }
    const [i, j] = best
    const t = d.ctrlPts2[i]; d.ctrlPts2[i] = d.ctrlPts2[j]; d.ctrlPts2[j] = t
    list.push(d)
  }

  // Mirrored: a correspondence placed on the wrong side, the "entered the wrong way round" case.
  {
    const d = geoDataset('southern-mirrored', 'Southern hemisphere; one image point reflected across its neighbour (orientation outlier)',
      [151.21, -33.87], 16, 0.05)
    const k = 5
    d.ctrlPts2[k] = [2 * d.ctrlPts2[k + 1][0] - d.ctrlPts2[k][0], 2 * d.ctrlPts2[k + 1][1] - d.ctrlPts2[k][1]]
    list.push(d)
  }

  // Pixel ↔ pixel (Simple / Simple), e.g. an old map registered to a modern map image.
  {
    const p1 = [], p2 = []
    for (let i = 0; i < 30; i++) {
      const x = uniform(0, 4000), y = uniform(0, 3000)
      p1.push([x, y])
      p2.push([0.8 * x + 0.1 * y + 15 * Math.sin(y / 400) + 50, -0.05 * x + 0.9 * y + 10 * Math.cos(x / 500) + 80])
    }
    list.push({ name: 'pixel-pixel', description: 'Simple → Simple, 30 points, smooth warp', crs1: 'Simple', crs2: 'Simple', ctrlPts1: p1, ctrlPts2: p2 })
  }

  // Regular grid: many co-circular quadruples, so the Delaunay result depends on the exact
  // algorithm, and shared edges make triangle selection depend on tie-breaking.
  {
    const p1 = [], p2 = []
    for (let i = 0; i < 5; i++) {
      for (let j = 0; j < 5; j++) {
        const lon = 135.5 + i * 0.01, lat = 34.7 + j * 0.01
        p1.push([lon, lat])
        p2.push([100 + i * 250, 1100 - j * 250])
      }
    }
    list.push({ name: 'grid', description: '5×5 regular lon/lat grid mapped affinely to pixels (co-circular points, edge ties)', crs1: 'Geographic', crs2: 'Simple', ctrlPts1: p1, ctrlPts2: p2 })
  }

  list.push({
    name: 'three-points',
    description: 'Minimum TIN: one triangle; polynomial orders 2 and 3 must fail',
    crs1: 'Geographic', crs2: 'Simple',
    ctrlPts1: [[140.07, 39.67], [140.13, 39.71], [140.19, 39.68]],
    ctrlPts2: [[120, 860], [430, 610], [760, 800]]
  })

  list.push({
    name: 'four-points-geo-geo',
    description: 'Geographic → Geographic, four points (two triangles)',
    crs1: 'Geographic', crs2: 'Geographic',
    ctrlPts1: [[10.0, 50.0], [10.2, 50.05], [10.15, 50.2], [9.95, 50.15]],
    ctrlPts2: [[10.01, 50.003], [10.205, 50.052], [10.149, 50.197], [9.951, 50.148]]
  })

  list.push({
    name: 'duplicate-point',
    description: 'A control point repeated (Delaunator skips the duplicate)',
    crs1: 'Simple', crs2: 'Simple',
    ctrlPts1: [[0, 0], [100, 0], [100, 100], [0, 100], [50, 50], [50, 50]],
    ctrlPts2: [[10, 5], [110, 8], [105, 112], [3, 98], [55, 52], [56, 51]]
  })

  // UTM-scale metres spread over ~1000 km: the TPS rank check must not reject valid input.
  {
    const p1 = [], p2 = []
    for (let i = 0; i < 20; i++) {
      const x = 300000 + uniform(0, 1e6), y = 3.5e6 + uniform(0, 1e6)
      p1.push([x, y])
      p2.push([(x - 300000) / 500 + 3 * Math.sin(y / 2e5), (4.5e6 - y) / 500 + 2 * Math.cos(x / 3e5)])
    }
    list.push({ name: 'utm-metres', description: 'Simple → Simple, UTM-like metres over ~1000 km (scale-independence of the rank checks)', crs1: 'Simple', crs2: 'Simple', ctrlPts1: p1, ctrlPts2: p2 })
  }

  // Nearly collinear lon/lat (0.001° steps near lon 140): after rounding the points are ~1e-12 off
  // the line, so TPS is accepted as full rank but extremely ill-conditioned.
  {
    const p1 = [], p2 = []
    for (let i = 0; i < 8; i++) {
      p1.push([140 + i * 0.001, 35 + i * 0.001])
      p2.push([100 + i * 10, 500 - i * 10 + (i % 2)])
    }
    list.push({ name: 'near-collinear-lonlat', description: 'Points on a lon/lat line in 0.001° steps (collinear up to rounding)', crs1: 'Geographic', crs2: 'Simple', ctrlPts1: p1, ctrlPts2: p2 })
  }

  list.push({
    name: 'collinear',
    description: 'All control points collinear: no triangles; JS throws TypeError, TPS is singular',
    crs1: 'Simple', crs2: 'Simple',
    ctrlPts1: [[0, 0], [1, 1], [2, 2], [3, 3]],
    ctrlPts2: [[0, 0], [10, 10], [20, 20], [30, 30]]
  })
  return list
}

// ---------------------------------------------------------------- queries
function bbox (pts) {
  const xs = pts.map(p => p[0]), ys = pts.map(p => p[1])
  return [Math.min(...xs), Math.min(...ys), Math.max(...xs), Math.max(...ys)]
}

/** Query points in the space of `pts`, using the forward TIN triangles `tris` (index triples). */
function queryPoints (pts, tris, hull) {
  const q = []
  const tag = []
  const add = (p, t) => { q.push(p); tag.push(t) }
  for (const p of pts) add([p[0], p[1]], 'control')
  if (pts.length === 0) return { q, tag }
  const [x0, y0, x1, y1] = bbox(pts)
  const w = (x1 - x0) || 1, h = (y1 - y0) || 1
  const cx = (x0 + x1) / 2, cy = (y0 + y1) / 2
  const maxTri = 40
  for (let k = 0; k < Math.min(tris.length, maxTri); k++) {
    const [a, b, c] = tris[k]
    let u = rand(), v = rand()
    if (u + v > 1) { u = 1 - u; v = 1 - v }
    const A = pts[a], B = pts[b], C = pts[c]
    add([A[0] + u * (B[0] - A[0]) + v * (C[0] - A[0]), A[1] + u * (B[1] - A[1]) + v * (C[1] - A[1])], 'inside')
    add([(A[0] + B[0] + C[0]) / 3, (A[1] + B[1] + C[1]) / 3], 'centroid')
    add([(A[0] + B[0]) / 2, (A[1] + B[1]) / 2], 'edge-midpoint')
  }
  // near the hull: just outside and just inside each hull edge
  for (let i = 0; i < hull.length; i++) {
    const A = pts[hull[i]], B = pts[hull[(i + 1) % hull.length]]
    const mx = (A[0] + B[0]) / 2, my = (A[1] + B[1]) / 2
    const ex = B[0] - A[0], ey = B[1] - A[1]
    const len = Math.hypot(ex, ey) || 1
    // outward normal for a counter-clockwise hull (robust-predicates orientation: flip sign if needed)
    let nx = ey / len, ny = -ex / len
    if ((mx + nx - cx) * nx + (my + ny - cy) * ny < 0) { nx = -nx; ny = -ny }
    const s = Math.max(w, h)
    add([mx + nx * s * 1e-3, my + ny * s * 1e-3], 'near-hull-outside')
    add([mx - nx * s * 1e-3, my - ny * s * 1e-3], 'near-hull-inside')
    add([mx + nx * s * 0.2, my + ny * s * 0.2], 'outside')
  }
  // far outside
  for (let k = 0; k < 8; k++) {
    const ang = (k / 8) * 2 * Math.PI + 0.1
    const r = 3 + 2 * rand()
    add([cx + Math.cos(ang) * w * r, cy + Math.sin(ang) * h * r], 'far-outside')
  }
  // random points in an enlarged bounding box
  for (let k = 0; k < 30; k++) add([uniform(x0 - 0.25 * w, x1 + 0.25 * w), uniform(y0 - 0.25 * h, y1 + 0.25 * h)], 'random')
  return { q, tag }
}

// ---------------------------------------------------------------- per-dataset run
const crsOf = s => s === 'Geographic' ? Crs.Geographic : Crs.Simple

function runDataset (d) {
  const g = new PointGeoreferencer(d.ctrlPts1, d.ctrlPts2, crsOf(d.crs1), crsOf(d.crs2))
  const out = { name: d.name, description: d.description, crs1: d.crs1, crs2: d.crs2, ctrlPts1: enc(d.ctrlPts1), ctrlPts2: enc(d.ctrlPts2) }

  // --- structure
  const s = {}
  try {
    g._computeForwardTIN()
    s.triangles = enc(g.georefTIN1Triangles)
    s.halfedges = enc(g.georefTIN1.halfedges)
    s.hull = enc(g.georefTIN1.hull)
    s.flipped = enc(g.georefTIN1FlippedIndices)
    s.outliers = enc(g.georefTIN1OrientationOutliers)
    s.forwardAffine = enc(g.tin1AffineParams)
  } catch (e) {
    s.tinError = errorInfo(e)
  }
  try {
    g._computeInverseTIN()
    s.inverseAffine = enc(g.tin2AffineParams)
  } catch (e) {
    s.inverseTinError = errorInfo(e)
  }
  if (d.ctrlPts1.length <= 30) {
    const t = attempt(() => { g._computeForwardTriangles(); g._computeInverseTriangles(); return [g.georefTriangles1, g.georefTriangles2] })
    if (t.error) s.containsError = t.error
    else { s.containsTriangles1 = t.r[0]; s.containsTriangles2 = t.r[1] }
  }
  for (const dir of ['forward', 'inverse']) {
    const tps = attempt(() => dir === 'forward' ? (g.georefTPS(d.ctrlPts1[0] ?? [0, 0]), g.params.forward.tps) : (g.georefInverseTPS(d.ctrlPts2[0] ?? [0, 0]), g.params.inverse.tps))
    s[`${dir}TPS`] = tps
    for (const order of [1, 2, 3]) {
      s[`${dir}Poly${order}`] = attempt(() => {
        if (dir === 'forward') { g.georefPolynomial(d.ctrlPts1[0] ?? [0, 0], order); return g.params.forward.poly[order] }
        g.georefInversePolynomial(d.ctrlPts2[0] ?? [0, 0], order); return g.params.inverse.poly[order]
      })
    }
  }
  out.structure = s

  // --- queries (a fresh instance per method keeps lazy state from leaking between methods)
  const tris = s.triangles ?? []
  const hull = s.hull ?? []
  const fq = queryPoints(d.ctrlPts1, tris, hull)
  const iq = queryPoints(d.ctrlPts2, tris, hull)
  out.forwardQueries = enc(fq.q)
  out.forwardTags = fq.tag
  out.inverseQueries = enc(iq.q)
  out.inverseTags = iq.tag

  const fresh = () => new PointGeoreferencer(d.ctrlPts1, d.ctrlPts2, crsOf(d.crs1), crsOf(d.crs2))
  const withExtra = (fn) => (gg, p) => { const e = {}; const r = fn(gg, p, e); return { r, e } }
  const methods = {
    georefAffineWithTIN: ['f', withExtra((gg, p, e) => gg.georefAffineWithTIN(p, e))],
    georefInverseAffineWithTIN: ['i', withExtra((gg, p, e) => gg.georefInverseAffineWithTIN(p, e))],
    georefAffineWithTINFallbackTPS: ['f', withExtra((gg, p, e) => gg.georefAffineWithTINFallbackTPS(p, e))],
    georefInverseAffineWithTINFallbackTPS: ['i', withExtra((gg, p, e) => gg.georefInverseAffineWithTINFallbackTPS(p, e))],
    georefTPS: ['f', (gg, p) => ({ r: gg.georefTPS(p) })],
    georefInverseTPS: ['i', (gg, p) => ({ r: gg.georefInverseTPS(p) })],
    georefPolynomial1: ['f', (gg, p) => ({ r: gg.georefPolynomial(p, 1) })],
    georefPolynomial2: ['f', (gg, p) => ({ r: gg.georefPolynomial(p, 2) })],
    georefPolynomial3: ['f', (gg, p) => ({ r: gg.georefPolynomial(p, 3) })],
    georefInversePolynomial1: ['i', (gg, p) => ({ r: gg.georefInversePolynomial(p, 1) })],
    georefInversePolynomial2: ['i', (gg, p) => ({ r: gg.georefInversePolynomial(p, 2) })],
    georefInversePolynomial3: ['i', (gg, p) => ({ r: gg.georefInversePolynomial(p, 3) })]
  }
  if (d.ctrlPts1.length <= 30) {
    methods.georefAffineWithTriangleContains = ['f', withExtra((gg, p, e) => gg.georefAffineWithTriangleContains(p, e))]
    methods.georefInverseAffineWithTriangleContains = ['i', withExtra((gg, p, e) => gg.georefInverseAffineWithTriangleContains(p, e))]
  }
  out.results = {}
  for (const [name, [dir, fn]] of Object.entries(methods)) {
    const gg = fresh()
    const qs = dir === 'f' ? fq.q : iq.q
    out.results[name] = qs.map(p => {
      try {
        const { r, e } = fn(gg, p)
        const row = { r: enc(r) }
        if (e !== undefined) row.e = enc(e)
        return row
      } catch (err) {
        return { error: errorInfo(err) }
      }
    })
  }

  // Round trips through the TIN pair at the control points (exactness + shared topology).
  out.roundTrip = attempt(() => {
    const gg = fresh()
    return d.ctrlPts1.map(p => gg.georefInverseAffineWithTIN(gg.georefAffineWithTIN(p)))
  })
  return out
}

// ---------------------------------------------------------------- delaunator
function delaunatorCases () {
  const cases = []
  const add = (name, coords) => {
    const dl = new Delaunator(Float64Array.from(coords))
    cases.push({ name, coords: enc(coords), triangles: enc(dl.triangles), halfedges: enc(dl.halfedges), hull: enc(dl.hull) })
  }
  const randPts = (n, sx, sy, ox = 0, oy = 0) => { const c = []; for (let i = 0; i < n; i++) c.push(ox + uniform(0, sx), oy + uniform(0, sy)); return c }
  add('uniform-100', randPts(100, 1000, 1000))
  add('uniform-2000', randPts(2000, 1, 1))
  add('lonlat-tiny-spacing', randPts(200, 1e-5, 1e-5, 139.7671, 35.6812))
  { const c = []; for (let i = 0; i < 12; i++) for (let j = 0; j < 12; j++) c.push(i, j); add('grid-12x12', c) }
  { const c = []; for (let i = 0; i < 64; i++) { const a = i / 64 * 2 * Math.PI; c.push(Math.cos(a), Math.sin(a)) } c.push(0, 0); add('circle-64-plus-center', c) }
  { const c = randPts(50, 100, 100); for (let i = 0; i < 20; i++) c.push(c[2 * i], c[2 * i + 1]); add('with-duplicates', c) }
  add('collinear', [0, 0, 1, 1, 2, 2, 3, 3, -1, -1])
  add('vertical-collinear', [5, 0, 5, 3, 5, 1, 5, 2])
  add('two-points', [0, 0, 1, 0])
  add('one-point', [3, 4])
  add('empty', [])
  add('all-same', [1, 1, 1, 1, 1, 1])
  { const c = []; for (let i = 0; i < 300; i++) { const a = uniform(0, 2 * Math.PI); const r = Math.pow(rand(), 3) * 100; c.push(r * Math.cos(a), r * Math.sin(a)) } add('clustered', c) }
  return cases
}

// ---------------------------------------------------------------- projection
function projectionCases () {
  const cases = []
  const pts = [[139.6917, 35.6895], [151.2093, -33.8688], [-0.1278, 51.5074], [-74.006, 40.7128], [3.0, 0.0], [-177.5, -60.2], [179.99, 84.0], [12.34, -79.9], [140.0, 39.7]]
  for (let i = 0; i < 120; i++) pts.push([uniform(-180, 180), uniform(-80, 84)])
  for (const [lon, lat] of pts) {
    const u = ProjectionLib.wgs84ToUTM(lon, lat)
    const back = ProjectionLib.utmToWGS84(u.x, u.y, u.zone, u.isNorthernHemisphere)
    const forcedZone = ((u.zone + 1) % 60) + 1 // a neighbouring-ish zone
    const uf = ProjectionLib.wgs84ToUTM(lon, lat, forcedZone)
    cases.push({ lon, lat, utm: enc(u), back: enc(back), forcedZone, utmForced: enc(uf), zone: ProjectionLib.getUTMZone(lon) })
  }
  return { constants: enc({ a: ProjectionLib.a, f: ProjectionLib.f, b: ProjectionLib.b, e: ProjectionLib.e, e0: ProjectionLib.e0, k0: ProjectionLib.k0 }), cases }
}

// ---------------------------------------------------------------- geometry helpers
function geometryCases () {
  const G = GeometryLib
  const out = {}
  const randGeo = () => [139.7 + uniform(-0.05, 0.05), 35.68 + uniform(-0.05, 0.05)]
  const randXY = () => [uniform(-100, 100), uniform(-100, 100)]

  out.similar = []
  for (let i = 0; i < 40; i++) {
    const p = randXY(), s1 = [randXY(), randXY()], s2 = [randXY(), randXY()]
    out.similar.push({ p, seg1: s1, seg2: s2, ...attempt(() => G.getSimilarPoint(p, s1, s2)) })
  }
  out.similar.push({ p: [1, 1], seg1: [[0, 0], [0, 0]], seg2: [[1, 1], [2, 2]], ...attempt(() => G.getSimilarPoint([1, 1], [[0, 0], [0, 0]], [[1, 1], [2, 2]])) })
  out.similar.push({ p: [0, 0], seg1: [[0, 0], [1, 0]], seg2: [[1, 1], [2, 2]], ...attempt(() => G.getSimilarPoint([0, 0], [[0, 0], [1, 0]], [[1, 1], [2, 2]])) })

  out.segment = []
  for (let i = 0; i < 40; i++) {
    const p = randXY(), a = randXY(), b = i % 10 === 0 ? a : randXY()
    out.segment.push({ p, a, b, nearest: enc(G.nearestPointOnSegment(p, a, b)), simple: enc(G.simpleDistancePointToSegment(p, a, b)) })
  }
  out.geoSegment = []
  for (let i = 0; i < 60; i++) {
    const p = randGeo(), a = randGeo(), b = randGeo()
    out.geoSegment.push({ p, a, b, r: enc(G.geoDistancePointToSegmentArc(p, a, b)) })
  }

  out.linestring = []
  for (let i = 0; i < 30; i++) {
    const geo = i % 2 === 0
    const mk = geo ? randGeo : randXY
    const l1 = Array.from({ length: 3 + (i % 4) }, mk)
    const l2 = Array.from({ length: 2 + (i % 5) }, randXY)
    const p = mk()
    const crs1 = geo ? Crs.Geographic : Crs.Simple
    const bf = geo ? (i % 3 === 0 ? 10 : 1e7) : (i % 3 === 0 ? 1 : 1e7)
    out.linestring.push({
      geo, p, l1, l2, bf,
      dist: attempt(() => G.distancePointToLinestring(p, l1, crs1)),
      ref: attempt(() => G.linearRefPointOnLinestring(p, l1, l2, crs1, Crs.Simple, bf)),
      props: [-0.1, 0, 0.13, 0.5, 0.77, 1, 1.2].map(t => enc(G.pointOfPropOnLinestring(t, l1, crs1)))
    })
  }

  out.nearest = []
  for (let i = 0; i < 20; i++) {
    const geo = i % 2 === 0
    const mk = geo ? randGeo : randXY
    const crs = geo ? Crs.Geographic : Crs.Simple
    const pts = Array.from({ length: 1 + (i % 7) }, mk)
    if (i === 3) pts.push(pts[0]) // a duplicate, ties
    const p = mk()
    out.nearest.push({
      geo, p, pts,
      one: enc(G.nearestPoint(p, pts, crs)),
      two: enc(G.nearestTwoPoints(p, pts, crs)),
      three: enc(G.nearestThreePoints(p, pts, crs)),
      farthest: enc(G.farthestTwoPoints(pts, crs))
    })
  }

  out.affineInverse = []
  for (let i = 0; i < 20; i++) {
    const t1 = [randXY(), randXY(), randXY()], t2 = [randXY(), randXY(), randXY()]
    const m = G.affineParamsOfTriangle(t1, t2)
    const p = randXY()
    out.affineInverse.push({ t1, t2, m: enc(m), p, fwd: enc(G.affineTransformPoint(p, m)), inv: enc(G.affineTransformInversePoint(p, m)) })
  }

  // The reference (linear-scan) triangle search, including the flipped-preference branch.
  out.triangleForPoint = []
  {
    const pts = Array.from({ length: 15 }, randXY)
    const tin = G.generateTIN(pts)
    const tris = G.trianglesInTIN(tin)
    const cents = G.centroidsOfTriangles(tris, pts)
    const flipped = new Set(tris.map((_, i) => i).filter(i => i % 3 === 0))
    for (let i = 0; i < 60; i++) {
      const p = i < 15 ? pts[i] : randXY()
      out.triangleForPoint.push({ p, plain: enc(G.georefTriangleForPoint(tris, pts, cents, p, Crs.Simple)), flipped: enc(G.georefTriangleForPoint(tris, pts, cents, p, Crs.Simple, flipped)), nearestTriangleIndex: enc(G.nearestTriangleIndex(p, tris, pts, Crs.Simple)) })
    }
    out.triangleForPointData = { pts: enc(pts), triangles: enc(tris), flipped: enc(flipped) }
  }
  out.nearestTriangleInTIN = []
  {
    const pts = Array.from({ length: 12 }, randXY)
    const tin = G.generateTIN(pts)
    for (let i = 0; i < 20; i++) {
      const p = randXY()
      out.nearestTriangleInTIN.push({ pts, p, ...attempt(() => G.nearestTriangleInTIN(p, tin, Crs.Simple)) })
    }
    // empty triangulation
    out.nearestTriangleInTIN.push({ pts: [[0, 0], [1, 1], [2, 2]], p: [0.5, 0], ...attempt(() => G.nearestTriangleInTIN([0.5, 0], G.generateTIN([[0, 0], [1, 1], [2, 2]]), Crs.Simple)) })
  }
  out.georefTriangleForPointEmpty = attempt(() => G.georefTriangleForPoint([], [[0, 0]], [], [0, 0], Crs.Simple))
  return out
}

// ---------------------------------------------------------------- main
const fixture = {
  generator: 'Tools/generate-fixtures/generate.mjs',
  versions,
  datasets: datasets().map(runDataset),
  delaunator: delaunatorCases(),
  projection: projectionCases(),
  geometry: geometryCases()
}
mkdirSync(dirname(outPath), { recursive: true })
writeFileSync(outPath, JSON.stringify(fixture) + '\n')
console.log(`wrote ${outPath}`)
for (const d of fixture.datasets) {
  const s = d.structure
  console.log(`  ${d.name.padEnd(22)} n=${String(d.ctrlPts1.length).padStart(2)} tris=${(s.triangles ?? []).length} flipped=${(s.flipped ?? []).length} outliers=${(s.outliers ?? []).length} fq=${d.forwardQueries.length} iq=${d.inverseQueries.length}${s.tinError ? ' tinError=' + s.tinError.message : ''}${s.inverseTinError ? ' inverseTinError=' + s.inverseTinError.message : ''}`)
}
