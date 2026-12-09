// Swift port of Delaunator 5.0.1 (https://github.com/mapbox/delaunator).
//
// ISC License
//
// Copyright (c) 2021, Mapbox
//
// Permission to use, copy, modify, and/or distribute this software for any purpose
// with or without fee is hereby granted, provided that the above copyright notice
// and this permission notice appear in all copies.
//
// THE SOFTWARE IS PROVIDED "AS IS" AND ISC DISCLAIMS ALL WARRANTIES WITH REGARD TO
// THIS SOFTWARE INCLUDING ALL IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS.
// IN NO EVENT SHALL ISC BE LIABLE FOR ANY SPECIAL, DIRECT, INDIRECT, OR
// CONSEQUENTIAL DAMAGES OR ANY DAMAGES WHATSOEVER RESULTING FROM LOSS OF USE, DATA
// OR PROFITS, WHETHER IN AN ACTION OF CONTRACT, NEGLIGENCE OR OTHER TORTIOUS ACTION,
// ARISING OUT OF OR IN CONNECTION WITH THE USE OR PERFORMANCE OF THIS SOFTWARE.
//
// The port is line-for-line so that `triangles`, `halfedges` and `hull` are identical,
// index for index, to what the JavaScript library produces for the same input.

/// Delaunay triangulation of a set of 2D points (port of Delaunator 5.0.1).
public final class Delaunator {
    private static let EPSILON = 2.220446049250313e-16 // Math.pow(2, -52)
    private static let edgeStackSize = 512

    /// Flat input coordinates `[x0, y0, x1, y1, ...]`.
    public let coords: [Double]
    /// Triangle vertex indices; each consecutive triple is one triangle, counter-clockwise
    /// in robust-predicates' orientation convention (the same order as JS).
    public private(set) var triangles: [Int] = []
    /// Half-edge adjacency (`-1` for hull edges).
    public private(set) var halfedges: [Int] = []
    /// Indices of the convex hull points.
    public private(set) var hull: [Int] = []

    /// Equals `triangles.count` (JS `trianglesLen`).
    public var trianglesLen: Int { triangles.count }

    private var _triangles: [Int]
    private var _halfedges: [Int]
    private let hashSize: Int
    private var hullPrev: [Int]
    private var hullNext: [Int]
    private var hullTri: [Int]
    private var hullHash: [Int]
    private var ids: [Int]
    private var dists: [Double]
    private var edgeStack = [Int](repeating: 0, count: Delaunator.edgeStackSize)
    private var cx = 0.0
    private var cy = 0.0
    private var hullStart = 0
    private var trianglesLenInternal = 0

    /// Builds a triangulation from points given as `[x, y]` pairs.
    public convenience init(points: [Point2D]) {
        var c = [Double]()
        c.reserveCapacity(points.count * 2)
        for p in points { c.append(p.x); c.append(p.y) }
        self.init(coords: c)
    }

    public init(coords: [Double]) {
        self.coords = coords
        let n = coords.count >> 1
        let maxTriangles = Swift.max(2 * n - 5, 0)
        _triangles = [Int](repeating: 0, count: maxTriangles * 3)
        _halfedges = [Int](repeating: 0, count: maxTriangles * 3)
        hashSize = Int((Double(n).squareRoot()).rounded(.up))
        hullPrev = [Int](repeating: 0, count: n)
        hullNext = [Int](repeating: 0, count: n)
        hullTri = [Int](repeating: 0, count: n)
        hullHash = [Int](repeating: 0, count: hashSize)
        ids = [Int](repeating: 0, count: n)
        dists = [Double](repeating: 0, count: n)
        update()
    }

    private func update() {
        let n = coords.count >> 1

        var minX = Double.infinity
        var minY = Double.infinity
        var maxX = -Double.infinity
        var maxY = -Double.infinity
        for i in 0..<n {
            let x = coords[2 * i]
            let y = coords[2 * i + 1]
            if x < minX { minX = x }
            if y < minY { minY = y }
            if x > maxX { maxX = x }
            if y > maxY { maxY = y }
            ids[i] = i
        }
        let cxx = (minX + maxX) / 2
        let cyy = (minY + maxY) / 2

        var i0: Int? = nil
        var i1: Int? = nil
        var i2: Int? = nil

        // pick a seed point close to the center
        do {
            var minDist = Double.infinity
            for i in 0..<n {
                let d = Delaunator.dist(cxx, cyy, coords[2 * i], coords[2 * i + 1])
                if d < minDist { i0 = i; minDist = d }
            }
        }

        var minRadius = Double.infinity
        if let s0 = i0 {
            let i0x = coords[2 * s0], i0y = coords[2 * s0 + 1]
            // find the point closest to the seed
            var minDist = Double.infinity
            for i in 0..<n where i != s0 {
                let d = Delaunator.dist(i0x, i0y, coords[2 * i], coords[2 * i + 1])
                if d < minDist && d > 0 { i1 = i; minDist = d }
            }
            if let s1 = i1 {
                let i1x = coords[2 * s1], i1y = coords[2 * s1 + 1]
                // find the third point which forms the smallest circumcircle with the first two
                for i in 0..<n where i != s0 && i != s1 {
                    let r = Delaunator.circumradius(i0x, i0y, i1x, i1y, coords[2 * i], coords[2 * i + 1])
                    if r < minRadius { i2 = i; minRadius = r }
                }
            }
        }

        guard minRadius != .infinity, let s0 = i0, var s1 = i1, var s2 = i2 else {
            // order collinear points by dx (or dy if all x are identical)
            // and return the list as a hull
            for i in 0..<n {
                let dx = coords[2 * i] - coords[0]
                // JS `a || b`: falls through to dy when dx is 0 or NaN
                dists[i] = (dx != 0 && !dx.isNaN) ? dx : (coords[2 * i + 1] - coords[1])
            }
            if n > 0 { Delaunator.quicksort(&ids, dists, 0, n - 1) }
            var h = [Int]()
            var d0 = -Double.infinity
            for i in 0..<n {
                let id = ids[i]
                let d = dists[id]
                if d > d0 { h.append(id); d0 = d }
            }
            hull = h
            triangles = []
            halfedges = []
            return
        }

        let i0x = coords[2 * s0], i0y = coords[2 * s0 + 1]
        var i1x = coords[2 * s1], i1y = coords[2 * s1 + 1]
        var i2x = coords[2 * s2], i2y = coords[2 * s2 + 1]

        // swap the order of the seed points for counter-clockwise orientation
        if RobustPredicates.orient2d(i0x, i0y, i1x, i1y, i2x, i2y) < 0 {
            let i = s1, x = i1x, y = i1y
            s1 = s2; i1x = i2x; i1y = i2y
            s2 = i; i2x = x; i2y = y
        }

        let center = Delaunator.circumcenter(i0x, i0y, i1x, i1y, i2x, i2y)
        cx = center.x
        cy = center.y

        for i in 0..<n {
            dists[i] = Delaunator.dist(coords[2 * i], coords[2 * i + 1], center.x, center.y)
        }

        // sort the points by distance from the seed triangle circumcenter
        Delaunator.quicksort(&ids, dists, 0, n - 1)

        // set up the seed triangle as the starting hull
        hullStart = s0
        var hullSize = 3

        hullNext[s0] = s1; hullPrev[s2] = s1
        hullNext[s1] = s2; hullPrev[s0] = s2
        hullNext[s2] = s0; hullPrev[s1] = s0

        hullTri[s0] = 0
        hullTri[s1] = 1
        hullTri[s2] = 2

        for k in 0..<hashSize { hullHash[k] = -1 }
        setHash(hashKey(i0x, i0y), s0)
        setHash(hashKey(i1x, i1y), s1)
        setHash(hashKey(i2x, i2y), s2)

        trianglesLenInternal = 0
        _ = addTriangle(s0, s1, s2, -1, -1, -1)

        var xp = 0.0, yp = 0.0
        for k in 0..<ids.count {
            let i = ids[k]
            let x = coords[2 * i]
            let y = coords[2 * i + 1]

            // skip near-duplicate points
            if k > 0 && Swift.abs(x - xp) <= Delaunator.EPSILON && Swift.abs(y - yp) <= Delaunator.EPSILON { continue }
            xp = x
            yp = y

            // skip seed triangle points
            if i == s0 || i == s1 || i == s2 { continue }

            // find a visible edge on the convex hull using edge hash
            var start = 0
            if let key = hashKey(x, y) {
                for j in 0..<hashSize {
                    start = hullHash[(key + j) % hashSize]
                    if start != -1 && start != hullNext[start] { break }
                }
            } else {
                // JS: a NaN hash key reads `undefined` from the typed array for every probe and the
                // subsequent hull walk degenerates. This only happens for a point lying exactly on the
                // seed circumcenter; treat it like the "likely a near-duplicate point" case below.
                continue
            }
            // Every hash slot empty or stale: JS would index with -1 and read `undefined`
            // (garbage triangulation). It cannot happen for a valid advancing hull.
            if start == -1 { continue }

            start = hullPrev[start]
            var e = start
            var q = 0
            var skip = false
            while true {
                q = hullNext[e]
                if !(RobustPredicates.orient2d(x, y, coords[2 * e], coords[2 * e + 1], coords[2 * q], coords[2 * q + 1]) >= 0) { break }
                e = q
                if e == start {
                    skip = true
                    break
                }
            }
            if skip { continue } // likely a near-duplicate point; skip it

            // add the first triangle from the point
            var t = addTriangle(e, i, hullNext[e], -1, -1, hullTri[e])

            // recursively flip triangles from the point until they satisfy the Delaunay condition
            hullTri[i] = legalize(t + 2)
            hullTri[e] = t // keep track of boundary triangles on the hull
            hullSize += 1

            // walk forward through the hull, adding more triangles and flipping recursively
            var nn = hullNext[e]
            while true {
                q = hullNext[nn]
                if !(RobustPredicates.orient2d(x, y, coords[2 * nn], coords[2 * nn + 1], coords[2 * q], coords[2 * q + 1]) < 0) { break }
                t = addTriangle(nn, i, q, hullTri[i], -1, hullTri[nn])
                hullTri[i] = legalize(t + 2)
                hullNext[nn] = nn // mark as removed
                hullSize -= 1
                nn = q
            }

            // walk backward from the other side, adding more triangles and flipping
            if e == start {
                while true {
                    q = hullPrev[e]
                    if !(RobustPredicates.orient2d(x, y, coords[2 * q], coords[2 * q + 1], coords[2 * e], coords[2 * e + 1]) < 0) { break }
                    t = addTriangle(q, i, e, -1, hullTri[e], hullTri[q])
                    _ = legalize(t + 2)
                    hullTri[q] = t
                    hullNext[e] = e // mark as removed
                    hullSize -= 1
                    e = q
                }
            }

            // update the hull indices
            hullStart = e
            hullPrev[i] = e
            hullNext[e] = i
            hullPrev[nn] = i
            hullNext[i] = nn

            // save the two new edges in the hash table
            setHash(hashKey(x, y), i)
            setHash(hashKey(coords[2 * e], coords[2 * e + 1]), e)
        }

        var h = [Int](repeating: 0, count: hullSize)
        var e = hullStart
        for i in 0..<hullSize {
            h[i] = e
            e = hullNext[e]
        }
        hull = h

        // trim typed triangle mesh arrays
        triangles = Array(_triangles[0..<trianglesLenInternal])
        halfedges = Array(_halfedges[0..<trianglesLenInternal])
    }

    /// `Math.floor(pseudoAngle(...) * hashSize) % hashSize`; `nil` where JS would produce NaN.
    private func hashKey(_ x: Double, _ y: Double) -> Int? {
        let v = (Delaunator.pseudoAngle(x - cx, y - cy) * Double(hashSize)).rounded(.down)
        if v.isNaN || v.isInfinite { return nil }
        return Int(v) % hashSize
    }

    /// Assigning to a NaN index of a JS typed array is a no-op.
    private func setHash(_ key: Int?, _ value: Int) {
        if let k = key { hullHash[k] = value }
    }

    private func legalize(_ aIn: Int) -> Int {
        var a = aIn
        var i = 0
        var ar = 0

        // recursion eliminated with a fixed-size stack
        while true {
            let b = _halfedges[a]

            let a0 = a - a % 3
            ar = a0 + (a + 2) % 3

            if b == -1 { // convex hull edge
                if i == 0 { break }
                i -= 1
                a = edgeStack[i]
                continue
            }

            let b0 = b - b % 3
            let al = a0 + (a + 1) % 3
            let bl = b0 + (b + 2) % 3

            let p0 = _triangles[ar]
            let pr = _triangles[a]
            let pl = _triangles[al]
            let p1 = _triangles[bl]

            let illegal = Delaunator.inCircle(
                coords[2 * p0], coords[2 * p0 + 1],
                coords[2 * pr], coords[2 * pr + 1],
                coords[2 * pl], coords[2 * pl + 1],
                coords[2 * p1], coords[2 * p1 + 1])

            if illegal {
                _triangles[a] = p1
                _triangles[b] = p0

                let hbl = _halfedges[bl]

                // edge swapped on the other side of the hull (rare); fix the halfedge reference
                if hbl == -1 {
                    var e = hullStart
                    repeat {
                        if hullTri[e] == bl {
                            hullTri[e] = a
                            break
                        }
                        e = hullPrev[e]
                    } while e != hullStart
                }
                link(a, hbl)
                link(b, _halfedges[ar])
                link(ar, bl)

                let br = b0 + (b + 1) % 3

                // don't worry about hitting the cap: it can only happen on extremely degenerate input
                if i < edgeStack.count {
                    edgeStack[i] = br
                    i += 1
                }
            } else {
                if i == 0 { break }
                i -= 1
                a = edgeStack[i]
            }
        }

        return ar
    }

    @inline(__always)
    private func link(_ a: Int, _ b: Int) {
        _halfedges[a] = b
        if b != -1 { _halfedges[b] = a }
    }

    // add a new triangle given vertex indices and adjacent half-edge ids
    private func addTriangle(_ i0: Int, _ i1: Int, _ i2: Int, _ a: Int, _ b: Int, _ c: Int) -> Int {
        let t = trianglesLenInternal

        _triangles[t] = i0
        _triangles[t + 1] = i1
        _triangles[t + 2] = i2

        link(t, a)
        link(t + 1, b)
        link(t + 2, c)

        trianglesLenInternal += 3

        return t
    }

    // monotonically increases with real angle, but doesn't need expensive trigonometry
    @inline(__always)
    private static func pseudoAngle(_ dx: Double, _ dy: Double) -> Double {
        let p = dx / (Swift.abs(dx) + Swift.abs(dy))
        return (dy > 0 ? 3 - p : 1 + p) / 4 // [0..1]
    }

    @inline(__always)
    private static func dist(_ ax: Double, _ ay: Double, _ bx: Double, _ by: Double) -> Double {
        let dx = ax - bx
        let dy = ay - by
        return dx * dx + dy * dy
    }

    private static func inCircle(_ ax: Double, _ ay: Double, _ bx: Double, _ by: Double,
                                 _ cx: Double, _ cy: Double, _ px: Double, _ py: Double) -> Bool {
        let dx = ax - px
        let dy = ay - py
        let ex = bx - px
        let ey = by - py
        let fx = cx - px
        let fy = cy - py

        let ap = dx * dx + dy * dy
        let bp = ex * ex + ey * ey
        let cp = fx * fx + fy * fy

        return dx * (ey * cp - bp * fy) -
            dy * (ex * cp - bp * fx) +
            ap * (ex * fy - ey * fx) < 0
    }

    private static func circumradius(_ ax: Double, _ ay: Double, _ bx: Double, _ by: Double,
                                     _ cx: Double, _ cy: Double) -> Double {
        let dx = bx - ax
        let dy = by - ay
        let ex = cx - ax
        let ey = cy - ay

        let bl = dx * dx + dy * dy
        let cl = ex * ex + ey * ey
        let d = 0.5 / (dx * ey - dy * ex)

        let x = (ey * bl - dy * cl) * d
        let y = (dx * cl - ex * bl) * d

        return x * x + y * y
    }

    private static func circumcenter(_ ax: Double, _ ay: Double, _ bx: Double, _ by: Double,
                                     _ cx: Double, _ cy: Double) -> (x: Double, y: Double) {
        let dx = bx - ax
        let dy = by - ay
        let ex = cx - ax
        let ey = cy - ay

        let bl = dx * dx + dy * dy
        let cl = ex * ex + ey * ey
        let d = 0.5 / (dx * ey - dy * ex)

        let x = ax + (ey * bl - dy * cl) * d
        let y = ay + (dx * cl - ex * bl) * d

        return (x, y)
    }

    private static func quicksort(_ ids: inout [Int], _ dists: [Double], _ left: Int, _ right: Int) {
        if right - left <= 20 {
            var i = left + 1
            while i <= right {
                let temp = ids[i]
                let tempDist = dists[temp]
                var j = i - 1
                while j >= left && dists[ids[j]] > tempDist {
                    ids[j + 1] = ids[j]
                    j -= 1
                }
                ids[j + 1] = temp
                i += 1
            }
        } else {
            let median = (left + right) >> 1
            var i = left + 1
            var j = right
            ids.swapAt(median, i)
            if dists[ids[left]] > dists[ids[right]] { ids.swapAt(left, right) }
            if dists[ids[i]] > dists[ids[right]] { ids.swapAt(i, right) }
            if dists[ids[left]] > dists[ids[i]] { ids.swapAt(left, i) }

            let temp = ids[i]
            let tempDist = dists[temp]
            while true {
                repeat { i += 1 } while dists[ids[i]] < tempDist
                repeat { j -= 1 } while dists[ids[j]] > tempDist
                if j < i { break }
                ids.swapAt(i, j)
            }
            ids[left + 1] = ids[j]
            ids[j] = temp

            if right - i + 1 >= j - left {
                quicksort(&ids, dists, i, right)
                quicksort(&ids, dists, left, j - 1)
            } else {
                quicksort(&ids, dists, left, j - 1)
                quicksort(&ids, dists, i, right)
            }
        }
    }
}
