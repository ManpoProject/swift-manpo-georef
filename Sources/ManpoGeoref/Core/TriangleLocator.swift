import Foundation

/// A uniform-grid spatial index over a fixed set of triangles that answers
/// `GeometryLib.georefTriangleForPoint` queries with *identical* results but without
/// computing a distance to every centroid for points that fall inside the mesh.
///
/// Equivalence argument. The JS routine returns, for a point `p`:
/// 1. if some triangle contains `p`: among the containing triangles, the one with the smallest
///    `(centroidDistance, index)`, restricted to non-flipped triangles when any non-flipped one
///    contains `p` (only the inverse direction passes a flipped set);
/// 2. otherwise the triangle with the smallest `(centroidDistance, index)` overall.
///
/// (1) only needs the triangles that contain `p`. Every triangle is registered in all grid
/// cells overlapped by its bounding box, enlarged by a margin far above floating-point
/// rounding of the containment test, so the cell of `p` lists every triangle that the
/// (boundary-inclusive) test can accept. Distances are computed with the same function as
/// JS, so ties resolve the same way. (2) falls back to a linear scan, exactly like JS.
final class TriangleLocator: @unchecked Sendable {
    let triangles: [Triangle]
    let vertices: [Point2D]
    let centroids: [Point2D]
    let crs: Crs
    let flipped: Set<Int>?

    private let minX: Double, minY: Double
    private let cellW: Double, cellH: Double
    private let nx: Int, ny: Int
    /// Triangle indices per cell, in ascending order.
    private var cells: [[Int32]]
    /// Triangles that could not be indexed (non-finite or zero-area); always tested.
    private var always: [Int]

    init(triangles: [Triangle], vertices: [Point2D], centroids: [Point2D], crs: Crs, flipped: Set<Int>?) {
        self.triangles = triangles
        self.vertices = vertices
        self.centroids = centroids
        self.crs = crs
        self.flipped = flipped

        var boxes = [(Double, Double, Double, Double)?]()
        boxes.reserveCapacity(triangles.count)
        var gMinX = Double.infinity, gMinY = Double.infinity, gMaxX = -Double.infinity, gMaxY = -Double.infinity
        var always = [Int]()
        for (i, t) in triangles.enumerated() {
            let a = vertices[t.a], b = vertices[t.b], c = vertices[t.c]
            let x0 = Swift.min(a.x, b.x, c.x), x1 = Swift.max(a.x, b.x, c.x)
            let y0 = Swift.min(a.y, b.y, c.y), y1 = Swift.max(a.y, b.y, c.y)
            // Same determinant expression as isPointInTriangle; a zero-area triangle can
            // "contain" points along its whole supporting line, so it is never indexed.
            let D = (b.y - c.y) * (a.x - c.x) + (c.x - b.x) * (a.y - c.y)
            guard x0.isFinite, x1.isFinite, y0.isFinite, y1.isFinite, D != 0, D.isFinite else {
                always.append(i)
                boxes.append(nil)
                continue
            }
            // Margin: generous relative to the magnitude of the coordinates and the triangle size.
            let mag = Swift.max(Swift.abs(x0), Swift.abs(x1), Swift.abs(y0), Swift.abs(y1), x1 - x0, y1 - y0)
            let m = mag * 1e-9 + 1e-300
            let box = (x0 - m, y0 - m, x1 + m, y1 + m)
            boxes.append(box)
            gMinX = Swift.min(gMinX, box.0); gMinY = Swift.min(gMinY, box.1)
            gMaxX = Swift.max(gMaxX, box.2); gMaxY = Swift.max(gMaxY, box.3)
        }
        self.always = always

        let indexed = triangles.count - always.count
        if indexed == 0 {
            minX = 0; minY = 0; cellW = 1; cellH = 1; nx = 1; ny = 1
            cells = [[]]
            return
        }
        let w = Swift.max(gMaxX - gMinX, 1e-300), h = Swift.max(gMaxY - gMinY, 1e-300)
        // About one cell per triangle, shaped like the extent.
        let target = Double(Swift.max(indexed, 1))
        var gx = Int((target * w / h).squareRoot().rounded(.up))
        var gy = Int((target * h / w).squareRoot().rounded(.up))
        gx = Swift.min(Swift.max(gx, 1), 1024)
        gy = Swift.min(Swift.max(gy, 1), 1024)
        minX = gMinX; minY = gMinY
        nx = gx; ny = gy
        cellW = w / Double(gx); cellH = h / Double(gy)
        cells = [[Int32]](repeating: [], count: gx * gy)
        for (i, box) in boxes.enumerated() {
            guard let b = box else { continue }
            let cx0 = clampX(b.0), cx1 = clampX(b.2)
            let cy0 = clampY(b.1), cy1 = clampY(b.3)
            for cy in cy0...cy1 {
                for cx in cx0...cx1 { cells[cy * nx + cx].append(Int32(i)) }
            }
        }
    }

    @inline(__always) private func clampX(_ x: Double) -> Int {
        let v = ((x - minX) / cellW).rounded(.down)
        if !(v >= 0) { return 0 }
        return v >= Double(nx - 1) ? nx - 1 : Int(v)
    }

    @inline(__always) private func clampY(_ y: Double) -> Int {
        let v = ((y - minY) / cellH).rounded(.down)
        if !(v >= 0) { return 0 }
        return v >= Double(ny - 1) ? ny - 1 : Int(v)
    }

    @inline(__always) private func contains(_ i: Int, _ p: Point2D) -> Bool {
        let t = triangles[i]
        return GeometryLib.isTriangleContainsPoint(vertices[t.a], vertices[t.b], vertices[t.c], p)
    }

    /// Candidate triangles whose (enlarged) bounding box may contain `p`.
    private func candidates(_ p: Point2D) -> [Int32] {
        let fx = (p.x - minX) / cellW, fy = (p.y - minY) / cellH
        // Outside the indexed extent (or NaN): no indexed triangle can contain p.
        guard fx >= 0, fy >= 0, fx < Double(nx) + 1, fy < Double(ny) + 1 else { return [] }
        let cx = Swift.min(Int(fx), nx - 1), cy = Swift.min(Int(fy), ny - 1)
        return cells[cy * nx + cx]
    }

    /// Indices of all triangles containing `p`, ascending.
    func containingTriangles(_ p: Point2D) -> [Int] {
        var res = [Int]()
        for i in candidates(p) where contains(Int(i), p) { res.append(Int(i)) }
        if !always.isEmpty {
            for i in always where contains(i, p) { res.append(i) }
            res.sort()
        }
        return res
    }

    /// Equivalent of JS `georefTriangleForPoint` for this triangle set.
    /// - Parameter needNearestWhenOutside: when `false` and no triangle contains `p`, the
    ///   (expensive) nearest-centroid scan is skipped and `index` is `-1`; callers that only
    ///   need `inside == false` (the TPS fallback) use this.
    func locate(_ p: Point2D, needNearestWhenOutside: Bool = true) -> (index: Int, inside: Bool)? {
        if triangles.isEmpty { return nil }
        let containing = containingTriangles(p)
        if !containing.isEmpty {
            var bestUnflipped: (i: Int, d: Double)? = nil
            var bestFlipped: (i: Int, d: Double)? = nil
            for i in containing {
                let d = GeometryLib.distance(p, centroids[i], crs: crs)
                if flipped?.contains(i) ?? false {
                    if bestFlipped == nil || d < bestFlipped!.d { bestFlipped = (i, d) }
                } else {
                    if bestUnflipped == nil || d < bestUnflipped!.d { bestUnflipped = (i, d) }
                }
            }
            // `containing` is ascending, and only a strictly smaller distance replaces the
            // current best, so ties resolve to the lowest index — as JS's stable sort does.
            if let u = bestUnflipped { return (u.i, true) }
            return (bestFlipped!.i, true)
        }
        guard needNearestWhenOutside else { return (-1, false) }
        var best = 0
        var bestD = GeometryLib.distance(p, centroids[0], crs: crs)
        var i = 1
        while i < centroids.count {
            let d = GeometryLib.distance(p, centroids[i], crs: crs)
            if d < bestD { bestD = d; best = i }
            i += 1
        }
        return (best, false)
    }
}
