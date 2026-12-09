// A literal port of the handful of mathjs 15.2.0 routines the JS library depends on
// (`multiply`, `dot`, `inv`, `lup`, `lusolve`), written so that every floating-point
// operation happens in the same order as in mathjs. mathjs is Apache-2.0 licensed;
// no code is copied verbatim, the algorithms are re-implemented from its source.
//
// Notable mathjs semantics reproduced here:
// * `larger(a, b)` and `equalScalar(a, 0)` are *tolerant* comparisons using the default
//   config (relTol 1e-12, absTol 1e-15). In particular a right-hand-side entry or a pivot
//   whose magnitude is ≤ 1e-15 is treated as exactly zero by `lsolve` / `usolve`.
// * `lup` never throws: a zero pivot produces Infinity/NaN entries, and the substitution
//   step then throws "Linear system cannot be solved since matrix is singular".
// * Substitution reads `b[i] || 0`, i.e. NaN (and -0) right-hand-side entries become +0.

enum MathJS {
    static let relTol = 1e-12
    static let absTol = 1e-15

    static let singularMessage = "Linear system cannot be solved since matrix is singular"
    static let inverseZeroDeterminantMessage = "Cannot calculate inverse, determinant is zero"

    struct Failure: Error { let message: String }

    /// mathjs `utils/number.nearlyEqual(a, b, relTol, absTol)`.
    @inline(__always)
    static func nearlyEqual(_ a: Double, _ b: Double) -> Bool {
        if a.isNaN || b.isNaN { return false }
        if !a.isFinite || !b.isFinite { return a == b }
        if a == b { return true }
        return Swift.abs(a - b) <= Swift.max(relTol * Swift.max(Swift.abs(a), Swift.abs(b)), absTol)
    }

    /// mathjs `larger(x, y)` for numbers.
    @inline(__always)
    static func larger(_ x: Double, _ y: Double) -> Bool { x > y && !nearlyEqual(x, y) }

    /// mathjs `equalScalar(x, 0)` for numbers.
    @inline(__always)
    static func isZero(_ x: Double) -> Bool { nearlyEqual(x, 0) }

    /// JS `v || 0` for a number.
    @inline(__always)
    static func orZero(_ v: Double) -> Double { (v == 0 || v.isNaN) ? 0 : v }

    // MARK: - multiply / dot

    /// Dense matrix × matrix (`_multiplyDenseMatrixDenseMatrix`).
    static func multiply(_ a: [[Double]], _ b: [[Double]]) -> [[Double]] {
        let arows = a.count
        let acolumns = a.first?.count ?? 0
        let bcolumns = b.first?.count ?? 0
        var c = [[Double]](repeating: [Double](repeating: 0, count: bcolumns), count: arows)
        for i in 0..<arows {
            let row = a[i]
            for j in 0..<bcolumns {
                var sum = row[0] * b[0][j]
                var x = 1
                while x < acolumns {
                    sum = sum + row[x] * b[x][j]
                    x += 1
                }
                c[i][j] = sum
            }
        }
        return c
    }

    /// Dense matrix × vector (`_multiplyDenseMatrixVector`).
    static func multiply(_ a: [[Double]], _ b: [Double]) -> [Double] {
        let acolumns = a.first?.count ?? 0
        var c = [Double](repeating: 0, count: a.count)
        for i in 0..<a.count {
            let row = a[i]
            var sum = row[0] * b[0]
            var j = 1
            while j < acolumns {
                sum = sum + row[j] * b[j]
                j += 1
            }
            c[i] = sum
        }
        return c
    }

    /// Vector · vector (`_denseDot`, real numbers).
    static func dot(_ a: [Double], _ b: [Double]) -> Double {
        var c = a[0] * b[0]
        var i = 1
        while i < a.count {
            c = c + a[i] * b[i]
            i += 1
        }
        return c
    }

    static func transpose(_ a: [[Double]]) -> [[Double]] {
        guard let cols = a.first?.count else { return [] }
        var t = [[Double]](repeating: [Double](repeating: 0, count: a.count), count: cols)
        for i in 0..<a.count {
            for j in 0..<cols { t[j][i] = a[i][j] }
        }
        return t
    }

    // MARK: - inv

    /// `inv` for an n×n matrix with n ≥ 3 (Gauss–Jordan with partial pivoting, mathjs `_inv`).
    static func inv(_ mat: [[Double]]) throws -> [[Double]] {
        let rows = mat.count
        let cols = rows
        precondition(rows >= 3 && mat.allSatisfy { $0.count == rows }, "MathJS.inv: only n×n, n ≥ 3 is ported")
        var A = mat
        var B = [[Double]](repeating: [Double](repeating: 0, count: rows), count: rows)
        for i in 0..<rows { B[i][i] = 1 }

        for c in 0..<cols {
            var ABig = Swift.abs(A[c][c])
            var rBig = c
            var r = c + 1
            while r < rows {
                if Swift.abs(A[r][c]) > ABig {
                    ABig = Swift.abs(A[r][c])
                    rBig = r
                }
                r += 1
            }
            if ABig == 0 {
                throw Failure(message: inverseZeroDeterminantMessage)
            }
            r = rBig
            if r != c {
                A.swapAt(c, r)
                B.swapAt(c, r)
            }

            // Note: rows above `c` are eliminated with the *unnormalised* pivot row; the pivot row
            // is normalised when the loop reaches r == c. This ordering is mathjs's and is kept.
            for r in 0..<rows {
                if r != c {
                    if A[r][c] != 0 {
                        let f = (-A[r][c]) / A[c][c]
                        var s = c
                        while s < cols {
                            A[r][s] = A[r][s] + f * A[c][s]
                            s += 1
                        }
                        s = 0
                        while s < cols {
                            B[r][s] = B[r][s] + f * B[c][s]
                            s += 1
                        }
                    }
                } else {
                    let f = A[c][c]
                    var s = c
                    while s < cols {
                        A[r][s] = A[r][s] / f
                        s += 1
                    }
                    s = 0
                    while s < cols {
                        B[r][s] = B[r][s] / f
                        s += 1
                    }
                }
            }
        }
        return B
    }

    // MARK: - lup / lusolve

    struct LUP {
        var L: [[Double]]
        var U: [[Double]]
        /// mathjs `p` (the inverse permutation vector `pv`).
        var p: [Int]
    }

    /// `lup` for a square dense matrix (`_denseLUP`).
    static func lup(_ m: [[Double]]) -> LUP {
        let rows = m.count
        let columns = m.first?.count ?? 0
        var data = m
        var p = Array(0..<rows)

        for j in 0..<columns {
            if j > 0 {
                for i in 0..<rows {
                    let mn = Swift.min(i, j)
                    var s = 0.0
                    for k in 0..<mn {
                        s = s + data[i][k] * data[k][j]
                    }
                    data[i][j] = data[i][j] - s
                }
            }
            var pi = j
            var pabsv = 0.0
            var vjj = 0.0
            var i = j
            while i < rows {
                let v = data[i][j]
                let absv = Swift.abs(v)
                if larger(absv, pabsv) {
                    pi = i
                    pabsv = absv
                    vjj = v
                }
                i += 1
            }
            if j != pi {
                p.swapAt(j, pi)
                data.swapAt(j, pi)
            }
            if j < rows {
                var i = j + 1
                while i < rows {
                    let vij = data[i][j]
                    if !isZero(vij) {
                        data[i][j] = data[i][j] / vjj
                    }
                    i += 1
                }
            }
        }

        let n = Swift.min(rows, columns)
        var L = [[Double]](repeating: [Double](repeating: 0, count: n), count: rows)
        var U = [[Double]](repeating: [Double](repeating: 0, count: columns), count: n)
        for j in 0..<columns {
            for i in 0..<rows {
                if i < j {
                    if i < columns && i < n { U[i][j] = data[i][j] }
                    continue
                }
                if i == j {
                    if i < columns && i < n { U[i][j] = data[i][j] }
                    if j < rows && j < n { L[i][j] = 1 }
                    continue
                }
                if j < rows && j < n { L[i][j] = data[i][j] }
            }
        }
        var pv = [Int](repeating: 0, count: p.count)
        for i in 0..<p.count { pv[p[i]] = i }
        return LUP(L: L, U: U, p: pv)
    }

    /// `lusolve(lupObject, b)` — permute, forward substitution with L, back substitution with U.
    static func lusolve(_ d: LUP, _ b: [Double]) throws -> [Double] {
        // csIpvec(p, b): x[p[k]] = b[k]
        var bp = [Double](repeating: 0, count: b.count)
        for k in 0..<b.count { bp[d.p[k]] = b[k] }
        let y = try forwardSubstitution(d.L, bp)
        return try backwardSubstitution(d.U, y)
    }

    /// `lsolve` (`_denseForwardSubstitution`).
    static func forwardSubstitution(_ m: [[Double]], _ b: [Double]) throws -> [Double] {
        var bdata = b
        let rows = m.count
        let columns = m.first?.count ?? 0
        var x = [Double](repeating: 0, count: columns)
        for j in 0..<columns {
            let bj = orZero(bdata[j])
            var xj: Double
            if !isZero(bj) {
                let vjj = m[j][j]
                if isZero(vjj) { throw Failure(message: singularMessage) }
                xj = bj / vjj
                var i = j + 1
                while i < rows {
                    bdata[i] = orZero(bdata[i]) - xj * m[i][j]
                    i += 1
                }
            } else {
                xj = 0
            }
            x[j] = xj
        }
        return x
    }

    /// `usolve` (`_denseBackwardSubstitution`).
    static func backwardSubstitution(_ m: [[Double]], _ b: [Double]) throws -> [Double] {
        var bdata = b
        let columns = m.first?.count ?? 0
        var x = [Double](repeating: 0, count: columns)
        var j = columns - 1
        while j >= 0 {
            let bj = orZero(bdata[j])
            var xj: Double
            if !isZero(bj) {
                let vjj = m[j][j]
                if isZero(vjj) { throw Failure(message: singularMessage) }
                xj = bj / vjj
                var i = j - 1
                while i >= 0 {
                    bdata[i] = orZero(bdata[i]) - xj * m[i][j]
                    i -= 1
                }
            } else {
                xj = 0
            }
            x[j] = xj
            j -= 1
        }
        return x
    }
}
