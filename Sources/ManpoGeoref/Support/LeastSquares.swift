// Ports of the plain-JS numerical routines added in manpo-georeflib 0.2.0
// (`rankDeficiency` and `householderLeastSquares` in index.js). The JS source documents the
// exact operation order as part of its contract; this port follows it step for step, with
// no fused multiply-add, so results are bit-identical.

/// JS `rankDeficiency(pivots, dim)`: a pivot is treated as zero when
/// `|pivot| <= dim · ε · max|pivot|` (also catching NaN).
/// - Returns: the JS description of the first failing pivot, or `nil` if the system is full rank.
func rankDeficiency(_ pivots: [Double], dim: Int) -> String? {
    var maxAbs = 0.0
    for p in pivots {
        let a = Swift.abs(p)
        if a > maxAbs { maxAbs = a }
    }
    let tol = Double(dim) * Double.ulpOfOne * maxAbs
    for (i, p) in pivots.enumerated() where !(Swift.abs(p) > tol) {
        return "pivot \(i) is \(JSNumberFormat.string(p)), at or below tolerance \(JSNumberFormat.string(tol))"
    }
    return nil
}

/// JS `householderLeastSquares(A, rhs)`: solves min‖A·c − b‖ for each right-hand side by
/// Householder QR without column pivoting.
/// - Parameters:
///   - A: m×N design matrix, m ≥ N.
///   - rhs: right-hand sides of length m.
/// - Returns: one solution per right-hand side, and diag(R) for the caller's rank check.
public func householderLeastSquares(_ A: [[Double]], _ rhs: [[Double]]) -> (solutions: [[Double]], diagR: [Double]) {
    let m = A.count
    let N = A[0].count
    var R = A
    var B = rhs
    var diagR = [Double](repeating: 0, count: N)
    for k in 0..<N {
        var sq = 0.0
        for i in k..<m { sq += R[i][k] * R[i][k] }
        let norm = sq.squareRoot()
        if norm == 0 { diagR[k] = 0; continue }
        let alpha = R[k][k] > 0 ? -norm : norm
        var v = [Double](repeating: 0, count: m - k)
        for i in k..<m { v[i - k] = R[i][k] }
        v[0] -= alpha
        var vtv = 0.0
        for i in 0..<v.count { vtv += v[i] * v[i] }
        var j = k + 1
        while j < N {
            var dot = 0.0
            for i in k..<m { dot += v[i - k] * R[i][j] }
            let f = 2 * dot / vtv
            for i in k..<m { R[i][j] -= f * v[i - k] }
            j += 1
        }
        for bi in 0..<B.count {
            var dot = 0.0
            for i in k..<m { dot += v[i - k] * B[bi][i] }
            let f = 2 * dot / vtv
            for i in k..<m { B[bi][i] -= f * v[i - k] }
        }
        R[k][k] = alpha
        var i = k + 1
        while i < m { R[i][k] = 0; i += 1 }
        diagR[k] = alpha
    }
    let solutions = B.map { b -> [Double] in
        var c = [Double](repeating: 0, count: N)
        var i = N - 1
        while i >= 0 {
            var s = b[i]
            var j = i + 1
            while j < N { s -= R[i][j] * c[j]; j += 1 }
            c[i] = s / R[i][i]
            i -= 1
        }
        return c
    }
    return (solutions, diagR)
}
