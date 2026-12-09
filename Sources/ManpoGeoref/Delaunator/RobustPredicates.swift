// Swift port of `orient2d` from robust-predicates 3.0.2
// (https://github.com/mourner/robust-predicates), the dependency Delaunator uses.
//
// robust-predicates is a port of Jonathan Richard Shewchuk's public-domain
// "Adaptive Precision Floating-Point Arithmetic and Fast Robust Predicates for
// Computational Geometry" (1996) and is released under the Unlicense (public domain).
//
// The port is literal: the same expansion arithmetic in the same order, so the sign
// and the returned value are identical to the JS implementation. It relies on strict
// IEEE 754 double arithmetic without fused multiply-add, which is what Swift emits.

enum RobustPredicates {
    static let epsilon = 1.1102230246251565e-16
    static let splitter = 134217729.0
    static let resulterrbound = (3 + 8 * epsilon) * epsilon

    static let ccwerrboundA = (3 + 16 * epsilon) * epsilon
    static let ccwerrboundB = (2 + 12 * epsilon) * epsilon
    static let ccwerrboundC = (9 + 64 * epsilon) * epsilon * epsilon

    /// fast_expansion_sum_zeroelim
    static func sum(_ elen: Int, _ e: [Double], _ flen: Int, _ f: [Double], _ h: inout [Double]) -> Int {
        var Q: Double, Qnew: Double, hh: Double, bvirt: Double
        // JS reads past the end of a typed array as `undefined`; those reads are never
        // used in arithmetic (the loop conditions stop first), so 0 is a safe stand-in.
        func at(_ a: [Double], _ i: Int) -> Double { i < a.count ? a[i] : 0 }
        var enow = at(e, 0)
        var fnow = at(f, 0)
        var eindex = 0
        var findex = 0
        if (fnow > enow) == (fnow > -enow) {
            Q = enow
            eindex += 1; enow = at(e, eindex)
        } else {
            Q = fnow
            findex += 1; fnow = at(f, findex)
        }
        var hindex = 0
        if eindex < elen && findex < flen {
            if (fnow > enow) == (fnow > -enow) {
                Qnew = enow + Q
                hh = Q - (Qnew - enow)
                eindex += 1; enow = at(e, eindex)
            } else {
                Qnew = fnow + Q
                hh = Q - (Qnew - fnow)
                findex += 1; fnow = at(f, findex)
            }
            Q = Qnew
            if hh != 0 { h[hindex] = hh; hindex += 1 }
            while eindex < elen && findex < flen {
                if (fnow > enow) == (fnow > -enow) {
                    Qnew = Q + enow
                    bvirt = Qnew - Q
                    hh = Q - (Qnew - bvirt) + (enow - bvirt)
                    eindex += 1; enow = at(e, eindex)
                } else {
                    Qnew = Q + fnow
                    bvirt = Qnew - Q
                    hh = Q - (Qnew - bvirt) + (fnow - bvirt)
                    findex += 1; fnow = at(f, findex)
                }
                Q = Qnew
                if hh != 0 { h[hindex] = hh; hindex += 1 }
            }
        }
        while eindex < elen {
            Qnew = Q + enow
            bvirt = Qnew - Q
            hh = Q - (Qnew - bvirt) + (enow - bvirt)
            eindex += 1; enow = at(e, eindex)
            Q = Qnew
            if hh != 0 { h[hindex] = hh; hindex += 1 }
        }
        while findex < flen {
            Qnew = Q + fnow
            bvirt = Qnew - Q
            hh = Q - (Qnew - bvirt) + (fnow - bvirt)
            findex += 1; fnow = at(f, findex)
            Q = Qnew
            if hh != 0 { h[hindex] = hh; hindex += 1 }
        }
        if Q != 0 || hindex == 0 { h[hindex] = Q; hindex += 1 }
        return hindex
    }

    static func estimate(_ elen: Int, _ e: [Double]) -> Double {
        var Q = e[0]
        var i = 1
        while i < elen { Q += e[i]; i += 1 }
        return Q
    }

    /// Two-product of `a*b` followed by the two-two-diff with `c*d`, as inlined in orient2dadapt.
    /// Returns the 4-component expansion of `a*b - c*d`.
    @inline(__always)
    private static func crossExpansion(_ a: Double, _ b: Double, _ c: Double, _ d: Double) -> [Double] {
        var bvirt: Double, cc: Double, ahi: Double, alo: Double, bhi: Double, blo: Double
        let s1 = a * b
        cc = splitter * a
        ahi = cc - (cc - a)
        alo = a - ahi
        cc = splitter * b
        bhi = cc - (cc - b)
        blo = b - bhi
        let s0 = alo * blo - (s1 - ahi * bhi - alo * bhi - ahi * blo)
        let t1 = c * d
        cc = splitter * c
        ahi = cc - (cc - c)
        alo = c - ahi
        cc = splitter * d
        bhi = cc - (cc - d)
        blo = d - bhi
        let t0 = alo * blo - (t1 - ahi * bhi - alo * bhi - ahi * blo)
        var out = [Double](repeating: 0, count: 4)
        var _i = s0 - t0
        bvirt = s0 - _i
        out[0] = s0 - (_i + bvirt) + (bvirt - t0)
        let _j = s1 + _i
        bvirt = _j - s1
        let _0 = s1 - (_j - bvirt) + (_i - bvirt)
        _i = _0 - t1
        bvirt = _0 - _i
        out[1] = _0 - (_i + bvirt) + (bvirt - t1)
        let u3 = _j + _i
        bvirt = u3 - _j
        out[2] = _j - (u3 - bvirt) + (_i - bvirt)
        out[3] = u3
        return out
    }

    private static func orient2dadapt(_ ax: Double, _ ay: Double, _ bx: Double, _ by: Double,
                                      _ cx: Double, _ cy: Double, _ detsum: Double) -> Double {
        let acx = ax - cx
        let bcx = bx - cx
        let acy = ay - cy
        let bcy = by - cy

        let B = crossExpansion(acx, bcy, acy, bcx)

        var det = estimate(4, B)
        var errbound = ccwerrboundB * detsum
        if det >= errbound || -det >= errbound {
            return det
        }

        var bvirt = ax - acx
        let acxtail = ax - (acx + bvirt) + (bvirt - cx)
        bvirt = bx - bcx
        let bcxtail = bx - (bcx + bvirt) + (bvirt - cx)
        bvirt = ay - acy
        let acytail = ay - (acy + bvirt) + (bvirt - cy)
        bvirt = by - bcy
        let bcytail = by - (bcy + bvirt) + (bvirt - cy)

        if acxtail == 0 && acytail == 0 && bcxtail == 0 && bcytail == 0 {
            return det
        }

        errbound = ccwerrboundC * detsum + resulterrbound * Swift.abs(det)
        det += (acx * bcytail + bcy * acxtail) - (acy * bcxtail + bcx * acytail)
        if det >= errbound || -det >= errbound { return det }

        var C1 = [Double](repeating: 0, count: 8)
        var C2 = [Double](repeating: 0, count: 12)
        var D = [Double](repeating: 0, count: 16)

        var u = crossExpansion(acxtail, bcy, acytail, bcx)
        let C1len = sum(4, B, 4, u, &C1)

        u = crossExpansion(acx, bcytail, acy, bcxtail)
        let C2len = sum(C1len, C1, 4, u, &C2)

        u = crossExpansion(acxtail, bcytail, acytail, bcxtail)
        let Dlen = sum(C2len, C2, 4, u, &D)

        return D[Dlen - 1]
    }

    /// Returns a positive value if the points a, b, c occur in clockwise order,
    /// negative if counter-clockwise, zero if collinear (robust-predicates convention).
    static func orient2d(_ ax: Double, _ ay: Double, _ bx: Double, _ by: Double,
                         _ cx: Double, _ cy: Double) -> Double {
        let detleft = (ay - cy) * (bx - cx)
        let detright = (ax - cx) * (by - cy)
        let det = detleft - detright

        let detsum = Swift.abs(detleft + detright)
        if Swift.abs(det) >= ccwerrboundA * detsum { return det }

        return -orient2dadapt(ax, ay, bx, by, cx, cy, detsum)
    }
}
