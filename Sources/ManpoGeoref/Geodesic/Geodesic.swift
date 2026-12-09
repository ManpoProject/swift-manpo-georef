/*
 * Geodesic.swift
 * Swift port of Geodesic.js from geographiclib-geodesic 2.1.1
 * (Transcription of Geodesic.[ch]pp into JavaScript).
 *
 * See the documentation for the C++ class.  The conversion is a literal
 * conversion from C++ (and here, a literal conversion from JavaScript).
 *
 * The algorithms are derived in
 *
 *    Charles F. F. Karney,
 *    Algorithms for geodesics, J. Geodesy 87, 43-55 (2013);
 *    https://doi.org/10.1007/s00190-012-0578-z
 *    Addenda: https://geographiclib.sourceforge.io/geod-addenda.html
 *
 * Copyright (c) Charles Karney (2011-2022) <karney@alum.mit.edu> and licensed
 * under the MIT/X11 License.  For more information, see
 * https://geographiclib.sourceforge.io/
 *
 * Ported parts: Inverse (with its default STANDARD outmask) and Direct (via
 * GeodesicLine.GenPosition). The area (S12) computation and PolygonArea are
 * not ported. The JS operation order is kept exactly and every JS `Math.*`
 * transcendental goes through `JSMath`, so that results match node bit for bit.
 */

/// Result of `Geodesic.inverse`, mirroring the properties of the JS object
/// returned by `Geodesic.WGS84.Inverse(lat1, lon1, lat2, lon2)`.
public struct GeodesicInverseResult: Sendable, Equatable {
    /// `LatFix(lat1)` (NaN if |lat1| > 90).
    public let lat1: Double
    /// `AngNormalize(lon1)`.
    public let lon1: Double
    public let lat2: Double
    public let lon2: Double
    /// Distance in meters.
    public let s12: Double
    /// Azimuth at point 1, degrees in [-180, 180].
    public let azi1: Double
    /// Azimuth at point 2, degrees in [-180, 180].
    public let azi2: Double
    /// Arc length on the auxiliary sphere, degrees.
    public let a12: Double
}

/// Result of `Geodesic.direct`, mirroring the properties of the JS object
/// returned by `Geodesic.WGS84.Direct(lat1, lon1, azi1, s12)`.
public struct GeodesicDirectResult: Sendable, Equatable {
    /// `LatFix(lat1)`.
    public let lat1: Double
    /// `AngNormalize(lon1)`.
    public let lon1: Double
    /// `AngNormalize(azi1)`.
    public let azi1: Double
    /// The input distance, unchanged.
    public let s12: Double
    public let lat2: Double
    public let lon2: Double
    public let azi2: Double
    public let a12: Double
}

/// Output/capability bit masks (`geodesic.Geodesic.*` constants).
enum GeodesicMask {
    static let CAP_NONE = 0
    static let CAP_C1 = 1 << 0
    static let CAP_C1p = 1 << 1
    static let CAP_C2 = 1 << 2
    static let CAP_C3 = 1 << 3
    static let CAP_C4 = 1 << 4
    static let CAP_ALL = 0x1F
    static let OUT_ALL = 0x7F80

    static let NONE = 0
    static let ARC = 1 << 6
    static let LATITUDE = 1 << 7 | CAP_NONE
    static let LONGITUDE = 1 << 8 | CAP_C3
    static let AZIMUTH = 1 << 9 | CAP_NONE
    static let DISTANCE = 1 << 10 | CAP_C1
    static let STANDARD = LATITUDE | LONGITUDE | AZIMUTH | DISTANCE
    static let DISTANCE_IN = 1 << 11 | CAP_C1 | CAP_C1p
    static let REDUCEDLENGTH = 1 << 12 | CAP_C1 | CAP_C2
    static let GEODESICSCALE = 1 << 13 | CAP_C1 | CAP_C2
    static let AREA = 1 << 14 | CAP_C4
    static let ALL = OUT_ALL | CAP_ALL
    static let LONG_UNROLL = 1 << 15
    static let OUT_MASK = OUT_ALL | LONG_UNROLL
}

/// Geodesic calculations on an ellipsoid of revolution (port of
/// `geodesic.Geodesic.Geodesic`). Immutable, so it is safe to share across
/// threads; each call allocates its own scratch arrays.
public final class Geodesic: Sendable {
    // MARK: Static constants (module-level vars in Geodesic.js)

    static let GEOGRAPHICLIB_GEODESIC_ORDER = 6
    static let nA1 = GEOGRAPHICLIB_GEODESIC_ORDER
    static let nA2 = GEOGRAPHICLIB_GEODESIC_ORDER
    static let nA3 = GEOGRAPHICLIB_GEODESIC_ORDER
    static let nA3x = nA3
    static let nC1 = GEOGRAPHICLIB_GEODESIC_ORDER
    static let nC1p = GEOGRAPHICLIB_GEODESIC_ORDER
    static let nC2 = GEOGRAPHICLIB_GEODESIC_ORDER
    static let nC3 = GEOGRAPHICLIB_GEODESIC_ORDER
    static let nC4 = GEOGRAPHICLIB_GEODESIC_ORDER
    static let nC3x = (nC3 * (nC3 - 1)) / 2
    static let nC4x = (nC4 * (nC4 + 1)) / 2
    static let maxit1 = 20
    static let maxit2 = maxit1 + GeoMath.digits + 10
    static let tol0 = GeoMath.epsilon
    static let tol1 = 200 * tol0
    static let tol2 = JSMath.sqrt(tol0)
    static let tolb = tol0
    static let xthresh = 1000 * tol2
    /// `Math.sqrt(Number.MIN_VALUE / Number.EPSILON)`.
    static let tiny = JSMath.sqrt(Double.leastNonzeroMagnitude / Double.ulpOfOne)

    // MARK: Instance state

    /// Equatorial radius (meters).
    public let a: Double
    /// Flattening.
    public let f: Double
    let f1: Double
    let e2: Double
    let ep2: Double
    let n: Double
    let b: Double
    let c2: Double
    let etol2: Double
    let A3x: [Double]
    let C3x: [Double]
    let C4x: [Double]

    /// The WGS84 ellipsoid (`geodesic.Geodesic.WGS84`).
    public static let wgs84 = Geodesic(a: 6378137, f: 1 / 298.257223563)

    public init(a: Double, f: Double) {
        self.a = a
        self.f = f
        let f1 = 1 - f
        self.f1 = f1
        let e2 = f * (2 - f)
        self.e2 = e2
        self.ep2 = e2 / GeoMath.sq(f1)
        let n = f / (2 - f)
        self.n = n
        let b = a * f1
        self.b = b
        self.c2 = (GeoMath.sq(a) + GeoMath.sq(b) *
                   (e2 == 0 ? 1 :
                    (e2 > 0 ? GeoMath.atanh(JSMath.sqrt(e2)) :
                     JSMath.atan(JSMath.sqrt(-e2))) /
                    JSMath.sqrt(Swift.abs(e2)))) / 2
        self.etol2 = 0.1 * Geodesic.tol2 /
            JSMath.sqrt(JSNum.max(0.001, Swift.abs(f)) *
                        JSNum.min(1, 1 - f / 2) / 2)
        precondition(a.isFinite && a > 0, "Equatorial radius is not positive")
        precondition(b.isFinite && b > 0, "Polar semi-axis is not positive")
        self.A3x = Geodesic.A3coeff(n)
        self.C3x = Geodesic.C3coeff(n)
        self.C4x = Geodesic.C4coeff(n)
    }

    // MARK: Series helpers

    static func sinCosSeries(_ sinp: Bool, _ sinx: Double, _ cosx: Double, _ c: [Double]) -> Double {
        var k = c.count
        var n = k - (sinp ? 1 : 0)
        let ar = 2 * (cosx - sinx) * (cosx + sinx)
        var y0: Double
        if n & 1 != 0 {
            k -= 1
            y0 = c[k]
        } else {
            y0 = 0
        }
        var y1 = 0.0
        n = n / 2  // Math.floor(n/2) for n >= 0
        while n > 0 {
            n -= 1
            k -= 1
            y1 = ar * y0 - y1 + c[k]
            k -= 1
            y0 = ar * y1 - y0 + c[k]
        }
        return sinp ? 2 * sinx * cosx * y0 : cosx * (y0 - y1)
    }

    static func astroid(_ x: Double, _ y: Double) -> Double {
        var k: Double
        let p = GeoMath.sq(x)
        let q = GeoMath.sq(y)
        let r = (p + q - 1) / 6
        if !(q == 0 && r <= 0) {
            let S = p * q / 4
            let r2 = GeoMath.sq(r)
            let r3 = r * r2
            let disc = S * (S + 2 * r3)
            var u = r
            if disc >= 0 {
                var T3 = S + r3
                T3 += T3 < 0 ? -JSMath.sqrt(disc) : JSMath.sqrt(disc)
                let T = GeoMath.cbrt(T3)
                u += T + (T != 0 ? r2 / T : 0)
            } else {
                let ang = JSMath.atan2(JSMath.sqrt(-disc), -(S + r3))
                u += 2 * r * JSMath.cos(ang / 3)
            }
            let v = JSMath.sqrt(GeoMath.sq(u) + q)
            let uv = u < 0 ? q / (v - u) : u + v
            let w = (uv - q) / (2 * v)
            k = uv / (JSMath.sqrt(uv + GeoMath.sq(w)) + w)
        } else {
            k = 0
        }
        return k
    }

    static let A1m1f_coeff: [Double] = [
        // (1-eps)*A1-1, polynomial in eps2 of order 3
        +1, 4, 64, 0, 256,
    ]

    static func A1m1f(_ eps: Double) -> Double {
        let p = nA1 / 2
        let t = GeoMath.polyval(p, A1m1f_coeff, 0, GeoMath.sq(eps)) / A1m1f_coeff[p + 1]
        return (t + eps) / (1 - eps)
    }

    static let C1f_coeff: [Double] = [
        // C1[1]/eps^1, polynomial in eps2 of order 2
        -1, 6, -16, 32,
        // C1[2]/eps^2, polynomial in eps2 of order 2
        -9, 64, -128, 2048,
        // C1[3]/eps^3, polynomial in eps2 of order 1
        +9, -16, 768,
        // C1[4]/eps^4, polynomial in eps2 of order 1
        +3, -5, 512,
        // C1[5]/eps^5, polynomial in eps2 of order 0
        -7, 1280,
        // C1[6]/eps^6, polynomial in eps2 of order 0
        -7, 2048,
    ]

    static func C1f(_ eps: Double, _ c: inout [Double]) {
        let eps2 = GeoMath.sq(eps)
        var d = eps
        var o = 0
        for l in 1...nC1 {
            let p = (nC1 - l) / 2
            c[l] = d * GeoMath.polyval(p, C1f_coeff, o, eps2) / C1f_coeff[o + p + 1]
            o += p + 2
            d *= eps
        }
    }

    static let C1pf_coeff: [Double] = [
        // C1p[1]/eps^1, polynomial in eps2 of order 2
        +205, -432, 768, 1536,
        // C1p[2]/eps^2, polynomial in eps2 of order 2
        +4005, -4736, 3840, 12288,
        // C1p[3]/eps^3, polynomial in eps2 of order 1
        -225, 116, 384,
        // C1p[4]/eps^4, polynomial in eps2 of order 1
        -7173, 2695, 7680,
        // C1p[5]/eps^5, polynomial in eps2 of order 0
        +3467, 7680,
        // C1p[6]/eps^6, polynomial in eps2 of order 0
        +38081, 61440,
    ]

    static func C1pf(_ eps: Double, _ c: inout [Double]) {
        let eps2 = GeoMath.sq(eps)
        var d = eps
        var o = 0
        for l in 1...nC1p {
            let p = (nC1p - l) / 2
            c[l] = d * GeoMath.polyval(p, C1pf_coeff, o, eps2) / C1pf_coeff[o + p + 1]
            o += p + 2
            d *= eps
        }
    }

    static let A2m1f_coeff: [Double] = [
        // (eps+1)*A2-1, polynomial in eps2 of order 3
        -11, -28, -192, 0, 256,
    ]

    static func A2m1f(_ eps: Double) -> Double {
        let p = nA2 / 2
        let t = GeoMath.polyval(p, A2m1f_coeff, 0, GeoMath.sq(eps)) / A2m1f_coeff[p + 1]
        return (t - eps) / (1 + eps)
    }

    static let C2f_coeff: [Double] = [
        // C2[1]/eps^1, polynomial in eps2 of order 2
        +1, 2, 16, 32,
        // C2[2]/eps^2, polynomial in eps2 of order 2
        +35, 64, 384, 2048,
        // C2[3]/eps^3, polynomial in eps2 of order 1
        +15, 80, 768,
        // C2[4]/eps^4, polynomial in eps2 of order 1
        +7, 35, 512,
        // C2[5]/eps^5, polynomial in eps2 of order 0
        +63, 1280,
        // C2[6]/eps^6, polynomial in eps2 of order 0
        +77, 2048,
    ]

    static func C2f(_ eps: Double, _ c: inout [Double]) {
        let eps2 = GeoMath.sq(eps)
        var d = eps
        var o = 0
        for l in 1...nC2 {
            let p = (nC2 - l) / 2
            c[l] = d * GeoMath.polyval(p, C2f_coeff, o, eps2) / C2f_coeff[o + p + 1]
            o += p + 2
            d *= eps
        }
    }

    static let A3_coeff: [Double] = [
        // A3, coeff of eps^5, polynomial in n of order 0
        -3, 128,
        // A3, coeff of eps^4, polynomial in n of order 1
        -2, -3, 64,
        // A3, coeff of eps^3, polynomial in n of order 2
        -1, -3, -1, 16,
        // A3, coeff of eps^2, polynomial in n of order 2
        +3, -1, -2, 8,
        // A3, coeff of eps^1, polynomial in n of order 1
        +1, -1, 2,
        // A3, coeff of eps^0, polynomial in n of order 0
        +1, 1,
    ]

    static func A3coeff(_ n: Double) -> [Double] {
        var A3x = [Double](repeating: .nan, count: nA3x)
        var o = 0, k = 0
        var j = nA3 - 1
        while j >= 0 {
            let p = Swift.min(nA3 - j - 1, j)
            A3x[k] = GeoMath.polyval(p, A3_coeff, o, n) / A3_coeff[o + p + 1]
            k += 1
            o += p + 2
            j -= 1
        }
        return A3x
    }

    static let C3_coeff: [Double] = [
        // C3[1], coeff of eps^5, polynomial in n of order 0
        +3, 128,
        // C3[1], coeff of eps^4, polynomial in n of order 1
        +2, 5, 128,
        // C3[1], coeff of eps^3, polynomial in n of order 2
        -1, 3, 3, 64,
        // C3[1], coeff of eps^2, polynomial in n of order 2
        -1, 0, 1, 8,
        // C3[1], coeff of eps^1, polynomial in n of order 1
        -1, 1, 4,
        // C3[2], coeff of eps^5, polynomial in n of order 0
        +5, 256,
        // C3[2], coeff of eps^4, polynomial in n of order 1
        +1, 3, 128,
        // C3[2], coeff of eps^3, polynomial in n of order 2
        -3, -2, 3, 64,
        // C3[2], coeff of eps^2, polynomial in n of order 2
        +1, -3, 2, 32,
        // C3[3], coeff of eps^5, polynomial in n of order 0
        +7, 512,
        // C3[3], coeff of eps^4, polynomial in n of order 1
        -10, 9, 384,
        // C3[3], coeff of eps^3, polynomial in n of order 2
        +5, -9, 5, 192,
        // C3[4], coeff of eps^5, polynomial in n of order 0
        +7, 512,
        // C3[4], coeff of eps^4, polynomial in n of order 1
        -14, 7, 512,
        // C3[5], coeff of eps^5, polynomial in n of order 0
        +21, 2560,
    ]

    static func C3coeff(_ n: Double) -> [Double] {
        var C3x = [Double](repeating: .nan, count: nC3x)
        var o = 0, k = 0
        for l in 1..<nC3 {
            var j = nC3 - 1
            while j >= l {
                let p = Swift.min(nC3 - j - 1, j)
                C3x[k] = GeoMath.polyval(p, C3_coeff, o, n) / C3_coeff[o + p + 1]
                k += 1
                o += p + 2
                j -= 1
            }
        }
        return C3x
    }

    static let C4_coeff: [Double] = [
        // C4[0], coeff of eps^5, polynomial in n of order 0
        +97, 15015,
        // C4[0], coeff of eps^4, polynomial in n of order 1
        +1088, 156, 45045,
        // C4[0], coeff of eps^3, polynomial in n of order 2
        -224, -4784, 1573, 45045,
        // C4[0], coeff of eps^2, polynomial in n of order 3
        -10656, 14144, -4576, -858, 45045,
        // C4[0], coeff of eps^1, polynomial in n of order 4
        +64, 624, -4576, 6864, -3003, 15015,
        // C4[0], coeff of eps^0, polynomial in n of order 5
        +100, 208, 572, 3432, -12012, 30030, 45045,
        // C4[1], coeff of eps^5, polynomial in n of order 0
        +1, 9009,
        // C4[1], coeff of eps^4, polynomial in n of order 1
        -2944, 468, 135135,
        // C4[1], coeff of eps^3, polynomial in n of order 2
        +5792, 1040, -1287, 135135,
        // C4[1], coeff of eps^2, polynomial in n of order 3
        +5952, -11648, 9152, -2574, 135135,
        // C4[1], coeff of eps^1, polynomial in n of order 4
        -64, -624, 4576, -6864, 3003, 135135,
        // C4[2], coeff of eps^5, polynomial in n of order 0
        +8, 10725,
        // C4[2], coeff of eps^4, polynomial in n of order 1
        +1856, -936, 225225,
        // C4[2], coeff of eps^3, polynomial in n of order 2
        -8448, 4992, -1144, 225225,
        // C4[2], coeff of eps^2, polynomial in n of order 3
        -1440, 4160, -4576, 1716, 225225,
        // C4[3], coeff of eps^5, polynomial in n of order 0
        -136, 63063,
        // C4[3], coeff of eps^4, polynomial in n of order 1
        +1024, -208, 105105,
        // C4[3], coeff of eps^3, polynomial in n of order 2
        +3584, -3328, 1144, 315315,
        // C4[4], coeff of eps^5, polynomial in n of order 0
        -128, 135135,
        // C4[4], coeff of eps^4, polynomial in n of order 1
        -2560, 832, 405405,
        // C4[5], coeff of eps^5, polynomial in n of order 0
        +128, 99099,
    ]

    static func C4coeff(_ n: Double) -> [Double] {
        var C4x = [Double](repeating: .nan, count: nC4x)
        var o = 0, k = 0
        for l in 0..<nC4 {
            var j = nC4 - 1
            while j >= l {
                let p = nC4 - j - 1
                C4x[k] = GeoMath.polyval(p, C4_coeff, o, n) / C4_coeff[o + p + 1]
                k += 1
                o += p + 2
                j -= 1
            }
        }
        return C4x
    }

    func A3f(_ eps: Double) -> Double {
        GeoMath.polyval(Geodesic.nA3x - 1, A3x, 0, eps)
    }

    func C3f(_ eps: Double, _ c: inout [Double]) {
        var mult = 1.0
        var o = 0
        for l in 1..<Geodesic.nC3 {
            let p = Geodesic.nC3 - l - 1
            mult *= eps
            c[l] = mult * GeoMath.polyval(p, C3x, o, eps)
            o += p + 1
        }
    }

    func C4f(_ eps: Double, _ c: inout [Double]) {
        var mult = 1.0
        var o = 0
        for l in 0..<Geodesic.nC4 {
            let p = Geodesic.nC4 - l - 1
            c[l] = mult * GeoMath.polyval(p, C4x, o, eps)
            o += p + 1
            mult *= eps
        }
    }

    // MARK: Lengths

    /// Values JS leaves `undefined` are NaN here.
    struct LengthsResult {
        var s12b = Double.nan
        var m12b = Double.nan
        var m0 = Double.nan
        var M12 = Double.nan
        var M21 = Double.nan
    }

    func lengths(_ eps: Double, _ sig12: Double,
                 _ ssig1: Double, _ csig1: Double, _ dn1: Double,
                 _ ssig2: Double, _ csig2: Double, _ dn2: Double,
                 _ cbet1: Double, _ cbet2: Double, _ outmaskIn: Int,
                 _ C1a: inout [Double], _ C2a: inout [Double]) -> LengthsResult {
        typealias M = GeodesicMask
        let outmask = outmaskIn & M.OUT_MASK
        var vals = LengthsResult()
        var m0x = 0.0, J12 = 0.0, A1 = 0.0, A2 = 0.0
        if outmask & (M.DISTANCE | M.REDUCEDLENGTH | M.GEODESICSCALE) != 0 {
            A1 = Geodesic.A1m1f(eps)
            Geodesic.C1f(eps, &C1a)
            if outmask & (M.REDUCEDLENGTH | M.GEODESICSCALE) != 0 {
                A2 = Geodesic.A2m1f(eps)
                Geodesic.C2f(eps, &C2a)
                m0x = A1 - A2
                A2 = 1 + A2
            }
            A1 = 1 + A1
        }
        if outmask & M.DISTANCE != 0 {
            let B1 = Geodesic.sinCosSeries(true, ssig2, csig2, C1a) -
                Geodesic.sinCosSeries(true, ssig1, csig1, C1a)
            vals.s12b = A1 * (sig12 + B1)
            if outmask & (M.REDUCEDLENGTH | M.GEODESICSCALE) != 0 {
                let B2 = Geodesic.sinCosSeries(true, ssig2, csig2, C2a) -
                    Geodesic.sinCosSeries(true, ssig1, csig1, C2a)
                J12 = m0x * sig12 + (A1 * B1 - A2 * B2)
            }
        } else if outmask & (M.REDUCEDLENGTH | M.GEODESICSCALE) != 0 {
            for l in 1...Geodesic.nC2 {
                C2a[l] = A1 * C1a[l] - A2 * C2a[l]
            }
            J12 = m0x * sig12 + (Geodesic.sinCosSeries(true, ssig2, csig2, C2a) -
                                 Geodesic.sinCosSeries(true, ssig1, csig1, C2a))
        }
        if outmask & M.REDUCEDLENGTH != 0 {
            vals.m0 = m0x
            vals.m12b = dn2 * (csig1 * ssig2) - dn1 * (ssig1 * csig2) -
                csig1 * csig2 * J12
        }
        if outmask & M.GEODESICSCALE != 0 {
            let csig12 = csig1 * csig2 + ssig1 * ssig2
            let t = ep2 * (cbet1 - cbet2) * (cbet1 + cbet2) / (dn1 + dn2)
            vals.M12 = csig12 + (t * ssig2 - csig2 * J12) * ssig1 / dn1
            vals.M21 = csig12 - (t * ssig1 - csig1 * J12) * ssig2 / dn2
        }
        return vals
    }

    // MARK: InverseStart

    struct InverseStartResult {
        var sig12 = Double.nan
        var salp1 = Double.nan
        var calp1 = Double.nan
        var salp2 = Double.nan
        var calp2 = Double.nan
        var dnm = Double.nan
    }

    func inverseStart(_ sbet1: Double, _ cbet1: Double, _ dn1: Double,
                      _ sbet2: Double, _ cbet2: Double, _ dn2: Double,
                      _ lam12: Double, _ slam12: Double, _ clam12: Double,
                      _ C1a: inout [Double], _ C2a: inout [Double]) -> InverseStartResult {
        var vals = InverseStartResult()
        let sbet12 = sbet2 * cbet1 - cbet2 * sbet1
        let cbet12 = cbet2 * cbet1 + sbet2 * sbet1
        vals.sig12 = -1
        var sbet12a = sbet2 * cbet1
        sbet12a += cbet2 * sbet1

        let shortline = cbet12 >= 0 && sbet12 < 0.5 && cbet2 * lam12 < 0.5
        var somg12: Double, comg12: Double
        if shortline {
            var sbetm2 = GeoMath.sq(sbet1 + sbet2)
            sbetm2 /= sbetm2 + GeoMath.sq(cbet1 + cbet2)
            vals.dnm = JSMath.sqrt(1 + ep2 * sbetm2)
            let omg12 = lam12 / (f1 * vals.dnm)
            somg12 = JSMath.sin(omg12); comg12 = JSMath.cos(omg12)
        } else {
            somg12 = slam12; comg12 = clam12
        }

        vals.salp1 = cbet2 * somg12
        vals.calp1 = comg12 >= 0 ?
            sbet12 + cbet2 * sbet1 * GeoMath.sq(somg12) / (1 + comg12) :
            sbet12a - cbet2 * sbet1 * GeoMath.sq(somg12) / (1 - comg12)

        let ssig12 = GeoMath.hypot(vals.salp1, vals.calp1)
        let csig12 = sbet1 * sbet2 + cbet1 * cbet2 * comg12
        if shortline && ssig12 < etol2 {
            // really short lines
            vals.salp2 = cbet1 * somg12
            vals.calp2 = sbet12 - cbet1 * sbet2 *
                (comg12 >= 0 ? GeoMath.sq(somg12) / (1 + comg12) : 1 - comg12)
            let t = GeoMath.hypot(vals.salp2, vals.calp2); vals.salp2 /= t; vals.calp2 /= t
            vals.sig12 = JSMath.atan2(ssig12, csig12)
        } else if Swift.abs(n) > 0.1 ||
                    csig12 >= 0 ||
                    ssig12 >= 6 * Swift.abs(n) * Double.pi * GeoMath.sq(cbet1) {
            // Nothing to do, zeroth order spherical approximation is OK
        } else {
            let lam12x = JSMath.atan2(-slam12, -clam12)
            var x: Double, y: Double, lamscale: Double, betscale: Double
            if f >= 0 {
                let k2 = GeoMath.sq(sbet1) * ep2
                let eps = k2 / (2 * (1 + JSMath.sqrt(1 + k2)) + k2)
                lamscale = f * cbet1 * A3f(eps) * Double.pi
                betscale = lamscale * cbet1
                x = lam12x / lamscale
                y = sbet12a / betscale
            } else {
                let cbet12a = cbet2 * cbet1 - sbet2 * sbet1
                let bet12a = JSMath.atan2(sbet12a, cbet12a)
                let nvals = lengths(n, Double.pi + bet12a,
                                    sbet1, -cbet1, dn1, sbet2, cbet2, dn2,
                                    cbet1, cbet2, GeodesicMask.REDUCEDLENGTH, &C1a, &C2a)
                let m12b = nvals.m12b, m0 = nvals.m0
                x = -1 + m12b / (cbet1 * cbet2 * m0 * Double.pi)
                betscale = x < -0.01 ? sbet12a / x :
                    -f * GeoMath.sq(cbet1) * Double.pi
                lamscale = betscale / cbet1
                y = lam12 / lamscale
            }

            if y > -Geodesic.tol1 && x > -1 - Geodesic.xthresh {
                // strip near cut
                if f >= 0 {
                    vals.salp1 = JSNum.min(1, -x)
                    vals.calp1 = -JSMath.sqrt(1 - GeoMath.sq(vals.salp1))
                } else {
                    vals.calp1 = JSNum.max(x > -Geodesic.tol1 ? 0 : -1, x)
                    vals.salp1 = JSMath.sqrt(1 - GeoMath.sq(vals.calp1))
                }
            } else {
                let k = Geodesic.astroid(x, y)
                let omg12a = lamscale * (f >= 0 ? -x * k / (1 + k) : -y * (1 + k) / k)
                somg12 = JSMath.sin(omg12a); comg12 = -JSMath.cos(omg12a)
                vals.salp1 = cbet2 * somg12
                vals.calp1 = sbet12a -
                    cbet2 * sbet1 * GeoMath.sq(somg12) / (1 - comg12)
            }
        }
        // Sanity check on starting guess.  Backwards check allows NaN through.
        if !(vals.salp1 <= 0) {
            let t = GeoMath.hypot(vals.salp1, vals.calp1); vals.salp1 /= t; vals.calp1 /= t
        } else {
            vals.salp1 = 1; vals.calp1 = 0
        }
        return vals
    }

    // MARK: Lambda12

    struct Lambda12Result {
        var lam12 = Double.nan
        var salp2 = Double.nan
        var calp2 = Double.nan
        var sig12 = Double.nan
        var ssig1 = Double.nan
        var csig1 = Double.nan
        var ssig2 = Double.nan
        var csig2 = Double.nan
        var eps = Double.nan
        var domg12 = Double.nan
        var dlam12 = Double.nan
    }

    func lambda12(_ sbet1: Double, _ cbet1: Double, _ dn1: Double,
                  _ sbet2: Double, _ cbet2: Double, _ dn2: Double,
                  _ salp1: Double, _ calp1In: Double, _ slam120: Double, _ clam120: Double,
                  _ diffp: Bool, _ C1a: inout [Double], _ C2a: inout [Double],
                  _ C3a: inout [Double]) -> Lambda12Result {
        var vals = Lambda12Result()
        var calp1 = calp1In
        if sbet1 == 0 && calp1 == 0 {
            calp1 = -Geodesic.tiny
        }

        let salp0 = salp1 * cbet1
        let calp0 = GeoMath.hypot(calp1, salp1 * sbet1)

        vals.ssig1 = sbet1; let somg1 = salp0 * sbet1
        let comg1 = calp1 * cbet1
        vals.csig1 = comg1
        var t = GeoMath.hypot(vals.ssig1, vals.csig1); vals.ssig1 /= t; vals.csig1 /= t

        vals.salp2 = cbet2 != cbet1 ? salp0 / cbet2 : salp1
        vals.calp2 = cbet2 != cbet1 || Swift.abs(sbet2) != -sbet1 ?
            JSMath.sqrt(GeoMath.sq(calp1 * cbet1) + (cbet1 < -sbet1 ?
                                                    (cbet2 - cbet1) * (cbet1 + cbet2) :
                                                    (sbet1 - sbet2) * (sbet1 + sbet2))) /
            cbet2 : Swift.abs(calp1)
        vals.ssig2 = sbet2; let somg2 = salp0 * sbet2
        let comg2 = vals.calp2 * cbet2
        vals.csig2 = comg2
        t = GeoMath.hypot(vals.ssig2, vals.csig2); vals.ssig2 /= t; vals.csig2 /= t

        vals.sig12 = JSMath.atan2(JSNum.max(0, vals.csig1 * vals.ssig2 -
                                               vals.ssig1 * vals.csig2),
                                  vals.csig1 * vals.csig2 +
                                    vals.ssig1 * vals.ssig2)

        let somg12 = JSNum.max(0, comg1 * somg2 - somg1 * comg2)
        let comg12 = comg1 * comg2 + somg1 * somg2
        let eta = JSMath.atan2(somg12 * clam120 - comg12 * slam120,
                               comg12 * clam120 + somg12 * slam120)
        let k2 = GeoMath.sq(calp0) * ep2
        vals.eps = k2 / (2 * (1 + JSMath.sqrt(1 + k2)) + k2)
        C3f(vals.eps, &C3a)
        let B312 = (Geodesic.sinCosSeries(true, vals.ssig2, vals.csig2, C3a) -
                    Geodesic.sinCosSeries(true, vals.ssig1, vals.csig1, C3a))
        vals.domg12 = -f * A3f(vals.eps) * salp0 * (vals.sig12 + B312)
        vals.lam12 = eta + vals.domg12
        if diffp {
            if vals.calp2 == 0 {
                vals.dlam12 = -2 * f1 * dn1 / sbet1
            } else {
                let nvals = lengths(vals.eps, vals.sig12,
                                    vals.ssig1, vals.csig1, dn1,
                                    vals.ssig2, vals.csig2, dn2,
                                    cbet1, cbet2, GeodesicMask.REDUCEDLENGTH, &C1a, &C2a)
                vals.dlam12 = nvals.m12b
                vals.dlam12 *= f1 / (vals.calp2 * cbet2)
            }
        }
        return vals
    }

    // MARK: Inverse

    /// The JS `vals` object of InverseInt; NaN stands for an absent key.
    struct InverseVals {
        var lat1 = Double.nan
        var lat2 = Double.nan
        var lon1 = Double.nan
        var lon2 = Double.nan
        var a12 = Double.nan
        var s12 = Double.nan
        var m12 = Double.nan
        var M12 = Double.nan
        var M21 = Double.nan
    }

    func inverseInt(_ lat1In: Double, _ lon1: Double, _ lat2In: Double, _ lon2: Double,
                    _ outmask: Int) -> (vals: InverseVals, salp1: Double, calp1: Double,
                                        salp2: Double, calp2: Double) {
        typealias M = GeodesicMask
        var vals = InverseVals()
        var lat1 = GeoMath.latFix(lat1In)
        var lat2 = GeoMath.latFix(lat2In)
        vals.lat1 = lat1
        vals.lat2 = lat2
        lat1 = GeoMath.angRound(lat1)
        lat2 = GeoMath.angRound(lat2)
        let diff = GeoMath.angDiff(lon1, lon2)
        var lon12s = diff.e
        var lon12 = diff.d
        if outmask & M.LONG_UNROLL != 0 {
            vals.lon1 = lon1; vals.lon2 = (lon1 + lon12) + lon12s
        } else {
            vals.lon1 = GeoMath.angNormalize(lon1); vals.lon2 = GeoMath.angNormalize(lon2)
        }
        var lonsign = GeoMath.copysign(1, lon12)
        lon12 *= lonsign; lon12s *= lonsign
        let lam12 = lon12 * GeoMath.degree
        let sc12 = GeoMath.sincosde(lon12, lon12s)
        let slam12 = sc12.s, clam12 = sc12.c
        lon12s = (180 - lon12) - lon12s

        let swapp: Double = Swift.abs(lat1) < Swift.abs(lat2) || lat2.isNaN ? -1 : 1
        if swapp < 0 {
            lonsign *= -1
            swap(&lat1, &lat2)
        }
        let latsign = GeoMath.copysign(1, -lat1)
        lat1 *= latsign
        lat2 *= latsign

        var sc = GeoMath.sincosd(lat1)
        var sbet1 = f1 * sc.s, cbet1 = sc.c
        var t = GeoMath.hypot(sbet1, cbet1); sbet1 /= t; cbet1 /= t
        cbet1 = JSNum.max(Geodesic.tiny, cbet1)

        sc = GeoMath.sincosd(lat2)
        var sbet2 = f1 * sc.s, cbet2 = sc.c
        t = GeoMath.hypot(sbet2, cbet2); sbet2 /= t; cbet2 /= t
        cbet2 = JSNum.max(Geodesic.tiny, cbet2)

        if cbet1 < -sbet1 {
            if cbet2 == cbet1 {
                sbet2 = GeoMath.copysign(sbet1, sbet2)
            }
        } else {
            if Swift.abs(sbet2) == -sbet1 {
                cbet2 = cbet1
            }
        }

        let dn1 = JSMath.sqrt(1 + ep2 * GeoMath.sq(sbet1))
        let dn2 = JSMath.sqrt(1 + ep2 * GeoMath.sq(sbet2))

        // index zero elements of these arrays are unused
        var C1a = [Double](repeating: .nan, count: Geodesic.nC1 + 1)
        var C2a = [Double](repeating: .nan, count: Geodesic.nC2 + 1)
        var C3a = [Double](repeating: .nan, count: Geodesic.nC3)

        var sig12 = Double.nan, calp1 = Double.nan, salp1 = Double.nan
        var calp2 = Double.nan, salp2 = Double.nan
        var s12x = Double.nan, m12x = Double.nan
        var ssig1 = Double.nan, csig1 = Double.nan, ssig2 = Double.nan, csig2 = Double.nan
        var eps = Double.nan

        var meridian = lat1 == -90 || slam12 == 0
        if meridian {
            calp1 = clam12; salp1 = slam12
            calp2 = 1; salp2 = 0

            ssig1 = sbet1; csig1 = calp1 * cbet1
            ssig2 = sbet2; csig2 = calp2 * cbet2

            sig12 = JSMath.atan2(JSNum.max(0, csig1 * ssig2 - ssig1 * csig2),
                                 csig1 * csig2 + ssig1 * ssig2)
            let nvals = lengths(n, sig12,
                                ssig1, csig1, dn1, ssig2, csig2, dn2, cbet1, cbet2,
                                outmask | M.DISTANCE | M.REDUCEDLENGTH,
                                &C1a, &C2a)
            s12x = nvals.s12b
            m12x = nvals.m12b
            if outmask & M.GEODESICSCALE != 0 {
                vals.M12 = nvals.M12
                vals.M21 = nvals.M21
            }
            if sig12 < 1 || m12x >= 0 {
                if sig12 < 3 * Geodesic.tiny ||
                    (sig12 < Geodesic.tol0 && (s12x < 0 || m12x < 0)) {
                    sig12 = 0; m12x = 0; s12x = 0
                }
                m12x *= b
                s12x *= b
                vals.a12 = sig12 / GeoMath.degree
            } else {
                meridian = false
            }
        }

        if !meridian &&
            sbet1 == 0 &&
            (f <= 0 || lon12s >= f * 180) {
            // Geodesic runs along equator
            calp1 = 0; calp2 = 0; salp1 = 1; salp2 = 1
            s12x = a * lam12
            sig12 = lam12 / f1
            m12x = b * JSMath.sin(sig12)
            if outmask & M.GEODESICSCALE != 0 {
                let c = JSMath.cos(sig12)
                vals.M12 = c; vals.M21 = c
            }
            vals.a12 = lon12 / f1
        } else if !meridian {
            let nvals = inverseStart(sbet1, cbet1, dn1, sbet2, cbet2, dn2,
                                     lam12, slam12, clam12, &C1a, &C2a)
            sig12 = nvals.sig12
            salp1 = nvals.salp1
            calp1 = nvals.calp1

            if sig12 >= 0 {
                salp2 = nvals.salp2
                calp2 = nvals.calp2
                let dnm = nvals.dnm
                s12x = sig12 * b * dnm
                m12x = GeoMath.sq(dnm) * b * JSMath.sin(sig12 / dnm)
                if outmask & M.GEODESICSCALE != 0 {
                    let c = JSMath.cos(sig12 / dnm)
                    vals.M12 = c; vals.M21 = c
                }
                vals.a12 = sig12 / GeoMath.degree
            } else {
                var numit = 0
                var salp1a = Geodesic.tiny, calp1a = 1.0, salp1b = Geodesic.tiny, calp1b = -1.0
                var tripn = false, tripb = false
                while true {
                    let lv = lambda12(sbet1, cbet1, dn1, sbet2, cbet2, dn2,
                                      salp1, calp1, slam12, clam12, numit < Geodesic.maxit1,
                                      &C1a, &C2a, &C3a)
                    let v = lv.lam12
                    salp2 = lv.salp2
                    calp2 = lv.calp2
                    sig12 = lv.sig12
                    ssig1 = lv.ssig1
                    csig1 = lv.csig1
                    ssig2 = lv.ssig2
                    csig2 = lv.csig2
                    eps = lv.eps
                    let dv = lv.dlam12

                    if tripb || !(Swift.abs(v) >= (tripn ? 8 : 1) * Geodesic.tol0) ||
                        numit == Geodesic.maxit2 {
                        break
                    }
                    if v > 0 && (numit < Geodesic.maxit1 || calp1 / salp1 > calp1b / salp1b) {
                        salp1b = salp1; calp1b = calp1
                    } else if v < 0 &&
                                (numit < Geodesic.maxit1 || calp1 / salp1 < calp1a / salp1a) {
                        salp1a = salp1; calp1a = calp1
                    }
                    var continued = false
                    if numit < Geodesic.maxit1 && dv > 0 {
                        let dalp1 = -v / dv
                        if Swift.abs(dalp1) < Double.pi {
                            let sdalp1 = JSMath.sin(dalp1), cdalp1 = JSMath.cos(dalp1)
                            let nsalp1 = salp1 * cdalp1 + calp1 * sdalp1
                            if nsalp1 > 0 {
                                calp1 = calp1 * cdalp1 - salp1 * sdalp1
                                salp1 = nsalp1
                                t = GeoMath.hypot(salp1, calp1); salp1 /= t; calp1 /= t
                                tripn = Swift.abs(v) <= 16 * Geodesic.tol0
                                continued = true
                            }
                        }
                    }
                    if !continued {
                        salp1 = (salp1a + salp1b) / 2
                        calp1 = (calp1a + calp1b) / 2
                        t = GeoMath.hypot(salp1, calp1); salp1 /= t; calp1 /= t
                        tripn = false
                        tripb = (Swift.abs(salp1a - salp1) + (calp1a - calp1) < Geodesic.tolb ||
                                 Swift.abs(salp1 - salp1b) + (calp1 - calp1b) < Geodesic.tolb)
                    }
                    numit += 1
                }
                let lengthmask = outmask |
                    (outmask & (M.REDUCEDLENGTH | M.GEODESICSCALE) != 0 ? M.DISTANCE : M.NONE)
                let lv = lengths(eps, sig12,
                                 ssig1, csig1, dn1, ssig2, csig2, dn2,
                                 cbet1, cbet2,
                                 lengthmask, &C1a, &C2a)
                s12x = lv.s12b
                m12x = lv.m12b
                if outmask & M.GEODESICSCALE != 0 {
                    vals.M12 = lv.M12
                    vals.M21 = lv.M21
                }
                m12x *= b
                s12x *= b
                vals.a12 = sig12 / GeoMath.degree
            }
        }

        if outmask & M.DISTANCE != 0 {
            vals.s12 = 0 + s12x  // Convert -0 to 0
        }
        if outmask & M.REDUCEDLENGTH != 0 {
            vals.m12 = 0 + m12x  // Convert -0 to 0
        }
        // (AREA / S12 not ported.)

        if swapp < 0 {
            swap(&salp1, &salp2)
            swap(&calp1, &calp2)
            if outmask & M.GEODESICSCALE != 0 {
                swap(&vals.M12, &vals.M21)
            }
        }

        salp1 *= swapp * lonsign; calp1 *= swapp * latsign
        salp2 *= swapp * lonsign; calp2 *= swapp * latsign

        return (vals, salp1, calp1, salp2, calp2)
    }

    /// Solve the inverse geodesic problem (`Geodesic.Inverse` with the
    /// default STANDARD outmask).
    public func inverse(lat1: Double, lon1: Double, lat2: Double, lon2: Double) -> GeodesicInverseResult {
        typealias M = GeodesicMask
        // if (!outmask) outmask = STANDARD; outmask &= OUT_MASK
        let outmask = M.STANDARD & M.OUT_MASK
        let r = inverseInt(lat1, lon1, lat2, lon2, outmask)
        var azi1 = Double.nan, azi2 = Double.nan
        if outmask & M.AZIMUTH != 0 {
            azi1 = GeoMath.atan2d(r.salp1, r.calp1)
            azi2 = GeoMath.atan2d(r.salp2, r.calp2)
        }
        let v = r.vals
        return GeodesicInverseResult(lat1: v.lat1, lon1: v.lon1, lat2: v.lat2, lon2: v.lon2,
                                     s12: v.s12, azi1: azi1, azi2: azi2, a12: v.a12)
    }

    /// Solve the direct geodesic problem (`Geodesic.Direct` with the default
    /// STANDARD outmask).
    public func direct(lat1: Double, lon1: Double, azi1: Double, s12: Double) -> GeodesicDirectResult {
        typealias M = GeodesicMask
        // GenDirect: outmask = STANDARD; if (!arcmode) outmask |= DISTANCE_IN
        let outmask = M.STANDARD | M.DISTANCE_IN
        let line = GeodesicLine(self, lat1, lon1, azi1, outmask)
        let p = line.genPosition(false, s12, outmask)
        return GeodesicDirectResult(lat1: p.lat1, lon1: p.lon1, azi1: p.azi1, s12: p.s12,
                                    lat2: p.lat2, lon2: p.lon2, azi2: p.azi2, a12: p.a12)
    }
}
