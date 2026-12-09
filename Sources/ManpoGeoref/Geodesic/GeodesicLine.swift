/*
 * GeodesicLine.swift
 * Swift port of GeodesicLine.js from geographiclib-geodesic 2.1.1
 * (Transcription of GeodesicLine.[ch]pp into JavaScript).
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
 * Only what Geodesic.Direct needs is ported (constructor + GenPosition, with
 * the reduced length / geodesic scale outputs; area is not ported).
 */

/// Port of `geodesic.GeodesicLine.GeodesicLine` (internal; used by
/// `Geodesic.direct`).
struct GeodesicLine {
    let a: Double
    let f: Double
    let b: Double
    let c2: Double
    let f1: Double
    let caps: Int

    let lat1: Double
    let lon1: Double
    let azi1: Double
    let salp1: Double
    let calp1: Double

    let dn1: Double
    let salp0: Double
    let calp0: Double
    let ssig1: Double
    let csig1: Double
    let somg1: Double
    let comg1: Double
    let k2: Double

    var A1m1 = Double.nan
    var C1a: [Double] = []
    var B11 = Double.nan
    var stau1 = Double.nan
    var ctau1 = Double.nan
    var C1pa: [Double] = []
    var A2m1 = Double.nan
    var C2a: [Double] = []
    var B21 = Double.nan
    var C3a: [Double] = []
    var A3c = Double.nan
    var B31 = Double.nan

    init(_ geod: Geodesic, _ lat1: Double, _ lon1: Double, _ azi1: Double, _ capsIn: Int) {
        typealias M = GeodesicMask
        let caps = capsIn == 0 ? M.STANDARD | M.DISTANCE_IN : capsIn

        self.a = geod.a
        self.f = geod.f
        self.b = geod.b
        self.c2 = geod.c2
        self.f1 = geod.f1
        self.caps = caps | M.LATITUDE | M.AZIMUTH | M.LONG_UNROLL

        self.lat1 = GeoMath.latFix(lat1)
        self.lon1 = lon1
        self.azi1 = GeoMath.angNormalize(azi1)
        var t = GeoMath.sincosd(GeoMath.angRound(self.azi1))
        self.salp1 = t.s; self.calp1 = t.c
        t = GeoMath.sincosd(GeoMath.angRound(self.lat1))
        var sbet1 = f1 * t.s, cbet1 = t.c
        let h = GeoMath.hypot(sbet1, cbet1); sbet1 /= h; cbet1 /= h
        cbet1 = JSNum.max(Geodesic.tiny, cbet1)
        self.dn1 = JSMath.sqrt(1 + geod.ep2 * GeoMath.sq(sbet1))

        self.salp0 = salp1 * cbet1
        self.calp0 = GeoMath.hypot(calp1, salp1 * sbet1)
        var ssig1 = sbet1
        self.somg1 = salp0 * sbet1
        var csig1 = sbet1 != 0 || calp1 != 0 ? cbet1 * calp1 : 1
        self.comg1 = csig1
        let h2 = GeoMath.hypot(ssig1, csig1)
        ssig1 /= h2; csig1 /= h2
        self.ssig1 = ssig1
        self.csig1 = csig1

        self.k2 = GeoMath.sq(calp0) * geod.ep2
        let eps = k2 / (2 * (1 + JSMath.sqrt(1 + k2)) + k2)

        if self.caps & M.CAP_C1 != 0 {
            A1m1 = Geodesic.A1m1f(eps)
            C1a = [Double](repeating: .nan, count: Geodesic.nC1 + 1)
            Geodesic.C1f(eps, &C1a)
            B11 = Geodesic.sinCosSeries(true, ssig1, csig1, C1a)
            let s = JSMath.sin(B11), c = JSMath.cos(B11)
            stau1 = ssig1 * c + csig1 * s
            ctau1 = csig1 * c - ssig1 * s
        }

        if self.caps & M.CAP_C1p != 0 {
            C1pa = [Double](repeating: .nan, count: Geodesic.nC1p + 1)
            Geodesic.C1pf(eps, &C1pa)
        }

        if self.caps & M.CAP_C2 != 0 {
            A2m1 = Geodesic.A2m1f(eps)
            C2a = [Double](repeating: .nan, count: Geodesic.nC2 + 1)
            Geodesic.C2f(eps, &C2a)
            B21 = Geodesic.sinCosSeries(true, ssig1, csig1, C2a)
        }

        if self.caps & M.CAP_C3 != 0 {
            C3a = [Double](repeating: .nan, count: Geodesic.nC3)
            geod.C3f(eps, &C3a)
            A3c = -f * salp0 * geod.A3f(eps)
            B31 = Geodesic.sinCosSeries(true, ssig1, csig1, C3a)
        }
        // CAP_C4 (area) not ported.
    }

    /// The JS `vals` object of GenPosition; NaN stands for an absent key.
    struct Position {
        var lat1 = Double.nan
        var lon1 = Double.nan
        var azi1 = Double.nan
        var s12 = Double.nan
        var a12 = Double.nan
        var lat2 = Double.nan
        var lon2 = Double.nan
        var azi2 = Double.nan
        var m12 = Double.nan
        var M12 = Double.nan
        var M21 = Double.nan
    }

    func genPosition(_ arcmode: Bool, _ s12_a12: Double, _ outmaskIn: Int) -> Position {
        typealias M = GeodesicMask
        var vals = Position()
        var outmask = outmaskIn
        if outmask == 0 {
            outmask = M.STANDARD
        } else if outmask == M.LONG_UNROLL {
            outmask |= M.STANDARD
        }
        outmask &= caps & M.OUT_MASK
        vals.lat1 = lat1; vals.azi1 = azi1
        vals.lon1 = outmask & M.LONG_UNROLL != 0 ? lon1 : GeoMath.angNormalize(lon1)
        if arcmode {
            vals.a12 = s12_a12
        } else {
            vals.s12 = s12_a12
        }
        if !(arcmode || (caps & M.DISTANCE_IN & M.OUT_MASK) != 0) {
            vals.a12 = .nan
            return vals
        }

        var B12 = 0.0, AB1 = 0.0
        var sig12: Double, ssig12: Double, csig12: Double
        var ssig2: Double, csig2: Double
        if arcmode {
            sig12 = s12_a12 * GeoMath.degree
            let t = GeoMath.sincosd(s12_a12); ssig12 = t.s; csig12 = t.c
        } else {
            let tau12 = s12_a12 / (b * (1 + A1m1))
            let s = JSMath.sin(tau12)
            let c = JSMath.cos(tau12)
            B12 = -Geodesic.sinCosSeries(true,
                                         stau1 * c + ctau1 * s,
                                         ctau1 * c - stau1 * s,
                                         C1pa)
            sig12 = tau12 - (B12 - B11)
            ssig12 = JSMath.sin(sig12); csig12 = JSMath.cos(sig12)
            if Swift.abs(f) > 0.01 {
                ssig2 = ssig1 * csig12 + csig1 * ssig12
                csig2 = csig1 * csig12 - ssig1 * ssig12
                B12 = Geodesic.sinCosSeries(true, ssig2, csig2, C1a)
                let serr = (1 + A1m1) * (sig12 + (B12 - B11)) - s12_a12 / b
                sig12 = sig12 - serr / JSMath.sqrt(1 + k2 * GeoMath.sq(ssig2))
                ssig12 = JSMath.sin(sig12); csig12 = JSMath.cos(sig12)
            }
        }

        ssig2 = ssig1 * csig12 + csig1 * ssig12
        csig2 = csig1 * csig12 - ssig1 * ssig12
        let dn2 = JSMath.sqrt(1 + k2 * GeoMath.sq(ssig2))
        if outmask & (M.DISTANCE | M.REDUCEDLENGTH | M.GEODESICSCALE) != 0 {
            if arcmode || Swift.abs(f) > 0.01 {
                B12 = Geodesic.sinCosSeries(true, ssig2, csig2, C1a)
            }
            AB1 = (1 + A1m1) * (B12 - B11)
        }
        let sbet2 = calp0 * ssig2
        var cbet2 = GeoMath.hypot(salp0, calp0 * csig2)
        if cbet2 == 0 {
            cbet2 = Geodesic.tiny
            csig2 = Geodesic.tiny
        }
        let salp2 = salp0, calp2 = calp0 * csig2

        if arcmode && (outmask & M.DISTANCE) != 0 {
            vals.s12 = b * ((1 + A1m1) * sig12 + AB1)
        }

        if outmask & M.LONGITUDE != 0 {
            let somg2 = salp0 * ssig2, comg2 = csig2
            let E = GeoMath.copysign(1, salp0)
            let omg12 = outmask & M.LONG_UNROLL != 0 ?
                E * (sig12 -
                     (JSMath.atan2(ssig2, csig2) -
                      JSMath.atan2(ssig1, csig1)) +
                     (JSMath.atan2(E * somg2, comg2) -
                      JSMath.atan2(E * somg1, comg1))) :
                JSMath.atan2(somg2 * comg1 - comg2 * somg1,
                             comg2 * comg1 + somg2 * somg1)
            let lam12 = omg12 + A3c *
                (sig12 + (Geodesic.sinCosSeries(true, ssig2, csig2, C3a) - B31))
            let lon12 = lam12 / GeoMath.degree
            vals.lon2 = outmask & M.LONG_UNROLL != 0 ? lon1 + lon12 :
                GeoMath.angNormalize(GeoMath.angNormalize(lon1) + GeoMath.angNormalize(lon12))
        }

        if outmask & M.LATITUDE != 0 {
            vals.lat2 = GeoMath.atan2d(sbet2, f1 * cbet2)
        }

        if outmask & M.AZIMUTH != 0 {
            vals.azi2 = GeoMath.atan2d(salp2, calp2)
        }

        if outmask & (M.REDUCEDLENGTH | M.GEODESICSCALE) != 0 {
            let B22 = Geodesic.sinCosSeries(true, ssig2, csig2, C2a)
            let AB2 = (1 + A2m1) * (B22 - B21)
            let J12 = (A1m1 - A2m1) * sig12 + (AB1 - AB2)
            if outmask & M.REDUCEDLENGTH != 0 {
                vals.m12 = b * ((dn2 * (csig1 * ssig2) -
                                 dn1 * (ssig1 * csig2)) -
                                csig1 * csig2 * J12)
            }
            if outmask & M.GEODESICSCALE != 0 {
                let t = k2 * (ssig2 - ssig1) * (ssig2 + ssig1) / (dn1 + dn2)
                vals.M12 = csig12 + (t * ssig2 - csig2 * J12) * ssig1 / dn1
                vals.M21 = csig12 - (t * ssig1 - csig1 * J12) * ssig2 / dn2
            }
        }
        // (AREA / S12 not ported.)

        if !arcmode {
            vals.a12 = sig12 / GeoMath.degree
        }
        return vals
    }
}
