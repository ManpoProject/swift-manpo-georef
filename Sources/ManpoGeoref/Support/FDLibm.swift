// The following is adapted from fdlibm (http://www.netlib.org/fdlibm).
//
// ====================================================
// Copyright (C) 1993 by Sun Microsystems, Inc. All rights reserved.
//
// Developed at SunSoft, a Sun Microsystems, Inc. business.
// Permission to use, copy, modify, and distribute this
// software is freely granted, provided that this notice
// is preserved.
// ====================================================
//
// The original source code covered by the above license above has been
// modified significantly by Google Inc.
// Copyright 2016 the V8 project authors. All rights reserved.
//
// V8 is distributed under the BSD 3-Clause license
// (https://chromium.googlesource.com/v8/v8/+/refs/heads/main/LICENSE).
//
// Swift port of V8 12.4 `src/base/ieee754.cc` (the functions behind JavaScript's
// `Math.sin/cos/tan/asin/acos/atan/atan2/atanh/log/log1p/cbrt/pow`). The port is
// literal: same constants (bit patterns), same operation order and the same 32-bit
// integer semantics as the C code, so that results match V8 bit for bit. Swift never
// contracts `a * b + c` into a fused multiply-add, which matches V8's build; do not
// introduce `fma` / `addingProduct` here.

/// fdlibm as ported by V8 (`v8::base::ieee754`). Use `JSMath` from call sites.
internal enum FDLibm {
    // MARK: - Word access (EXTRACT_WORDS, GET_HIGH_WORD, ... macros)

    /// High 32 bits as C `int32_t`.
    @inline(__always) static func highWord(_ d: Double) -> Int32 {
        Int32(truncatingIfNeeded: d.bitPattern >> 32)
    }

    /// High 32 bits as C `uint32_t`.
    @inline(__always) static func highWordU(_ d: Double) -> UInt32 {
        UInt32(truncatingIfNeeded: d.bitPattern >> 32)
    }

    /// Low 32 bits as C `uint32_t`.
    @inline(__always) static func lowWord(_ d: Double) -> UInt32 {
        UInt32(truncatingIfNeeded: d.bitPattern)
    }

    @inline(__always) static func insertWords(_ hi: Int32, _ lo: UInt32) -> Double {
        insertWords(UInt32(bitPattern: hi), lo)
    }

    @inline(__always) static func insertWords(_ hi: UInt32, _ lo: UInt32) -> Double {
        Double(bitPattern: (UInt64(hi) << 32) | UInt64(lo))
    }

    @inline(__always) static func setHighWord(_ d: Double, _ v: Int32) -> Double {
        Double(bitPattern: (d.bitPattern & 0x0000_0000_FFFF_FFFF) | (UInt64(UInt32(bitPattern: v)) << 32))
    }

    @inline(__always) static func setLowWord(_ d: Double, _ v: UInt32) -> Double {
        Double(bitPattern: (d.bitPattern & 0xFFFF_FFFF_0000_0000) | UInt64(v))
    }

    // MARK: - scalbn / floor (C library helpers used by fdlibm)

    /// `scalbn(x, n)`: x * 2^n, correctly rounded (port of fdlibm `s_scalbn.c`), so the
    /// result does not depend on the platform libm.
    static func scalbn(_ xIn: Double, _ nIn: Int32) -> Double {
        let two54 = Double(bitPattern: 0x4350_0000_0000_0000) // 1.80143985094819840000e+16
        let twom54 = Double(bitPattern: 0x3C90_0000_0000_0000) // 5.55111512312578270212e-17
        let huge = 1.0e+300
        let tiny = 1.0e-300
        var x = xIn
        let n = Int(nIn)
        var hx = highWord(x)
        let lx = lowWord(x)
        var k = Int((hx & 0x7FF0_0000) >> 20) // extract exponent
        if k == 0 { // 0 or subnormal x
            if ((hx & 0x7FFF_FFFF) | Int32(bitPattern: lx)) == 0 { return x } // +-0
            x *= two54
            hx = highWord(x)
            k = Int((hx & 0x7FF0_0000) >> 20) - 54
            if n < -50000 { return tiny * x } // underflow
        }
        if k == 0x7FF { return x + x } // NaN or Inf
        k = k + n
        if k > 0x7FE { return huge * copysign(huge, x) } // overflow
        if k > 0 { // normal result
            return setHighWord(x, (hx & Int32(bitPattern: 0x800F_FFFF)) | Int32(k << 20))
        }
        if k <= -54 {
            if n > 50000 { return huge * copysign(huge, x) } // overflow
            return tiny * copysign(tiny, x) // underflow
        }
        k += 54 // subnormal result
        x = setHighWord(x, (hx & Int32(bitPattern: 0x800F_FFFF)) | Int32(k << 20))
        return x * twom54
    }

    @inline(__always) private static func copysign(_ x: Double, _ y: Double) -> Double {
        Double(bitPattern: (x.bitPattern & 0x7FFF_FFFF_FFFF_FFFF) | (y.bitPattern & 0x8000_0000_0000_0000))
    }

    @inline(__always) private static func fabs(_ x: Double) -> Double {
        Double(bitPattern: x.bitPattern & 0x7FFF_FFFF_FFFF_FFFF)
    }

    @inline(__always) private static func sqrt(_ x: Double) -> Double { x.squareRoot() }

    // MARK: - __ieee754_rem_pio2

    /// Table of constants for 2/pi, 396 Hex digits (476 decimal) of 2/pi
    private static let twoOverPi: [Int32] = [
        0xA2F983, 0x6E4E44, 0x1529FC, 0x2757D1, 0xF534DD, 0xC0DB62, 0x95993C,
        0x439041, 0xFE5163, 0xABDEBB, 0xC561B7, 0x246E3A, 0x424DD2, 0xE00649,
        0x2EEA09, 0xD1921C, 0xFE1DEB, 0x1CB129, 0xA73EE8, 0x8235F5, 0x2EBB44,
        0x84E99C, 0x7026B4, 0x5F7E41, 0x3991D6, 0x398353, 0x39F49C, 0x845F8B,
        0xBDF928, 0x3B1FF8, 0x97FFDE, 0x05980F, 0xEF2F11, 0x8B5A0A, 0x6D1F6D,
        0x367ECF, 0x27CB09, 0xB74F46, 0x3F669E, 0x5FEA2D, 0x7527BA, 0xC7EBE5,
        0xF17B3D, 0x0739F7, 0x8A5292, 0xEA6BFB, 0x5FB11F, 0x8D5D08, 0x560330,
        0x46FC7B, 0x6BABF0, 0xCFBC20, 0x9AF436, 0x1DA9E3, 0x91615E, 0xE61B08,
        0x659985, 0x5F14A0, 0x68408D, 0xFFD880, 0x4D7327, 0x310606, 0x1556CA,
        0x73A8C9, 0x60E27B, 0xC08C6B,
    ]

    private static let npio2HW: [Int32] = [
        0x3FF921FB, 0x400921FB, 0x4012D97C, 0x401921FB, 0x401F6A7A, 0x4022D97C,
        0x4025FDBB, 0x402921FB, 0x402C463A, 0x402F6A7A, 0x4031475C, 0x4032D97C,
        0x40346B9C, 0x4035FDBB, 0x40378FDB, 0x403921FB, 0x403AB41B, 0x403C463A,
        0x403DD85A, 0x403F6A7A, 0x40407E4C, 0x4041475C, 0x4042106C, 0x4042D97C,
        0x4043A28C, 0x40446B9C, 0x404534AC, 0x4045FDBB, 0x4046C6CB, 0x40478FDB,
        0x404858EB, 0x404921FB,
    ]

    /// Returns the remainder of x rem pi/2 in (y0, y1) and the quadrant n.
    static func remPio2(_ x: Double) -> (n: Int32, y0: Double, y1: Double) {
        let zero = 0.0
        let half = Double(bitPattern: 0x3FE0_0000_0000_0000) // 5.00000000000000000000e-01
        let two24 = Double(bitPattern: 0x4170_0000_0000_0000) // 1.67772160000000000000e+07
        let invpio2 = Double(bitPattern: 0x3FE4_5F30_6DC9_C883) // 6.36619772367581382433e-01
        let pio2_1 = Double(bitPattern: 0x3FF9_21FB_5440_0000) // 1.57079632673412561417e+00
        let pio2_1t = Double(bitPattern: 0x3DD0_B461_1A62_6331) // 6.07710050650619224932e-11
        let pio2_2 = Double(bitPattern: 0x3DD0_B461_1A60_0000) // 6.07710050630396597660e-11
        let pio2_2t = Double(bitPattern: 0x3BA3_198A_2E03_7073) // 2.02226624879595063154e-21
        let pio2_3 = Double(bitPattern: 0x3BA3_198A_2E00_0000) // 2.02226624871116645580e-21
        let pio2_3t = Double(bitPattern: 0x397B_839A_2520_49C1) // 8.47842766036889956997e-32

        var z = 0.0, w: Double, t: Double, r: Double, fn: Double
        var y0: Double, y1: Double
        var i: Int32, j: Int32, n: Int32

        let hx = highWord(x)
        let ix = hx & 0x7FFF_FFFF
        if ix <= 0x3FE9_21FB { // |x| ~<= pi/4, no need for reduction
            return (0, x, 0)
        }
        if ix < 0x4002_D97C { // |x| < 3pi/4, special case with n=+-1
            if hx > 0 {
                z = x - pio2_1
                if ix != 0x3FF9_21FB { // 33+53 bit pi is good enough
                    y0 = z - pio2_1t
                    y1 = (z - y0) - pio2_1t
                } else { // near pi/2, use 33+33+53 bit pi
                    z -= pio2_2
                    y0 = z - pio2_2t
                    y1 = (z - y0) - pio2_2t
                }
                return (1, y0, y1)
            } else { // negative x
                z = x + pio2_1
                if ix != 0x3FF9_21FB {
                    y0 = z + pio2_1t
                    y1 = (z - y0) + pio2_1t
                } else {
                    z += pio2_2
                    y0 = z + pio2_2t
                    y1 = (z - y0) + pio2_2t
                }
                return (-1, y0, y1)
            }
        }
        if ix <= 0x4139_21FB { // |x| ~<= 2^19*(pi/2), medium size
            t = fabs(x)
            n = Int32(t * invpio2 + half)
            fn = Double(n)
            r = t - fn * pio2_1
            w = fn * pio2_1t // 1st round good to 85 bit
            if n < 32 && ix != npio2HW[Int(n) - 1] {
                y0 = r - w // quick check no cancellation
            } else {
                var high: UInt32
                j = ix >> 20
                y0 = r - w
                high = highWordU(y0)
                i = j &- Int32(bitPattern: (high >> 20) & 0x7FF)
                if i > 16 { // 2nd iteration needed, good to 118
                    t = r
                    w = fn * pio2_2
                    r = t - w
                    w = fn * pio2_2t - ((t - r) - w)
                    y0 = r - w
                    high = highWordU(y0)
                    i = j &- Int32(bitPattern: (high >> 20) & 0x7FF)
                    if i > 49 { // 3rd iteration need, 151 bits acc
                        t = r // will cover all possible cases
                        w = fn * pio2_3
                        r = t - w
                        w = fn * pio2_3t - ((t - r) - w)
                        y0 = r - w
                    }
                }
            }
            y1 = (r - y0) - w
            if hx < 0 {
                return (-n, -y0, -y1)
            } else {
                return (n, y0, y1)
            }
        }
        // all other (large) arguments
        if ix >= 0x7FF0_0000 { // x is inf or NaN
            let v = x - x
            return (0, v, v)
        }
        // set z = scalbn(|x|,ilogb(x)-23)
        let low = lowWord(x)
        z = setLowWord(z, low)
        let e0 = (ix >> 20) &- 1046 // e0 = ilogb(z)-23;
        z = setHighWord(z, ix &- Int32(bitPattern: UInt32(bitPattern: e0) << 20))
        var tx: [Double] = [0, 0, 0]
        for k in 0..<2 {
            tx[k] = Double(Int32(z))
            z = (z - tx[k]) * two24
        }
        tx[2] = z
        var nx: Int32 = 3
        while tx[Int(nx) - 1] == zero { nx -= 1 } // skip zero term
        var y: [Double] = [0, 0]
        n = kernelRemPio2(tx, &y, e0, nx, 2, twoOverPi)
        if hx < 0 {
            return (-n, -y[0], -y[1])
        }
        return (n, y[0], y[1])
    }

    // MARK: - __kernel_cos

    static func kernelCos(_ x: Double, _ y: Double) -> Double {
        let one = Double(bitPattern: 0x3FF0_0000_0000_0000) // 1.00000000000000000000e+00
        let C1 = Double(bitPattern: 0x3FA5_5555_5555_554C) // 4.16666666666666019037e-02
        let C2 = Double(bitPattern: 0xBF56_C16C_16C1_5177) // -1.38888888888741095749e-03
        let C3 = Double(bitPattern: 0x3EFA_01A0_19CB_1590) // 2.48015872894767294178e-05
        let C4 = Double(bitPattern: 0xBE92_7E4F_809C_52AD) // -2.75573143513906633035e-07
        let C5 = Double(bitPattern: 0x3E21_EE9E_BDB4_B1C4) // 2.08757232129817482790e-09
        let C6 = Double(bitPattern: 0xBDA8_FAE9_BE88_38D4) // -1.13596475577881948265e-11

        let a: Double, iz: Double, z: Double, r: Double, qx: Double
        let ix = highWord(x) & 0x7FFF_FFFF // ix = |x|'s high word
        if ix < 0x3E40_0000 { // if x < 2**27
            if Int32(x) == 0 { return one } // generate inexact
        }
        z = x * x
        r = z * (C1 + z * (C2 + z * (C3 + z * (C4 + z * (C5 + z * C6)))))
        if ix < 0x3FD3_3333 { // if |x| < 0.3
            return one - (0.5 * z - (z * r - x * y))
        } else {
            if ix > 0x3FE9_0000 { // x > 0.78125
                qx = 0.28125
            } else {
                qx = insertWords(ix &- 0x0020_0000, 0) // x/4
            }
            iz = 0.5 * z - qx
            a = one - qx
            return a - (iz - (z * r - x * y))
        }
    }

    // MARK: - __kernel_rem_pio2

    private static let initJK: [Int32] = [2, 3, 4, 6] // initial value for jk

    private static let PIo2: [Double] = [
        Double(bitPattern: 0x3FF9_21FB_4000_0000), // 1.57079625129699707031e+00
        Double(bitPattern: 0x3E74_442D_0000_0000), // 7.54978941586159635335e-08
        Double(bitPattern: 0x3CF8_4698_8000_0000), // 5.39030252995776476554e-15
        Double(bitPattern: 0x3B78_CC51_6000_0000), // 3.28200341580791294123e-22
        Double(bitPattern: 0x39F0_1B83_8000_0000), // 1.27065575308067607349e-29
        Double(bitPattern: 0x387A_2520_4000_0000), // 1.22933308981111328932e-36
        Double(bitPattern: 0x36E3_8222_8000_0000), // 2.73370053816464559624e-44
        Double(bitPattern: 0x3569_F31D_0000_0000), // 2.16741683877804819444e-51
    ]

    static func kernelRemPio2(
        _ x: [Double], _ y: inout [Double], _ e0: Int32, _ nx: Int32, _ prec: Int32,
        _ ipio2: [Int32]
    ) -> Int32 {
        let zero = 0.0
        let one = 1.0
        let two24 = Double(bitPattern: 0x4170_0000_0000_0000) // 1.67772160000000000000e+07
        let twon24 = Double(bitPattern: 0x3E70_0000_0000_0000) // 5.96046447753906250000e-08

        var jz: Int32, jx: Int32, jv: Int32, jp: Int32, jk: Int32, carry: Int32, n: Int32
        var i: Int32, j: Int32, k: Int32, m: Int32, q0: Int32, ih: Int32
        var iq = [Int32](repeating: 0, count: 20)
        var z: Double, fw: Double
        var f = [Double](repeating: 0, count: 20)
        var fq = [Double](repeating: 0, count: 20)
        var q = [Double](repeating: 0, count: 20)

        // initialize jk
        jk = initJK[Int(prec)]
        jp = jk

        // determine jx,jv,q0, note that 3>q0
        jx = nx - 1
        jv = (e0 - 3) / 24
        if jv < 0 { jv = 0 }
        q0 = e0 - 24 * (jv + 1)

        // set up f[0] to f[jx+jk] where f[jx+jk] = ipio2[jv+jk]
        j = jv - jx
        m = jx + jk
        i = 0
        while i <= m {
            f[Int(i)] = (j < 0) ? zero : Double(ipio2[Int(j)])
            i += 1; j += 1
        }

        // compute q[0],q[1],...q[jk]
        i = 0
        while i <= jk {
            j = 0; fw = 0.0
            while j <= jx {
                fw += x[Int(j)] * f[Int(jx + i - j)]
                j += 1
            }
            q[Int(i)] = fw
            i += 1
        }

        jz = jk
        while true { // recompute:
            // distill q[] into iq[] reversingly
            i = 0; j = jz; z = q[Int(jz)]
            while j > 0 {
                fw = Double(Int32(twon24 * z))
                iq[Int(i)] = Int32(z - two24 * fw)
                z = q[Int(j) - 1] + fw
                i += 1; j -= 1
            }

            // compute n
            z = scalbn(z, q0) // actual value of z
            z -= 8.0 * (z * 0.125).rounded(.down) // trim off integer >= 8
            n = Int32(z)
            z -= Double(n)
            ih = 0
            if q0 > 0 { // need iq[jz-1] to determine n
                i = (iq[Int(jz) - 1] >> (24 - q0))
                n += i
                iq[Int(jz) - 1] -= i << (24 - q0)
                ih = iq[Int(jz) - 1] >> (23 - q0)
            } else if q0 == 0 {
                ih = iq[Int(jz) - 1] >> 23
            } else if z >= 0.5 {
                ih = 2
            }

            if ih > 0 { // q > 0.5
                n += 1
                carry = 0
                i = 0
                while i < jz { // compute 1-q
                    j = iq[Int(i)]
                    if carry == 0 {
                        if j != 0 {
                            carry = 1
                            iq[Int(i)] = 0x100_0000 - j
                        }
                    } else {
                        iq[Int(i)] = 0xFF_FFFF - j
                    }
                    i += 1
                }
                if q0 > 0 { // rare case: chance is 1 in 12
                    switch q0 {
                    case 1: iq[Int(jz) - 1] &= 0x7F_FFFF
                    case 2: iq[Int(jz) - 1] &= 0x3F_FFFF
                    default: break
                    }
                }
                if ih == 2 {
                    z = one - z
                    if carry != 0 { z -= scalbn(one, q0) }
                }
            }

            // check if recomputation is needed
            if z == zero {
                j = 0
                i = jz - 1
                while i >= jk { j |= iq[Int(i)]; i -= 1 }
                if j == 0 { // need recomputation
                    k = 1
                    while jk >= k && iq[Int(jk - k)] == 0 { k += 1 } // k = no. of terms needed

                    i = jz + 1
                    while i <= jz + k { // add q[jz+1] to q[jz+k]
                        f[Int(jx + i)] = Double(ipio2[Int(jv + i)])
                        j = 0; fw = 0.0
                        while j <= jx {
                            fw += x[Int(j)] * f[Int(jx + i - j)]
                            j += 1
                        }
                        q[Int(i)] = fw
                        i += 1
                    }
                    jz += k
                    continue // goto recompute
                }
            }
            break
        }

        // chop off zero terms
        if z == 0.0 {
            jz -= 1
            q0 -= 24
            while iq[Int(jz)] == 0 {
                jz -= 1
                q0 -= 24
            }
        } else { // break z into 24-bit if necessary
            z = scalbn(z, -q0)
            if z >= two24 {
                fw = Double(Int32(twon24 * z))
                iq[Int(jz)] = Int32(z - two24 * fw)
                jz += 1
                q0 += 24
                iq[Int(jz)] = Int32(fw)
            } else {
                iq[Int(jz)] = Int32(z)
            }
        }

        // convert integer "bit" chunk to floating-point value
        fw = scalbn(one, q0)
        i = jz
        while i >= 0 {
            q[Int(i)] = fw * Double(iq[Int(i)])
            fw *= twon24
            i -= 1
        }

        // compute PIo2[0,...,jp]*q[jz,...,0]
        i = jz
        while i >= 0 {
            fw = 0.0; k = 0
            while k <= jp && k <= jz - i {
                fw += PIo2[Int(k)] * q[Int(i + k)]
                k += 1
            }
            fq[Int(jz - i)] = fw
            i -= 1
        }

        // compress fq[] into y[]
        switch prec {
        case 0:
            fw = 0.0
            i = jz
            while i >= 0 { fw += fq[Int(i)]; i -= 1 }
            y[0] = (ih == 0) ? fw : -fw
        case 1, 2:
            fw = 0.0
            i = jz
            while i >= 0 { fw += fq[Int(i)]; i -= 1 }
            y[0] = (ih == 0) ? fw : -fw
            fw = fq[0] - fw
            i = 1
            while i <= jz { fw += fq[Int(i)]; i += 1 }
            y[1] = (ih == 0) ? fw : -fw
        default: // case 3: painful (unused: V8 only calls with prec == 2)
            i = jz
            while i > 0 {
                fw = fq[Int(i) - 1] + fq[Int(i)]
                fq[Int(i)] += fq[Int(i) - 1] - fw
                fq[Int(i) - 1] = fw
                i -= 1
            }
            i = jz
            while i > 1 {
                fw = fq[Int(i) - 1] + fq[Int(i)]
                fq[Int(i)] += fq[Int(i) - 1] - fw
                fq[Int(i) - 1] = fw
                i -= 1
            }
            fw = 0.0
            i = jz
            while i >= 2 { fw += fq[Int(i)]; i -= 1 }
            if ih == 0 {
                y[0] = fq[0]; y[1] = fq[1]; y[2] = fw
            } else {
                y[0] = -fq[0]; y[1] = -fq[1]; y[2] = -fw
            }
        }
        return n & 7
    }

    // MARK: - __kernel_sin

    static func kernelSin(_ x: Double, _ y: Double, _ iy: Int32) -> Double {
        let half = Double(bitPattern: 0x3FE0_0000_0000_0000) // 5.00000000000000000000e-01
        let S1 = Double(bitPattern: 0xBFC5_5555_5555_5549) // -1.66666666666666324348e-01
        let S2 = Double(bitPattern: 0x3F81_1111_1110_F8A6) // 8.33333333332248946124e-03
        let S3 = Double(bitPattern: 0xBF2A_01A0_19C1_61D5) // -1.98412698298579493134e-04
        let S4 = Double(bitPattern: 0x3EC7_1DE3_57B1_FE7D) // 2.75573137070700676789e-06
        let S5 = Double(bitPattern: 0xBE5A_E5E6_8A2B_9CEB) // -2.50507602534068634195e-08
        let S6 = Double(bitPattern: 0x3DE5_D93A_5ACF_D57C) // 1.58969099521155010221e-10

        let ix = highWord(x) & 0x7FFF_FFFF // high word of x
        if ix < 0x3E40_0000 { // |x| < 2**-27
            if Int32(x) == 0 { return x } // generate inexact
        }
        let z = x * x
        let v = z * x
        let r = S2 + z * (S3 + z * (S4 + z * (S5 + z * S6)))
        if iy == 0 {
            return x + v * (S1 + z * r)
        } else {
            return x - ((z * (half * y - v * r) - y) - v * S1)
        }
    }

    // MARK: - __kernel_tan

    private static let T: [Double] = [
        Double(bitPattern: 0x3FD5_5555_5555_5563), // 3.33333333333334091986e-01
        Double(bitPattern: 0x3FC1_1111_1110_FE7A), // 1.33333333333201242699e-01
        Double(bitPattern: 0x3FAB_A1BA_1BB3_41FE), // 5.39682539762260521377e-02
        Double(bitPattern: 0x3F96_64F4_8406_D637), // 2.18694882948595424599e-02
        Double(bitPattern: 0x3F82_26E3_E96E_8493), // 8.86323982359930005737e-03
        Double(bitPattern: 0x3F6D_6D22_C956_0328), // 3.59207910759131235356e-03
        Double(bitPattern: 0x3F57_DBC8_FEE0_8315), // 1.45620945432529025516e-03
        Double(bitPattern: 0x3F43_44D8_F2F2_6501), // 5.88041240820264096874e-04
        Double(bitPattern: 0x3F30_26F7_1A8D_1068), // 2.46463134818469906812e-04
        Double(bitPattern: 0x3F14_7E88_A037_92A6), // 7.81794442939557092300e-05
        Double(bitPattern: 0x3F12_B80F_32F0_A7E9), // 7.14072491382608190305e-05
        Double(bitPattern: 0xBEF3_75CB_DB60_5373), // -1.85586374855275456654e-05
        Double(bitPattern: 0x3EFB_2A70_74BF_7AD4), // 2.59073051863633712884e-05
    ]

    static func kernelTan(_ xIn: Double, _ yIn: Double, _ iy: Int32) -> Double {
        let one = Double(bitPattern: 0x3FF0_0000_0000_0000) // 1.00000000000000000000e+00
        let pio4 = Double(bitPattern: 0x3FE9_21FB_5444_2D18) // 7.85398163397448278999e-01
        let pio4lo = Double(bitPattern: 0x3C81_A626_3314_5C07) // 3.06161699786838301793e-17

        var x = xIn, y = yIn
        var z: Double, r: Double, v: Double, w: Double, s: Double

        let hx = highWord(x) // high word of x
        let ix = hx & 0x7FFF_FFFF // high word of |x|
        if ix < 0x3E30_0000 { // x < 2**-28
            if Int32(x) == 0 { // generate inexact
                let low = lowWord(x)
                if ((UInt32(bitPattern: ix) | low) | UInt32(bitPattern: iy &+ 1)) == 0 {
                    return one / fabs(x)
                } else {
                    if iy == 1 {
                        return x
                    } else { // compute -1 / (x+y) carefully
                        w = x + y
                        z = setLowWord(w, 0)
                        v = y - (z - x)
                        let a = -one / w
                        let t = setLowWord(a, 0)
                        s = one + t * z
                        return t + a * (s + t * v)
                    }
                }
            }
        }
        if ix >= 0x3FE5_9428 { // |x| >= 0.6744
            if hx < 0 {
                x = -x
                y = -y
            }
            z = pio4 - x
            w = pio4lo - y
            x = z + w
            y = 0.0
        }
        z = x * x
        w = z * z
        // Break x^5*(T[1]+x^2*T[2]+...) into
        // x^5(T[1]+x^4*T[3]+...+x^20*T[11]) +
        // x^5(x^2*(T[2]+x^4*T[4]+...+x^22*[T12]))
        r = T[1] + w * (T[3] + w * (T[5] + w * (T[7] + w * (T[9] + w * T[11]))))
        v = z * (T[2] + w * (T[4] + w * (T[6] + w * (T[8] + w * (T[10] + w * T[12])))))
        s = z * x
        r = y + z * (s * (r + v) + y)
        r += T[0] * s
        w = x + r
        if ix >= 0x3FE5_9428 {
            v = Double(iy)
            return Double(1 - ((hx >> 30) & 2)) * (v - 2.0 * (x - (w * w / (w + v) - r)))
        }
        if iy == 1 {
            return w
        } else {
            // compute -1.0 / (x+r) accurately
            z = setLowWord(w, 0)
            v = r - (z - x) // z+v = r+x
            let a = -1.0 / w // a = -1.0/w
            let t = setLowWord(a, 0)
            s = 1.0 + t * z
            return t + a * (s + t * v)
        }
    }

    // MARK: - acos

    private static let pS0 = Double(bitPattern: 0x3FC5_5555_5555_5555) // 1.66666666666666657415e-01
    private static let pS1 = Double(bitPattern: 0xBFD4_D612_03EB_6F7D) // -3.25565818622400915405e-01
    private static let pS2 = Double(bitPattern: 0x3FC9_C155_0E88_4455) // 2.01212532134862925881e-01
    private static let pS3 = Double(bitPattern: 0xBFA4_8228_B568_8F3B) // -4.00555345006794114027e-02
    private static let pS4 = Double(bitPattern: 0x3F49_EFE0_7501_B288) // 7.91534994289814532176e-04
    private static let pS5 = Double(bitPattern: 0x3F02_3DE1_0DFD_F709) // 3.47933107596021167570e-05
    private static let qS1 = Double(bitPattern: 0xC003_3A27_1C8A_2D4B) // -2.40339491173441421878e+00
    private static let qS2 = Double(bitPattern: 0x4000_2AE5_9C59_8AC8) // 2.02094576023350569471e+00
    private static let qS3 = Double(bitPattern: 0xBFE6_066C_1B8D_0159) // -6.88283971605453293030e-01
    private static let qS4 = Double(bitPattern: 0x3FB3_B8C5_B12E_9282) // 7.70381505559019352791e-02

    static func acos(_ x: Double) -> Double {
        let one = Double(bitPattern: 0x3FF0_0000_0000_0000) // 1.00000000000000000000e+00
        let pi = Double(bitPattern: 0x4009_21FB_5444_2D18) // 3.14159265358979311600e+00
        let pio2_hi = Double(bitPattern: 0x3FF9_21FB_5444_2D18) // 1.57079632679489655800e+00
        let pio2_lo = Double(bitPattern: 0x3C91_A626_3314_5C07) // 6.12323399573676603587e-17

        let z: Double, p: Double, q: Double, r: Double, w: Double, s: Double, c: Double
        var df: Double
        let hx = highWord(x)
        let ix = hx & 0x7FFF_FFFF
        if ix >= 0x3FF0_0000 { // |x| >= 1
            let lx = lowWord(x)
            if (UInt32(bitPattern: ix &- 0x3FF0_0000) | lx) == 0 { // |x|==1
                if hx > 0 {
                    return 0.0 // acos(1) = 0
                } else {
                    return pi + 2.0 * pio2_lo // acos(-1)= pi
                }
            }
            return .nan // acos(|x|>1) is NaN
        }
        if ix < 0x3FE0_0000 { // |x| < 0.5
            if ix <= 0x3C60_0000 { return pio2_hi + pio2_lo } // if|x|<2**-57
            z = x * x
            p = z * (pS0 + z * (pS1 + z * (pS2 + z * (pS3 + z * (pS4 + z * pS5)))))
            q = one + z * (qS1 + z * (qS2 + z * (qS3 + z * qS4)))
            r = p / q
            return pio2_hi - (x - (pio2_lo - x * r))
        } else if hx < 0 { // x < -0.5
            z = (one + x) * 0.5
            p = z * (pS0 + z * (pS1 + z * (pS2 + z * (pS3 + z * (pS4 + z * pS5)))))
            q = one + z * (qS1 + z * (qS2 + z * (qS3 + z * qS4)))
            s = sqrt(z)
            r = p / q
            w = r * s - pio2_lo
            return pi - 2.0 * (s + w)
        } else { // x > 0.5
            z = (one - x) * 0.5
            s = sqrt(z)
            df = s
            df = setLowWord(df, 0)
            c = (z - df * df) / (s + df)
            p = z * (pS0 + z * (pS1 + z * (pS2 + z * (pS3 + z * (pS4 + z * pS5)))))
            q = one + z * (qS1 + z * (qS2 + z * (qS3 + z * qS4)))
            r = p / q
            w = r * s + c
            return 2.0 * (df + w)
        }
    }

    // MARK: - asin

    static func asin(_ x: Double) -> Double {
        let one = Double(bitPattern: 0x3FF0_0000_0000_0000) // 1.00000000000000000000e+00
        let huge = 1.000e+300
        let pio2_hi = Double(bitPattern: 0x3FF9_21FB_5444_2D18) // 1.57079632679489655800e+00
        let pio2_lo = Double(bitPattern: 0x3C91_A626_3314_5C07) // 6.12323399573676603587e-17
        let pio4_hi = Double(bitPattern: 0x3FE9_21FB_5444_2D18) // 7.85398163397448278999e-01

        var t: Double, w: Double, p: Double, q: Double
        let c: Double, r: Double, s: Double

        t = 0
        let hx = highWord(x)
        let ix = hx & 0x7FFF_FFFF
        if ix >= 0x3FF0_0000 { // |x|>= 1
            let lx = lowWord(x)
            if (UInt32(bitPattern: ix &- 0x3FF0_0000) | lx) == 0 { // asin(1)=+-pi/2 with inexact
                return x * pio2_hi + x * pio2_lo
            }
            return .nan // asin(|x|>1) is NaN
        } else if ix < 0x3FE0_0000 { // |x|<0.5
            if ix < 0x3E40_0000 { // if |x| < 2**-27
                if huge + x > one { return x } // return x with inexact if x!=0
            } else {
                t = x * x
            }
            p = t * (pS0 + t * (pS1 + t * (pS2 + t * (pS3 + t * (pS4 + t * pS5)))))
            q = one + t * (qS1 + t * (qS2 + t * (qS3 + t * qS4)))
            w = p / q
            return x + x * w
        }
        // 1> |x|>= 0.5
        w = one - fabs(x)
        t = w * 0.5
        p = t * (pS0 + t * (pS1 + t * (pS2 + t * (pS3 + t * (pS4 + t * pS5)))))
        q = one + t * (qS1 + t * (qS2 + t * (qS3 + t * qS4)))
        s = sqrt(t)
        if ix >= 0x3FEF_3333 { // if |x| > 0.975
            w = p / q
            t = pio2_hi - (2.0 * (s + s * w) - pio2_lo)
        } else {
            w = s
            w = setLowWord(w, 0)
            c = (t - w * w) / (s + w)
            r = p / q
            p = 2.0 * s * r - (pio2_lo - 2.0 * c)
            q = pio4_hi - 2.0 * w
            t = pio4_hi - (p - q)
        }
        if hx > 0 {
            return t
        } else {
            return -t
        }
    }

    // MARK: - atan

    private static let atanhi: [Double] = [
        Double(bitPattern: 0x3FDD_AC67_0561_BB4F), // atan(0.5)hi 4.63647609000806093515e-01
        Double(bitPattern: 0x3FE9_21FB_5444_2D18), // atan(1.0)hi 7.85398163397448278999e-01
        Double(bitPattern: 0x3FEF_730B_D281_F69B), // atan(1.5)hi 9.82793723247329054082e-01
        Double(bitPattern: 0x3FF9_21FB_5444_2D18), // atan(inf)hi 1.57079632679489655800e+00
    ]

    private static let atanlo: [Double] = [
        Double(bitPattern: 0x3C7A_2B7F_222F_65E2), // atan(0.5)lo 2.26987774529616870924e-17
        Double(bitPattern: 0x3C81_A626_3314_5C07), // atan(1.0)lo 3.06161699786838301793e-17
        Double(bitPattern: 0x3C70_0788_7AF0_CBBD), // atan(1.5)lo 1.39033110312309984516e-17
        Double(bitPattern: 0x3C91_A626_3314_5C07), // atan(inf)lo 6.12323399573676603587e-17
    ]

    private static let aT: [Double] = [
        Double(bitPattern: 0x3FD5_5555_5555_550D), // 3.33333333333329318027e-01
        Double(bitPattern: 0xBFC9_9999_9998_EBC4), // -1.99999999998764832476e-01
        Double(bitPattern: 0x3FC2_4924_9200_83FF), // 1.42857142725034663711e-01
        Double(bitPattern: 0xBFBC_71C6_FE23_1671), // -1.11111104054623557880e-01
        Double(bitPattern: 0x3FB7_45CD_C54C_206E), // 9.09088713343650656196e-02
        Double(bitPattern: 0xBFB3_B0F2_AF74_9A6D), // -7.69187620504482999495e-02
        Double(bitPattern: 0x3FB1_0D66_A0D0_3D51), // 6.66107313738753120669e-02
        Double(bitPattern: 0xBFAD_DE2D_52DE_FD9A), // -5.83357013379057348645e-02
        Double(bitPattern: 0x3FA9_7B4B_2476_0DEB), // 4.97687799461593236017e-02
        Double(bitPattern: 0xBFA2_B444_2C6A_6C2F), // -3.65315727442169155270e-02
        Double(bitPattern: 0x3F90_AD3A_E322_DA11), // 1.62858201153657823623e-02
    ]

    static func atan(_ xIn: Double) -> Double {
        let one = 1.0, huge = 1.0e300
        var x = xIn
        var w: Double, s1: Double, s2: Double, z: Double
        let id: Int

        let hx = highWord(x)
        let ix = hx & 0x7FFF_FFFF
        if ix >= 0x4410_0000 { // if |x| >= 2^66
            let low = lowWord(x)
            if ix > 0x7FF0_0000 || (ix == 0x7FF0_0000 && (low != 0)) {
                return x + x // NaN
            }
            if hx > 0 {
                return atanhi[3] + atanlo[3]
            } else {
                return -atanhi[3] - atanlo[3]
            }
        }
        if ix < 0x3FDC_0000 { // |x| < 0.4375
            if ix < 0x3E40_0000 { // |x| < 2^-27
                if huge + x > one { return x } // raise inexact
            }
            id = -1
        } else {
            x = fabs(x)
            if ix < 0x3FF3_0000 { // |x| < 1.1875
                if ix < 0x3FE6_0000 { // 7/16 <=|x|<11/16
                    id = 0
                    x = (2.0 * x - one) / (2.0 + x)
                } else { // 11/16<=|x|< 19/16
                    id = 1
                    x = (x - one) / (x + one)
                }
            } else {
                if ix < 0x4003_8000 { // |x| < 2.4375
                    id = 2
                    x = (x - 1.5) / (one + 1.5 * x)
                } else { // 2.4375 <= |x| < 2^66
                    id = 3
                    x = -1.0 / x
                }
            }
        }
        // end of argument reduction
        z = x * x
        w = z * z
        // break sum from i=0 to 10 aT[i]z**(i+1) into odd and even poly
        s1 = z * (aT[0] + w * (aT[2] + w * (aT[4] + w * (aT[6] + w * (aT[8] + w * aT[10])))))
        s2 = w * (aT[1] + w * (aT[3] + w * (aT[5] + w * (aT[7] + w * aT[9]))))
        if id < 0 {
            return x - x * (s1 + s2)
        } else {
            z = atanhi[id] - ((x * (s1 + s2) - atanlo[id]) - x)
            return (hx < 0) ? -z : z
        }
    }

    // MARK: - atan2

    static func atan2(_ y: Double, _ x: Double) -> Double {
        let tiny = 1.0e-300
        let zero = 0.0
        let pi_o_4 = Double(bitPattern: 0x3FE9_21FB_5444_2D18) // 7.8539816339744827900E-01
        let pi_o_2 = Double(bitPattern: 0x3FF9_21FB_5444_2D18) // 1.5707963267948965580E+00
        let pi = Double(bitPattern: 0x4009_21FB_5444_2D18) // 3.1415926535897931160E+00
        let pi_lo = Double(bitPattern: 0x3CA1_A626_3314_5C07) // 1.2246467991473531772E-16

        var z: Double
        var m: Int32

        let hx = highWord(x), lx = lowWord(x)
        let ix = hx & 0x7FFF_FFFF
        let hy = highWord(y), ly = lowWord(y)
        let iy = hy & 0x7FFF_FFFF
        // (lx | NegateWithWraparound<int32_t>(lx)) >> 31 is computed as uint32_t.
        let lxNZ = (lx | UInt32(bitPattern: 0 &- Int32(bitPattern: lx))) >> 31
        let lyNZ = (ly | UInt32(bitPattern: 0 &- Int32(bitPattern: ly))) >> 31
        if (UInt32(bitPattern: ix) | lxNZ) > 0x7FF0_0000 || (UInt32(bitPattern: iy) | lyNZ) > 0x7FF0_0000 {
            return x + y // x or y is NaN
        }
        if (UInt32(bitPattern: hx &- 0x3FF0_0000) | lx) == 0 {
            return atan(y) // x=1.0
        }
        m = ((hy >> 31) & 1) | ((hx >> 30) & 2) // 2*sign(x)+sign(y)

        // when y = 0
        if (UInt32(bitPattern: iy) | ly) == 0 {
            switch m {
            case 0, 1: return y // atan(+-0,+anything)=+-0
            case 2: return pi + tiny // atan(+0,-anything) = pi
            default: return -pi - tiny // atan(-0,-anything) =-pi
            }
        }
        // when x = 0
        if (UInt32(bitPattern: ix) | lx) == 0 { return (hy < 0) ? -pi_o_2 - tiny : pi_o_2 + tiny }

        // when x is INF
        if ix == 0x7FF0_0000 {
            if iy == 0x7FF0_0000 {
                switch m {
                case 0: return pi_o_4 + tiny // atan(+INF,+INF)
                case 1: return -pi_o_4 - tiny // atan(-INF,+INF)
                case 2: return 3.0 * pi_o_4 + tiny // atan(+INF,-INF)
                default: return -3.0 * pi_o_4 - tiny // atan(-INF,-INF)
                }
            } else {
                switch m {
                case 0: return zero // atan(+...,+INF)
                case 1: return -zero // atan(-...,+INF)
                case 2: return pi + tiny // atan(+...,-INF)
                default: return -pi - tiny // atan(-...,-INF)
                }
            }
        }
        // when y is INF
        if iy == 0x7FF0_0000 { return (hy < 0) ? -pi_o_2 - tiny : pi_o_2 + tiny }

        // compute y/x
        let k = (iy &- ix) >> 20
        if k > 60 { // |y/x| >  2**60
            z = pi_o_2 + 0.5 * pi_lo
            m &= 1
        } else if hx < 0 && k < -60 {
            z = 0.0 // 0 > |y|/x > -2**-60
        } else {
            z = atan(fabs(y / x)) // safe to do y/x
        }
        switch m {
        case 0: return z // atan(+,+)
        case 1: return -z // atan(-,+)
        case 2: return pi - (z - pi_lo) // atan(+,-)
        default: return (z - pi_lo) - pi // atan(-,-)
        }
    }

    // MARK: - cos / sin / tan

    static func cos(_ x: Double) -> Double {
        let z = 0.0
        let ix = highWord(x) & 0x7FFF_FFFF
        if ix <= 0x3FE9_21FB { // |x| ~< pi/4
            return kernelCos(x, z)
        } else if ix >= 0x7FF0_0000 {
            return x - x // cos(Inf or NaN) is NaN
        } else {
            let (n, y0, y1) = remPio2(x)
            switch n & 3 {
            case 0: return kernelCos(y0, y1)
            case 1: return -kernelSin(y0, y1, 1)
            case 2: return -kernelCos(y0, y1)
            default: return kernelSin(y0, y1, 1)
            }
        }
    }

    static func sin(_ x: Double) -> Double {
        let z = 0.0
        let ix = highWord(x) & 0x7FFF_FFFF
        if ix <= 0x3FE9_21FB { // |x| ~< pi/4
            return kernelSin(x, z, 0)
        } else if ix >= 0x7FF0_0000 {
            return x - x // sin(Inf or NaN) is NaN
        } else {
            let (n, y0, y1) = remPio2(x)
            switch n & 3 {
            case 0: return kernelSin(y0, y1, 1)
            case 1: return kernelCos(y0, y1)
            case 2: return -kernelSin(y0, y1, 1)
            default: return -kernelCos(y0, y1)
            }
        }
    }

    static func tan(_ x: Double) -> Double {
        let z = 0.0
        let ix = highWord(x) & 0x7FFF_FFFF
        if ix <= 0x3FE9_21FB { // |x| ~< pi/4
            return kernelTan(x, z, 1)
        } else if ix >= 0x7FF0_0000 {
            return x - x // tan(Inf or NaN) is NaN
        } else {
            let (n, y0, y1) = remPio2(x)
            // 1 -> n even, -1 -> n odd
            return kernelTan(y0, y1, 1 - ((n & 1) << 1))
        }
    }

    // MARK: - atanh

    static func atanh(_ xIn: Double) -> Double {
        let one = 1.0, huge = 1e300
        let zero = 0.0
        var x = xIn
        var t: Double
        let hx = highWord(x), lx = lowWord(x)
        let ix = hx & 0x7FFF_FFFF
        let lxNZ = (lx | UInt32(bitPattern: 0 &- Int32(bitPattern: lx))) >> 31
        if (UInt32(bitPattern: ix) | lxNZ) > 0x3FF0_0000 { // |x|>1
            return .nan
        }
        if ix == 0x3FF0_0000 {
            return x > 0 ? .infinity : -.infinity
        }
        if ix < 0x3E30_0000 && (huge + x) > zero { return x } // x<2**-28
        x = setHighWord(x, ix)
        if ix < 0x3FE0_0000 { // x < 0.5
            t = x + x
            t = 0.5 * log1p(t + t * x / (one - x))
        } else {
            t = 0.5 * log1p((x + x) / (one - x))
        }
        if hx >= 0 {
            return t
        } else {
            return -t
        }
    }

    // MARK: - log

    static func log(_ xIn: Double) -> Double {
        let ln2_hi = Double(bitPattern: 0x3FE6_2E42_FEE0_0000) // 6.93147180369123816490e-01
        let ln2_lo = Double(bitPattern: 0x3DEA_39EF_3579_3C76) // 1.90821492927058770002e-10
        let two54 = Double(bitPattern: 0x4350_0000_0000_0000) // 1.80143985094819840000e+16
        let Lg1 = Double(bitPattern: 0x3FE5_5555_5555_5593) // 6.666666666666735130e-01
        let Lg2 = Double(bitPattern: 0x3FD9_9999_9997_FA04) // 3.999999999940941908e-01
        let Lg3 = Double(bitPattern: 0x3FD2_4924_9422_9359) // 2.857142874366239149e-01
        let Lg4 = Double(bitPattern: 0x3FCC_71C5_1D8E_78AF) // 2.222219843214978396e-01
        let Lg5 = Double(bitPattern: 0x3FC7_4664_96CB_03DE) // 1.818357216161805012e-01
        let Lg6 = Double(bitPattern: 0x3FC3_9A09_D078_C69F) // 1.531383769920937332e-01
        let Lg7 = Double(bitPattern: 0x3FC2_F112_DF3E_5244) // 1.479819860511658591e-01
        let zero = 0.0

        var x = xIn
        let hfsq: Double, f: Double, s: Double, z: Double, R: Double, w: Double
        let t1: Double, t2: Double, dk: Double
        var k: Int32, hx: Int32, i: Int32
        let j: Int32

        hx = highWord(x)
        let lx = lowWord(x)

        k = 0
        if hx < 0x0010_0000 { // x < 2**-1022
            if (UInt32(bitPattern: hx & 0x7FFF_FFFF) | lx) == 0 {
                return -.infinity // log(+-0)=-inf
            }
            if hx < 0 {
                return .nan // log(-#) = NaN
            }
            k -= 54
            x *= two54 // subnormal number, scale up x
            hx = highWord(x)
        }
        if hx >= 0x7FF0_0000 { return x + x }
        k += (hx >> 20) - 1023
        hx &= 0x000F_FFFF
        i = (hx + 0x95F64) & 0x10_0000
        x = setHighWord(x, hx | (i ^ 0x3FF0_0000)) // normalize x or x/2
        k += (i >> 20)
        f = x - 1.0
        if (0x000F_FFFF & (2 + hx)) < 3 { // -2**-20 <= f < 2**-20
            if f == zero {
                if k == 0 {
                    return zero
                } else {
                    let dk = Double(k)
                    return dk * ln2_hi + dk * ln2_lo
                }
            }
            let R = f * f * (0.5 - 0.33333333333333333 * f)
            if k == 0 {
                return f - R
            } else {
                let dk = Double(k)
                return dk * ln2_hi - ((R - dk * ln2_lo) - f)
            }
        }
        s = f / (2.0 + f)
        dk = Double(k)
        z = s * s
        i = hx - 0x6147A
        w = z * z
        j = 0x6B851 - hx
        t1 = w * (Lg2 + w * (Lg4 + w * Lg6))
        t2 = z * (Lg1 + w * (Lg3 + w * (Lg5 + w * Lg7)))
        i |= j
        R = t2 + t1
        if i > 0 {
            hfsq = 0.5 * f * f
            if k == 0 {
                return f - (hfsq - s * (hfsq + R))
            } else {
                return dk * ln2_hi - ((hfsq - (s * (hfsq + R) + dk * ln2_lo)) - f)
            }
        } else {
            if k == 0 {
                return f - s * (f - R)
            } else {
                return dk * ln2_hi - ((s * (f - R) - dk * ln2_lo) - f)
            }
        }
    }

    // MARK: - log1p

    static func log1p(_ x: Double) -> Double {
        let ln2_hi = Double(bitPattern: 0x3FE6_2E42_FEE0_0000) // 6.93147180369123816490e-01
        let ln2_lo = Double(bitPattern: 0x3DEA_39EF_3579_3C76) // 1.90821492927058770002e-10
        let two54 = Double(bitPattern: 0x4350_0000_0000_0000) // 1.80143985094819840000e+16
        let Lp1 = Double(bitPattern: 0x3FE5_5555_5555_5593) // 6.666666666666735130e-01
        let Lp2 = Double(bitPattern: 0x3FD9_9999_9997_FA04) // 3.999999999940941908e-01
        let Lp3 = Double(bitPattern: 0x3FD2_4924_9422_9359) // 2.857142874366239149e-01
        let Lp4 = Double(bitPattern: 0x3FCC_71C5_1D8E_78AF) // 2.222219843214978396e-01
        let Lp5 = Double(bitPattern: 0x3FC7_4664_96CB_03DE) // 1.818357216161805012e-01
        let Lp6 = Double(bitPattern: 0x3FC3_9A09_D078_C69F) // 1.531383769920937332e-01
        let Lp7 = Double(bitPattern: 0x3FC2_F112_DF3E_5244) // 1.479819860511658591e-01
        let zero = 0.0

        var f = 0.0, c = 0.0, u: Double
        let hfsq: Double, s: Double, z: Double, R: Double
        var k: Int32, hu: Int32 = 0

        let hx = highWord(x)
        let ax = hx & 0x7FFF_FFFF

        k = 1
        if hx < 0x3FDA_827A { // 1+x < sqrt(2)+
            if ax >= 0x3FF0_0000 { // x <= -1.0
                if x == -1.0 {
                    return -.infinity // log1p(-1)=+inf
                } else {
                    return .nan // log1p(x<-1)=NaN
                }
            }
            if ax < 0x3E20_0000 { // |x| < 2**-29
                if two54 + x > zero // raise inexact
                    && ax < 0x3C90_0000 { // |x| < 2**-54
                    return x
                } else {
                    return x - x * x * 0.5
                }
            }
            if hx > 0 || hx <= Int32(bitPattern: 0xBFD2_BEC4) {
                k = 0
                f = x
                hu = 1
            } // sqrt(2)/2- <= 1+x < sqrt(2)+
        }
        if hx >= 0x7FF0_0000 { return x + x }
        if k != 0 {
            if hx < 0x4340_0000 {
                u = 1.0 + x
                hu = highWord(u)
                k = (hu >> 20) - 1023
                c = (k > 0) ? 1.0 - (u - x) : x - (u - 1.0) // correction term
                c /= u
            } else {
                u = x
                hu = highWord(u)
                k = (hu >> 20) - 1023
                c = 0
            }
            hu &= 0x000F_FFFF
            // The approximation to sqrt(2) used in thresholds is not
            // critical.  However, the ones used above must give less
            // strict bounds than the one here so that the k==0 case is
            // never reached from here, since here we have committed to
            // using the correction term but don't use it if k==0.
            if hu < 0x6A09E { // u ~< sqrt(2)
                u = setHighWord(u, hu | 0x3FF0_0000) // normalize u
            } else {
                k += 1
                u = setHighWord(u, hu | 0x3FE0_0000) // normalize u/2
                hu = (0x0010_0000 - hu) >> 2
            }
            f = u - 1.0
        }
        hfsq = 0.5 * f * f
        let dk = Double(k)
        if hu == 0 { // |f| < 2**-20
            if f == zero {
                if k == 0 {
                    return zero
                } else {
                    c += dk * ln2_lo
                    return dk * ln2_hi + c
                }
            }
            let R = hfsq * (1.0 - 0.66666666666666666 * f)
            if k == 0 {
                return f - R
            } else {
                return dk * ln2_hi - ((R - (dk * ln2_lo + c)) - f)
            }
        }
        s = f / (2.0 + f)
        z = s * s
        R = z * (Lp1 + z * (Lp2 + z * (Lp3 + z * (Lp4 + z * (Lp5 + z * (Lp6 + z * Lp7))))))
        if k == 0 {
            return f - (hfsq - s * (hfsq + R))
        } else {
            return dk * ln2_hi - ((hfsq - (s * (hfsq + R) + (dk * ln2_lo + c))) - f)
        }
    }

    // MARK: - cbrt

    static func cbrt(_ x: Double) -> Double {
        let B1: UInt32 = 715_094_163 // B1 = (1023-1023/3-0.03306235651)*2**20
        let B2: UInt32 = 696_219_795 // B2 = (1023-1023/3-54/3-0.03306235651)*2**20

        // |1/cbrt(x) - p(x)| < 2**-23.5 (~[-7.93e-8, 7.929e-8]).
        let P0 = Double(bitPattern: 0x3FFE_03E6_0F61_E692) // 1.87595182427177009643
        let P1 = Double(bitPattern: 0xBFFE_28E0_92F0_2420) // -1.88497979543377169875
        let P2 = Double(bitPattern: 0x3FF9_F160_4A49_D6C2) // 1.621429720105354466140
        let P3 = Double(bitPattern: 0xBFE8_44CB_BEE7_51D9) // -0.758397934778766047437
        let P4 = Double(bitPattern: 0x3FC2_B000_D4E4_EDD7) // 0.145996192886612446982

        var r: Double, t = 0.0
        let s: Double, w: Double

        var hx = highWord(x)
        let low = lowWord(x)
        let sign = UInt32(bitPattern: hx) & 0x8000_0000 // sign= sign(x)
        hx ^= Int32(bitPattern: sign)
        if hx >= 0x7FF0_0000 { return x + x } // cbrt(NaN,INF) is itself

        if hx < 0x0010_0000 { // zero or subnormal?
            if (UInt32(bitPattern: hx) | low) == 0 { return x } // cbrt(0) is itself
            t = setHighWord(t, 0x4350_0000) // set t= 2**54
            t *= x
            let high = highWordU(t)
            t = insertWords(sign | ((high & 0x7FFF_FFFF) / 3 &+ B2), 0)
        } else {
            t = insertWords(sign | (UInt32(bitPattern: hx / 3) &+ B1), 0)
        }

        // New cbrt to 23 bits:
        //    cbrt(x) = t*cbrt(x/t**3) ~= t*P(t**3/x)
        r = (t * t) * (t / x)
        t = t * ((P0 + r * (P1 + r * P2)) + ((r * r) * r) * (P3 + r * P4))

        // Round t away from zero to 23 bits
        var bits = t.bitPattern
        bits = (bits &+ 0x8000_0000) & 0xFFFF_FFFF_C000_0000
        t = Double(bitPattern: bits)

        // one step Newton iteration to 53 bits with error < 0.667 ulps
        s = t * t // t*t is exact
        r = x / s // error <= 0.5 ulps; |r| < |t|
        w = t + t // t+t is exact
        r = (r - t) / (w + r) // r-t is exact; w+r ~= 3*t
        t = t + t * r // error <= 0.5 + 0.5/3 + epsilon

        return t
    }

    // MARK: - pow

    static func pow(_ x: Double, _ y: Double) -> Double {
        let bp: [Double] = [1.0, 1.5]
        let dp_h: [Double] = [0.0, Double(bitPattern: 0x3FE2_B803_4000_0000)] // 5.84962487220764160156e-01
        let dp_l: [Double] = [0.0, Double(bitPattern: 0x3E4C_FDEB_43CF_D006)] // 1.35003920212974897128e-08
        let zero = 0.0, one = 1.0, two = 2.0
        let two53 = Double(bitPattern: 0x4340_0000_0000_0000) // 9007199254740992.0
        let huge = 1.0e300, tiny = 1.0e-300
        // poly coefs for (3/2)*(log(x)-2s-2/3*s**3
        let L1 = Double(bitPattern: 0x3FE3_3333_3333_3303) // 5.99999999999994648725e-01
        let L2 = Double(bitPattern: 0x3FDB_6DB6_DB6F_ABFF) // 4.28571428578550184252e-01
        let L3 = Double(bitPattern: 0x3FD5_5555_518F_264D) // 3.33333329818377432918e-01
        let L4 = Double(bitPattern: 0x3FD1_7460_A91D_4101) // 2.72728123808534006489e-01
        let L5 = Double(bitPattern: 0x3FCD_864A_93C9_DB65) // 2.30660745775561754067e-01
        let L6 = Double(bitPattern: 0x3FCA_7E28_4A45_4EEF) // 2.06975017800338417784e-01
        let P1 = Double(bitPattern: 0x3FC5_5555_5555_553E) // 1.66666666666666019037e-01
        let P2 = Double(bitPattern: 0xBF66_C16C_16BE_BD93) // -2.77777777770155933842e-03
        let P3 = Double(bitPattern: 0x3F11_566A_AF25_DE2C) // 6.61375632143793436117e-05
        let P4 = Double(bitPattern: 0xBEBB_BD41_C5D2_6BF1) // -1.65339022054652515390e-06
        let P5 = Double(bitPattern: 0x3E66_3769_72BE_A4D0) // 4.13813679705723846039e-08
        let lg2 = Double(bitPattern: 0x3FE6_2E42_FEFA_39EF) // 6.93147180559945286227e-01
        let lg2_h = Double(bitPattern: 0x3FE6_2E43_0000_0000) // 6.93147182464599609375e-01
        let lg2_l = Double(bitPattern: 0xBE20_5C61_0CA8_6C39) // -1.90465429995776804525e-09
        let ovt = 8.0085662595372944372e-0017 // -(1024-log2(ovfl+.5ulp))
        let cp = Double(bitPattern: 0x3FEE_C709_DC3A_03FD) // 9.61796693925975554329e-01 =2/(3ln2)
        let cp_h = Double(bitPattern: 0x3FEE_C709_E000_0000) // 9.61796700954437255859e-01 =(float)cp
        let cp_l = Double(bitPattern: 0xBE3E_2FE0_145B_01F5) // -7.02846165095275826516e-09 =tail cp_h
        let ivln2 = Double(bitPattern: 0x3FF7_1547_652B_82FE) // 1.44269504088896338700e+00 =1/ln2
        let ivln2_h = Double(bitPattern: 0x3FF7_1547_6000_0000) // 1.44269502162933349609e+00 =24b 1/ln2
        let ivln2_l = Double(bitPattern: 0x3E54_AE0B_F85D_DF44) // 1.92596299112661746887e-08 =1/ln2 tail

        var z: Double, ax: Double, z_h: Double, z_l: Double, p_h: Double, p_l: Double
        var y1: Double, t1: Double, t2: Double, r: Double, s: Double, t: Double
        var u: Double, v: Double, w: Double
        var i: Int32, j: Int32, k: Int32, yisint: Int32, n: Int32
        var ix: Int32

        let hx = highWord(x), lx = lowWord(x)
        let hy = highWord(y), ly = lowWord(y)
        ix = hx & 0x7FFF_FFFF
        let iy = hy & 0x7FFF_FFFF

        // y==zero: x**0 = 1
        if (UInt32(bitPattern: iy) | ly) == 0 { return one }

        // +-NaN return x+y
        if ix > 0x7FF0_0000 || ((ix == 0x7FF0_0000) && (lx != 0)) || iy > 0x7FF0_0000
            || ((iy == 0x7FF0_0000) && (ly != 0)) {
            return x + y
        }

        // determine if y is an odd int when x < 0
        // yisint = 0 ... y is not an integer
        // yisint = 1 ... y is an odd int
        // yisint = 2 ... y is an even int
        yisint = 0
        if hx < 0 {
            if iy >= 0x4340_0000 {
                yisint = 2 // even integer y
            } else if iy >= 0x3FF0_0000 {
                k = (iy >> 20) - 0x3FF // exponent
                if k > 20 {
                    j = Int32(bitPattern: ly >> UInt32(52 - k))
                    if (j << (52 - k)) == Int32(bitPattern: ly) { yisint = 2 - (j & 1) }
                } else if ly == 0 {
                    j = iy >> (20 - k)
                    if (j << (20 - k)) == iy { yisint = 2 - (j & 1) }
                }
            }
        }

        // special value of y
        if ly == 0 {
            if iy == 0x7FF0_0000 { // y is +-inf
                if (UInt32(bitPattern: ix &- 0x3FF0_0000) | lx) == 0 {
                    return y - y // inf**+-1 is NaN
                } else if ix >= 0x3FF0_0000 { // (|x|>1)**+-inf = inf,0
                    return (hy >= 0) ? y : zero
                } else { // (|x|<1)**-,+inf = inf,0
                    return (hy < 0) ? -y : zero
                }
            }
            if iy == 0x3FF0_0000 { // y is  +-1
                if hy < 0 {
                    return one / x
                } else {
                    return x
                }
            }
            if hy == 0x4000_0000 { return x * x } // y is  2
            if hy == 0x3FE0_0000 { // y is  0.5
                if hx >= 0 { // x >= +0
                    return sqrt(x)
                }
            }
        }

        ax = fabs(x)
        // special value of x
        if lx == 0 {
            if ix == 0x7FF0_0000 || ix == 0 || ix == 0x3FF0_0000 {
                z = ax // x is +-0,+-inf,+-1
                if hy < 0 { z = one / z } // z = (1/|x|)
                if hx < 0 {
                    if ((ix &- 0x3FF0_0000) | yisint) == 0 {
                        // (-1)**non-int is NaN
                        z = .nan
                    } else if yisint == 1 {
                        z = -z // (x<0)**odd = -(|x|**odd)
                    }
                }
                return z
            }
        }

        n = (hx >> 31) + 1

        // (x<0)**(non-int) is NaN
        if (n | yisint) == 0 {
            return .nan
        }

        s = one // s (sign of result -ve**odd) = -1 else = 1
        if (n | (yisint - 1)) == 0 { s = -one } // (-ve)**(odd int)

        // |y| is huge
        if iy > 0x41E0_0000 { // if |y| > 2**31
            if iy > 0x43F0_0000 { // if |y| > 2**64, must o/uflow
                if ix <= 0x3FEF_FFFF { return (hy < 0) ? huge * huge : tiny * tiny }
                if ix >= 0x3FF0_0000 { return (hy > 0) ? huge * huge : tiny * tiny }
            }
            // over/underflow if x is not close to one
            if ix < 0x3FEF_FFFF { return (hy < 0) ? s * huge * huge : s * tiny * tiny }
            if ix > 0x3FF0_0000 { return (hy > 0) ? s * huge * huge : s * tiny * tiny }
            // now |1-x| is tiny <= 2**-20, suffice to compute
            // log(x) by x-x^2/2+x^3/3-x^4/4
            t = ax - one // t has 20 trailing zeros
            w = (t * t) * (0.5 - t * (0.3333333333333333333333 - t * 0.25))
            u = ivln2_h * t // ivln2_h has 21 sig. bits
            v = t * ivln2_l - w * ivln2
            t1 = u + v
            t1 = setLowWord(t1, 0)
            t2 = v - (t1 - u)
        } else {
            var ss: Double, s2: Double, s_h: Double, s_l: Double, t_h: Double, t_l: Double
            n = 0
            // take care subnormal number
            if ix < 0x0010_0000 {
                ax *= two53
                n -= 53
                ix = highWord(ax)
            }
            n += ((ix) >> 20) - 0x3FF
            j = ix & 0x000F_FFFF
            // determine interval
            ix = j | 0x3FF0_0000 // normalize ix
            if j <= 0x3988E {
                k = 0 // |x|<sqrt(3/2)
            } else if j < 0xBB67A {
                k = 1 // |x|<sqrt(3)
            } else {
                k = 0
                n += 1
                ix -= 0x0010_0000
            }
            ax = setHighWord(ax, ix)
            let kk = Int(k)

            // compute ss = s_h+s_l = (x-1)/(x+1) or (x-1.5)/(x+1.5)
            u = ax - bp[kk] // bp[0]=1.0, bp[1]=1.5
            v = one / (ax + bp[kk])
            ss = u * v
            s_h = ss
            s_h = setLowWord(s_h, 0)
            // t_h=ax+bp[k] High
            t_h = zero
            t_h = setHighWord(t_h, ((ix >> 1) | 0x2000_0000) + 0x0008_0000 + (k << 18))
            t_l = ax - (t_h - bp[kk])
            s_l = v * ((u - s_h * t_h) - s_h * t_l)
            // compute log(ax)
            s2 = ss * ss
            r = s2 * s2 * (L1 + s2 * (L2 + s2 * (L3 + s2 * (L4 + s2 * (L5 + s2 * L6)))))
            r += s_l * (s_h + ss)
            s2 = s_h * s_h
            t_h = 3.0 + s2 + r
            t_h = setLowWord(t_h, 0)
            t_l = r - ((t_h - 3.0) - s2)
            // u+v = ss*(1+...)
            u = s_h * t_h
            v = s_l * t_h + t_l * ss
            // 2/(3log2)*(ss+...)
            p_h = u + v
            p_h = setLowWord(p_h, 0)
            p_l = v - (p_h - u)
            z_h = cp_h * p_h // cp_h+cp_l = 2/(3*log2)
            z_l = cp_l * p_h + p_l * cp + dp_l[kk]
            // log2(ax) = (ss+..)*2/(3*log2) = n + dp_h + z_h + z_l
            t = Double(n)
            t1 = (((z_h + z_l) + dp_h[kk]) + t)
            t1 = setLowWord(t1, 0)
            t2 = z_l - (((t1 - t) - dp_h[kk]) - z_h)
        }

        // split up y into y1+y2 and compute (y1+y2)*(t1+t2)
        y1 = y
        y1 = setLowWord(y1, 0)
        p_l = (y - y1) * t1 + y * t2
        p_h = y1 * t1
        z = p_l + p_h
        j = highWord(z)
        i = Int32(bitPattern: lowWord(z))
        if j >= 0x4090_0000 { // z >= 1024
            if ((j &- 0x4090_0000) | i) != 0 { // if z > 1024
                return s * huge * huge // overflow
            } else {
                if p_l + ovt > z - p_h { return s * huge * huge } // overflow
            }
        } else if (j & 0x7FFF_FFFF) >= 0x4090_CC00 { // z <= -1075
            // (j - 0xc090cc00) is unsigned arithmetic in C.
            if ((UInt32(bitPattern: j) &- 0xC090_CC00) | UInt32(bitPattern: i)) != 0 { // z < -1075
                return s * tiny * tiny // underflow
            } else {
                if p_l <= z - p_h { return s * tiny * tiny } // underflow
            }
        }
        // compute 2**(p_h+p_l)
        i = j & 0x7FFF_FFFF
        k = (i >> 20) - 0x3FF
        n = 0
        if i > 0x3FE0_0000 { // if |z| > 0.5, set n = [z+0.5]
            n = j &+ (0x0010_0000 >> (k + 1))
            k = ((n & 0x7FFF_FFFF) >> 20) - 0x3FF // new k for n
            t = zero
            t = setHighWord(t, n & ~(0x000F_FFFF >> k))
            n = ((n & 0x000F_FFFF) | 0x0010_0000) >> (20 - k)
            if j < 0 { n = -n }
            p_h -= t
        }
        t = p_l + p_h
        t = setLowWord(t, 0)
        u = t * lg2_h
        v = (p_l - (t - p_h)) * lg2 + t * lg2_l
        z = u + v
        w = v - (z - u)
        t = z * z
        t1 = z - t * (P1 + t * (P2 + t * (P3 + t * (P4 + t * P5))))
        r = (z * t1) / ((t1 - two) - (w + z * w))
        z = one - (r - z)
        j = highWord(z)
        j = j &+ Int32(bitPattern: UInt32(bitPattern: n) << 20)
        if (j >> 20) <= 0 {
            z = scalbn(z, n) // subnormal output
        } else {
            let tmp = highWord(z)
            z = setHighWord(z, tmp &+ Int32(bitPattern: UInt32(bitPattern: n) << 20))
        }
        return s * z
    }
}
