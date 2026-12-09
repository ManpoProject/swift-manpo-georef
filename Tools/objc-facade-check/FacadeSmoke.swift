import XCTest
import Foundation
@testable import ManpoGeoref
final class FacadeSmoke: XCTestCase {
  func testFacade() throws {
    let geo = [(140.07,39.67),(140.13,39.71),(140.19,39.68),(140.10,39.75)].map { mgrValue(Point2D($0.0,$0.1)) }
    let px = [(120.0,860.0),(430,610),(760,800),(300,400)].map { mgrValue(Point2D($0.0,$0.1)) }
    let g = try MGRGeoreferencer(controlPoints1: geo, controlPoints2: px, crs1: .geographic, crs2: .simple)
    try g.precompute()
    var out = CGPoint.zero
    let extra = MGRTransformExtra()
    try g.transform(CGPoint(x: 140.12, y: 39.70), method: .affineTINFallbackTPS, inverse: false, result: &out, extra: extra)
    let swift = try g.georeferencer.georefAffineWithTINFallbackTPS(Point2D(140.12, 39.70))
    XCTAssertEqual(Double(out.x), swift.x); XCTAssertEqual(Double(out.y), swift.y)
    XCTAssertEqual(extra.inside?.boolValue, true); XCTAssertEqual(extra.usedFallbackTPS?.boolValue, false)
    let extras = NSMutableArray()
    let arr = try g.transform([mgrValue(Point2D(140.12,39.70)), mgrValue(Point2D(150,10))], method: .affineTINFallbackTPS, inverse: false, extras: extras)
    XCTAssertEqual(mgrPoint(arr[0]), swift); XCTAssertEqual(extras.count, 2)
    XCTAssertEqual((extras[1] as! MGRTransformExtra).usedFallbackTPS?.boolValue, true)
    let input: [Double] = [140.12, 39.70, 140.15, 39.69]; var output = [Double](repeating: 0, count: 4); var flags = [ObjCBool](repeating: false, count: 2)
    try g.transformCoordinates(input, output: &output, count: 2, method: .polynomial1, inverse: false, insideFlags: &flags)
    XCTAssertEqual(output[0], try g.georeferencer.georefPolynomial(Point2D(140.12,39.70), order: .first).x)
    XCTAssertThrowsError(try g.transform(CGPoint.zero, method: .polynomial3, inverse: true, result: &out, extra: nil)) { e in
      let ns = e as NSError; XCTAssertEqual(ns.domain, "ManpoGeorefErrorDomain"); XCTAssertEqual(ns.code, MGRErrorCode.insufficientControlPoints.rawValue); print("[facade]", ns.localizedDescription) }
    XCTAssertThrowsError(try MGRGeoreferencer(controlPoints1: geo, controlPoints2: [], crs1: .geographic, crs2: .simple))
  }
}
