// swift-tools-version:5.9
import PackageDescription

let package = Package(
    name: "ManpoGeoref",
    platforms: [.iOS(.v17), .macOS(.v14)],
    products: [
        .library(name: "ManpoGeoref", targets: ["ManpoGeoref"]),
    ],
    targets: [
        .target(name: "ManpoGeoref"),
        .testTarget(
            name: "ManpoGeorefTests",
            dependencies: ["ManpoGeoref"],
            resources: [.copy("Fixtures")]
        ),
    ]
)
