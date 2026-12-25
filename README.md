# BoofCV (SWT)

Computer vision for [SWTImageJ](https://github.com/Bio7/SWTImageJ) with
[BoofCV](https://boofcv.org) (Apache-2.0). The plugin collects tools built on BoofCV; more can be
added later.

Status: prototype.

## Tools (Plugins > BoofCV)

### Rectify by Lines or Rectangle...

Removes the perspective of a photo (keystone, converging lines) of the current image.

- **Lines:** draw straight lines along edges that should be vertical or horizontal (walls, window
  frames, the edges of a sheet or a plot) and add them to the ROI Manager (key `t`); the current
  selection counts too, and segmented lines give one line per segment. Two or more lines of a
  direction remove its convergence: their vanishing point (least squares, weighted by length)
  moves to infinity and the lines become parallel to the image axes. "Vertical lines only"
  straightens a building and keeps the horizontal lines. The scale at the image center stays the
  same in both directions.
- **Rectangle:** select four points (polygon or multi-point selection, any order) on the corners of
  a rectangle of known size and enter its width, height and unit. The rectangle becomes a true
  rectangle, the result is calibrated in this unit (origin at its top left corner). The pixel
  size is automatic (the sides keep their length in pixels on average) or given; "Crop to the
  rectangle" keeps only the rectangle.
- The result can show the lines used (overlay), to check that they are straight now.

### Auto Upright...

The same correction without drawing: BoofCV detects line segments (`lineRansac`), the segments
within an angle (default 30°) of the vertical and of the horizontal vote for their vanishing
point (RANSAC, the agreement tolerance is 1.5° by default), and the image is rectified with these
points. For buildings, facades, documents and other scenes with straight edges; scenes without
them (e.g. fields seen from above) need the lines or a reference image. The default corrects the
vertical lines only, as most "upright" tools.

### Register to Reference...

Aligns an image to a reference image of the same scene: a photo to an orthophoto or a map, an
image of a series to the first one. BoofCV finds SIFT or SURF features in both images (on
copies reduced to 1600 pixels by default), matches them (best to second best ratio 0.8) and
finds the perspective transform with RANSAC; the matches that agree give the final transform
(least squares). The aligned image has the size, the calibration and the properties of the
reference, e.g. its georeference. The matched points can be shown as point selections.

All tools transform all slices of a stack (8-bit, 16-bit, 32-bit, RGB, composite), with bilinear
or nearest neighbor interpolation; pixels outside the source are 0 (NaN in 32-bit images). The
transform of the source pixels to the result pixels is stored in the result as the property
`Homography` (nine numbers, row by row; macro: `Property.get("Homography")`). The tools can be
recorded as macros.

## Install

Copy `BoofCV_SWT.jar` into the `plugins` folder of SWTImageJ and restart it. The jar contains
BoofCV and its libraries (about 7 MB).

## Build

Building needs a JDK 21 and Maven. SWTImageJ is not on Maven Central: copy the jar
`org.eclipse.swt.imagej_*.jar` from your SWTImageJ installation (folder `plugins`) to
`lib/org.eclipse.swt.imagej.jar`, or pass its location with `-Dswtimagej.jar=...`. Then

    mvn package

builds `target/BoofCV_SWT.jar`. `mvn package -Dswtimagej.plugins=/path/to/SWTImageJ/plugins`
also copies it there.

## Tests

`src/test/java/boofcvswt/RectifyCheck.java` checks the tools with a synthetic facade seen in a
known perspective (run it with the SWTImageJ jar, the SWT jars and the BoofCV jars on the class
path):

| Check | Result |
|---|---|
| Lines (3 horizontal, 3 vertical): all grid lines of the facade afterwards | horizontal and vertical within 1e-13 px |
| Vertical lines only | verticals within 1e-13 px, horizontals still converge |
| Rectangle (corners in any order) | all window corners at their metric position within 1e-8 px |
| Auto Upright on the pixels (lines tilted up to 6.6°) | all grid lines within 0.3° |
| Register to Reference, SIFT and SURF (with noise) | window corners back on the reference within 0.1 px |

## License

Eclipse Public License 2.0 (see `LICENSE`). The libraries in the jar are listed in
`THIRD-PARTY-NOTICES.md`.
