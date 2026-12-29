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

### Stitch Images by Features...

Stitches overlapping images to one image: photos, panoramas of a flat scene, aerial photos, scanned
or microscope tiles. The images are all open images or the files of a folder (JPEG, TIFF, PNG),
sorted by name (photo_2 before photo_10).

1. BoofCV finds SIFT or SURF features in each image (on copies reduced to 1600 pixels by default).
2. All pairs are matched (best to second best ratio 0.8), or only neighbours in the order (e.g. 1
   for a strip of photos). RANSAC finds the matches that agree; the transform of the pair is the
   least squares fit of these matches.
3. The pairs with the most matches join all images (a maximum spanning tree), from the image with
   the shortest paths to all others: the reference, whose pixels stay as they are.
4. All overlaps are adjusted together (Levenberg-Marquardt of all transforms, a bundle adjustment
   of the plane). The differences are measured in the images themselves, so shrinking an image
   does not hide them. This removes the errors that add up along chains of images.
5. A gain for each image balances the brightness of the matched points; the overlaps are feathered,
   joined at the seams nearest to the image centres, or the first or last image is on top.

The transform can be a shift (scanned tiles), a shift with rotation and scale, an affine or a
perspective transform (photos). Stacks and hyperstacks of the same size are aligned on their
current planes, and all planes are stitched with the same transforms (LUTs and calibration of the
reference). There is no alignment in depth: slice k of each stack is joined with slice k of the
others, so stacks whose depths are offset (e.g. 3D tile scans with a focus drift) need a 3D shift
alignment of the tiles first. The table "Stitching" lists the images, their overlaps, matches, tie points and gains;
the Log gives the RMS of the matches before and after the adjustment.

### Add Tie Points for Stitching...

Tie points correct or replace the features: set a point selection (multi-point tool) in two
overlapping images at the same places in the same order (point 1 in both images is the same place)
and add them. They are stored in the first image (property "Stitching tie points", saved with a
TIFF) and shown as yellow crosses. Stitch Images uses them with a ten times higher weight than a
match and they join images without matching features (blurred, flat, repetitive). One tie point
gives a shift, two a shift, rotation and scale, three an affine transform; a perspective transform
of tie points alone needs at least 8 per overlap. Spread the points over the overlap: points close
together leave the rotation and the scale uncertain. With few tie points choose a simpler transform.

### Calibrate Lens from Checkerboard...

Measures the lens of a camera from 10 to 20 photos of a flat checkerboard: the focal lengths, the
principal point and the radial (k1, k2, k3) and tangential (p1, p2) distortion of the
Brown-Conrady model of OpenCV. Print a checkerboard (e.g. 10 x 7 squares), fix it on a flat
board and photograph it with the same focal length and focus as the photos to correct, tilted
up to about 45° in different directions and also near the edges and corners of the image. The
photos come from the current stack or a folder (JPEG, TIFF, PNG); enter the numbers of squares
(not of the inner corners) in a row and in a column.

BoofCV finds the corners of the board (X-corner detector), the camera is estimated with Zhang's
method (the linear estimate of BoofCV) and refined with the distortion and the poses of all photos
by Levenberg-Marquardt (DDogleg). The log shows the values, the field of view, the largest
displacement at the image border and how much of the image the corners cover; a table lists the
reprojection error of each photo, so that blurred photos can be removed. The detected corners
can be shown on the stack and the first photo undistorted. The calibration is saved in the YAML
format of OpenCV (`camera_matrix`, `distortion_coefficients`, principal point with the center of
the first pixel at 0), which other programs read too, and can be copied as this text to the
clipboard, e.g. to paste it into the lens fields of a camera or orthorectification dialog.

### Calibrate Lens from Lines...

Measures the radial lens distortion from a single photo, without a checkerboard: draw segmented
lines (at least 3 points each, more on strongly bent parts) along edges that are straight in the
scene, e.g. field borders, roads, walls or rows, and add them to the ROI Manager (key t). Long
lines near the image edges and corners, in different directions, determine the distortion best;
straight lines with two points are left out (they show no bending). Typical use: drone and action
cameras with a strong barrel ("fisheye") distortion.

The radial coefficients k1 (optionally k2, k3) of the Brown-Conrady model and optionally the
distortion center are fitted so that the lines become straight ("plumb line" method,
Levenberg-Marquardt: first with an explicit undistortion polynomial, then with the model itself).
Lines do not determine the focal length: the calibration uses half of the image diagonal as
focal length, and only the distortion is meaningful. The log shows the straightness of the lines
before and after the correction (RMS distance to a straight line, in pixels of the photo) and a
table lists it for each line, so that lines which are not straight in the scene can be removed.
The image can be undistorted with the corrected lines as overlay. Optionally the corrected lines
are also made horizontal and vertical (the perspective of a tilted camera, as in "Rectify by
Lines": at least two lines of a direction), in the same resampling. The result is the largest
rectangle without empty areas (rectilinear: for a strong barrel distortion wider than the photo),
the whole image (larger) or the same size with the borders cropped. The calibration is saved and copied like the one from the
checkerboard, so that "Undistort with Calibration" corrects further photos of the same camera and
mode. For a strong distortion, k1 and k2 (the default) are usually needed: k1 alone folds back
before the image corners.

### Undistort with Calibration...

Removes the lens distortion of the current image (all slices) with a calibration file of OpenCV
(YAML, e.g. from "Calibrate Lens from Checkerboard" or "Calibrate Lens from Lines"). The result
is the largest rectangle without empty areas, the whole image (larger, at most 4 times the
pixels) or keeps the size of the image (the borders of a barrel distortion are cropped); an image of another size with the same aspect ratio
(e.g. a reduced copy) is corrected with the scaled calibration.

All tools transform all slices of a stack (8-bit, 16-bit, 32-bit, RGB, composite), with bilinear
or nearest neighbor interpolation (8-bit images with a color palette, e.g. palette PNGs, are
interpolated as RGB); pixels outside the source are 0 (NaN in 32-bit images). The
transform of the source pixels to the result pixels is stored in the result as the property
`Homography` (nine numbers, row by row; macro: `Property.get("Homography")`). The tools can be
recorded as macros.

## Install

Copy `BoofCV_SWT.jar` into the `plugins` folder of SWTImageJ and restart it. The jar contains
BoofCV and its libraries (about 8 MB).

## Build

Building needs a JDK 21 and Maven. SWTImageJ is not on Maven Central: copy the jar
`org.eclipse.swt.imagej_*.jar` from your SWTImageJ installation (folder `plugins`) to
`lib/org.eclipse.swt.imagej.jar`, or pass its location with `-Dswtimagej.jar=...`. Then

    mvn package

builds `target/BoofCV_SWT.jar`. `mvn package -Dswtimagej.plugins=/path/to/SWTImageJ/plugins`
also copies it there.

## Tests

`src/test/java/boofcvswt/RectifyCheck.java` checks the perspective tools with a synthetic facade seen in a
known perspective (run it with the SWTImageJ jar, the SWT jars and the BoofCV jars on the class
path):

| Check | Result |
|---|---|
| Lines (3 horizontal, 3 vertical): all grid lines of the facade afterwards | horizontal and vertical within 1e-13 px |
| Vertical lines only | verticals within 1e-13 px, horizontals still converge |
| Rectangle (corners in any order) | all window corners at their metric position within 1e-8 px |
| Auto Upright on the pixels (lines tilted up to 6.6°) | all grid lines within 0.3° |
| Register to Reference, SIFT and SURF (with noise) | window corners back on the reference within 0.1 px |

`src/test/java/boofcvswt/StitchCheck.java` checks the stitching with photos of a synthetic texture
(8 photos in a 2 x 4 grid, 900 x 700, each with a known rotation, scale, perspective and
brightness) and 6 scanned tiles (shifts only). The error is the largest distance to the true
position in the overlaps:

| Check | Result |
|---|---|
| SIFT, pairs only (chained transforms) | 1.2 px, image corners 2.2 px |
| SIFT, all overlaps adjusted | 1.2 px, image corners 1.3 px (RMS of the matches 0.47 -> 0.41 px) |
| SURF, adjusted, seams | 1.7 px |
| Tie points only (10 per overlap, 0.3 px noise), perspective | 6.8 px |
| SIFT and tie points, one photo without features (blurred) | placed by its tie points, 2.0 px (without them not placed) |
| Stacks (3 planes) | stitched plane by plane |
| Tiles, SIFT, shift | 0.02 px |
| Tiles, 4 tie points per overlap, shift / rotation and scale | 0.31 px / 0.71 px |

`src/test/java/boofcvswt/CalibrationCheck.java` checks the lens calibration with 18 synthetic photos
of a checkerboard (1280 x 960) taken by a camera with a known lens (focal length 1100 px, strong
barrel distortion, rendered with the distortion model of BoofCV, with blur and noise):

| Check | Result |
|---|---|
| Distortion model of the plugin against BoofCV | the same within 1e-11 |
| Calibration | RMS reprojection error 0.08 px, focal length within 0.03 %, principal point within 0.3 px |
| Straight lines across the image after the correction (bent by 17 px before) | straight within 0.07 px |
| Undistorted photo: the corners of the board on straight rows | within 0.11 px |
| Detection on copies reduced to 800 px | focal length within 0.05 % |
| YAML of OpenCV (own files and the calibration sample of OpenCV) | read back unchanged |

`src/test/java/boofcvswt/LineCalibrationCheck.java` checks the calibration from lines with 11 synthetic
lines straight in the scene (horizontal, vertical, oblique, 12 points each), bent by a strong barrel
distortion (2352 x 1568, k1 -0.32, k2 0.07, up to 52 px RMS away from a straight line):

| Check | Result |
|---|---|
| k1, k2, points with 0.3 px noise | straight within 0.33 px, k1 and k2 within 1e-4, correction within 1.2 px of the true one |
| Without noise | straight within 1e-12 px, the true correction within 1e-11 px |
| Distortion center shifted by 29 px, fitted | center within 0.6 px, straight within 0.28 px (with the image center: 2.5 px) |
| k1 only | k1 within 2e-4 |
| Too few points, distortion that folds back inside the image | refused |
| Whole undistorted image | the source values at the undistorted positions, within 0.001 |
| 8-bit image with a color palette | interpolated as RGB (no mixed palette indexes) |
| Tilted camera (converging grid lines), lens and perspective | lines straight within 1e-11 px and within 1e-13 deg of the image axes |
| Largest rectangle without empty areas (with and without the perspective) | no empty pixels |

## License

Eclipse Public License 2.0 (see `LICENSE`). The libraries in the jar are listed in
`THIRD-PARTY-NOTICES.md`.
