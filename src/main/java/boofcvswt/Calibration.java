package boofcvswt;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Locale;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

import ij.ImagePlus;

/**
 * The calibration of a camera: the focal lengths and the principal point in pixels and the radial
 * (k1, k2, k3) and tangential (p1, p2) distortion of normalized image coordinates (Brown-Conrady,
 * the model of OpenCV and BoofCV). As in OpenCV, the principal point is in pixel coordinates with
 * the center of the first pixel at 0 (add 0.5 for coordinates with the origin at the upper left
 * corner of the image, as in ImageJ selections and GDAL).
 *
 * @param rms the root mean square reprojection error of the calibration in pixels (NaN: unknown)
 */
public record Calibration(int width, int height, double fx, double fy, double cx, double cy, double k1, double k2, double k3, double p1, double p2, double rms) {

	/** The distorted normalized coordinates of undistorted normalized coordinates. */
	public double[] distort(double x, double y) {
		double r2 = x * x + y * y, radial = 1 + r2 * (k1 + r2 * (k2 + r2 * k3));
		return new double[] { x * radial + 2 * p1 * x * y + p2 * (r2 + 2 * x * x), y * radial + p1 * (r2 + 2 * y * y) + 2 * p2 * x * y };
	}

	/** The undistorted normalized coordinates of distorted normalized coordinates (Newton iterations). */
	public double[] undistort(double xd, double yd) {
		double x = xd, y = yd;
		for (int i = 0; i < 30; i++) {
			double[] d = distort(x, y);
			double ex = d[0] - xd, ey = d[1] - yd;
			if (ex * ex + ey * ey < 1e-24) {
				break;
			}
			/* the numerical Jacobian */
			double e = 1e-7;
			double[] dx = distort(x + e, y), dy = distort(x, y + e);
			double a = (dx[0] - d[0]) / e, b = (dy[0] - d[0]) / e, c = (dx[1] - d[1]) / e, dd = (dy[1] - d[1]) / e;
			double det = a * dd - b * c;
			if (det == 0 || !Double.isFinite(det)) {
				break;
			}
			x -= (dd * ex - b * ey) / det;
			y -= (-c * ex + a * ey) / det;
		}
		return new double[] { x, y };
	}

	/**
	 * The calibration for images of another size with the same aspect ratio (e.g., a reduced copy).
	 *
	 * @throws IllegalArgumentException if the aspect ratio differs by more than 1 %
	 */
	public Calibration scaled(int w, int h) {
		if (w == width && h == height) {
			return this;
		}
		double sx = (double) w / width, sy = (double) h / height;
		if (Math.abs(sx / sy - 1) > 0.01) {
			throw new IllegalArgumentException("The image (" + w + " x " + h + ") does not have the aspect ratio of the calibration images (" + width + " x " + height + ").");
		}
		/* scaled about the upper left corner of the image (pixel centers at 0.5) */
		return new Calibration(w, h, fx * sx, fy * sy, (cx + 0.5) * sx - 0.5, (cy + 0.5) * sy - 0.5, k1, k2, k3, p1, p2, rms * Math.sqrt(sx * sy));
	}

	/** The image without the lens distortion (same size and principal point, all slices). */
	public ImagePlus undistortImage(ImagePlus imp, boolean bilinear) {
		return undistortImage(imp, bilinear, null);
	}

	/**
	 * The image without the lens distortion (all slices).
	 *
	 * @param bounds the part of the undistorted image {left, top, width, height} in pixels of the
	 *               undistorted image with the size of the source (e.g., from {@link #wholeBounds});
	 *               null: the size of the source
	 */
	public ImagePlus undistortImage(ImagePlus imp, boolean bilinear, int[] bounds) {
		return undistortImage(imp, bilinear, bounds, null);
	}

	/**
	 * The image without the lens distortion and then transformed by a homography (e.g., the
	 * perspective correction of lines straightened by the calibration), in one resampling.
	 *
	 * @param bounds the part of the result {left, top, width, height} in pixels of the (transformed)
	 *               undistorted image with the size of the source; null: the size of the source
	 * @param after  the homography of the undistorted image to the result (pixel coordinates with the
	 *               origin at the upper left corner of the image), null: none
	 */
	public ImagePlus undistortImage(ImagePlus imp, boolean bilinear, int[] bounds, Homography after) {
		Calibration c = scaled(imp.getWidth(), imp.getHeight());
		int[] b = bounds != null ? bounds : new int[] { 0, 0, imp.getWidth(), imp.getHeight() };
		Homography back = after == null ? null : after.inverse();
		/* the side of the horizon of the result (w of the homogeneous coordinates as at its center) */
		double side = back == null ? 1 : Math.signum(back.w(b[0] + b[2] / 2.0, b[1] + b[3] / 2.0));
		/* beyond the fold of the model the distortion turns back (mirrored content): no source */
		double fold = c.foldRadius();
		return Warp.apply(imp, (u, v, p) -> {
			double ux = u + b[0], uy = v + b[1];
			if (back != null) {
				if (back.w(ux, uy) * side <= 0) {
					return false;
				}
				double[] q = back.apply(ux, uy);
				ux = q[0];
				uy = q[1];
			}
			double x = (ux - 0.5 - c.cx) / c.fx, y = (uy - 0.5 - c.cy) / c.fy;
			if (x * x + y * y >= fold * fold) {
				return false;
			}
			double[] d = c.distort(x, y);
			p[0] = d[0] * c.fx + c.cx + 0.5;
			p[1] = d[1] * c.fy + c.cy + 0.5;
			return Double.isFinite(p[0]) && Double.isFinite(p[1]);
		}, b[2], b[3], bilinear, Tools.title(imp, "_undistorted"));
	}

	/**
	 * The undistorted position of a pixel position (pixel centers at integers, as the principal
	 * point), or null if the model has no undistorted position for it (beyond a fold of the
	 * distortion).
	 */
	public double[] undistortPixel(double x, double y) {
		return undistortPixel(x, y, p1 == 0 && p2 == 0 ? foldRadius() : Double.NaN);
	}

	/**
	 * @param fold the fold radius ({@link #foldRadius}) for a radial distortion (computed once for
	 *             many points), NaN for the general model
	 */
	double[] undistortPixel(double x, double y, double fold) {
		double xd = (x - cx) / fx, yd = (y - cy) / fy;
		if (!Double.isNaN(fold)) {
			double rd = Math.hypot(xd, yd);
			if (rd == 0) {
				return new double[] { cx, cy };
			}
			double r = undistortRadius(rd, fold);
			if (Double.isNaN(r)) {
				return null;
			}
			return new double[] { xd * r / rd * fx + cx, yd * r / rd * fy + cy };
		}
		double[] u = undistort(xd, yd);
		double[] d = distort(u[0], u[1]);
		if (!Double.isFinite(u[0]) || !Double.isFinite(u[1]) || Math.hypot(d[0] - xd, d[1] - yd) > 1e-9 * (1 + Math.hypot(xd, yd))) {
			return null;
		}
		return new double[] { u[0] * fx + cx, u[1] * fy + cy };
	}

	/**
	 * The normalized undistorted radius where the radial distortion stops growing (beyond it the
	 * model folds back and is not invertible), or infinity if it grows up to a radius of 10.
	 */
	public double foldRadius() {
		/* the first zero of the derivative 1 + 3 k1 r^2 + 5 k2 r^4 + 7 k3 r^6 */
		double step = 0.005, lo = 0;
		for (double r = step; r <= 10 + 1e-9; r += step) {
			if (radialSlope(r) <= 0) {
				double hi = r;
				for (int i = 0; i < 60; i++) {
					double m = (lo + hi) / 2;
					if (radialSlope(m) > 0) {
						lo = m;
					} else {
						hi = m;
					}
				}
				return lo;
			}
			lo = r;
		}
		return Double.POSITIVE_INFINITY;
	}

	private double radialSlope(double r) {
		double s = r * r;
		return 1 + s * (3 * k1 + s * (5 * k2 + s * 7 * k3));
	}

	private double radial(double r) {
		double s = r * r;
		return r * (1 + s * (k1 + s * (k2 + s * k3)));
	}

	/*
	 * The undistorted radius of a distorted radius on the increasing branch of the radial distortion
	 * (Newton safeguarded by bisection), NaN beyond the fold
	 */
	private double undistortRadius(double rd, double fold) {
		double lo = 0, hi;
		if (Double.isInfinite(fold)) {
			hi = Math.max(rd, 1e-3);
			while (radial(hi) < rd) {
				hi *= 2;
				if (hi > 1e6) {
					return Double.NaN;
				}
			}
		} else {
			hi = fold;
			if (radial(hi) <= rd) {
				return Double.NaN;
			}
		}
		double r = Math.min(Math.max(rd, lo), hi);
		for (int i = 0; i < 100; i++) {
			double g = radial(r) - rd;
			if (g > 0) {
				hi = r;
			} else {
				lo = r;
			}
			double d = radialSlope(r), n = d > 0 ? r - g / d : Double.NaN;
			double next = n > lo && n < hi ? n : (lo + hi) / 2;
			if (Math.abs(next - r) < 1e-15 * (1 + r)) {
				return next;
			}
			r = next;
		}
		return r;
	}

	/**
	 * True if the distortion is invertible over the whole image: the fold of the model (if any) lies
	 * beyond the image corners.
	 */
	public boolean invertibleInImage() {
		double f = foldRadius();
		if (Double.isInfinite(f)) {
			return true;
		}
		double f2 = f * f, foldD = f * (1 + f2 * (k1 + f2 * (k2 + f2 * k3)));
		double[][] corners = { { -0.5, -0.5 }, { width - 0.5, -0.5 }, { -0.5, height - 0.5 }, { width - 0.5, height - 0.5 } };
		for (double[] q : corners) {
			if (Math.hypot((q[0] - cx) / fx, (q[1] - cy) / fy) >= foldD) {
				return false;
			}
		}
		return true;
	}

	/**
	 * The undistorted border of the source (n points per side) in pixel coordinates with the origin
	 * at the upper left corner of the image, transformed by a homography (null: none), or null if a
	 * point of the border has no undistorted position.
	 */
	private double[][] border(int w, int h, int n, Homography after) {
		Calibration c = scaled(w, h);
		double fold = c.p1 == 0 && c.p2 == 0 ? c.foldRadius() : Double.NaN;
		double[][] border = new double[4 * (n + 1)][];
		int k = 0;
		double side = after == null ? 1 : Math.signum(after.w(c.cx + 0.5, c.cy + 0.5));
		for (int i = 0; i <= n; i++) {
			double tx = -0.5 + i * (double) w / n, ty = -0.5 + i * (double) h / n;
			for (double[] q : new double[][] { { tx, -0.5 }, { tx, h - 0.5 }, { -0.5, ty }, { w - 0.5, ty } }) {
				double[] u = c.undistortPixel(q[0], q[1], fold);
				if (u == null) {
					return null;
				}
				double[] e = { u[0] + 0.5, u[1] + 0.5 };
				if (after != null) {
					if (after.w(e[0], e[1]) * side <= 0) {
						return null;
					}
					e = after.apply(e[0], e[1]);
				}
				border[k++] = e;
			}
		}
		return border;
	}

	/** {@link #innerBounds(int, int, Homography)} without a homography. */
	public int[] innerBounds(int w, int h) {
		return innerBounds(w, h, null);
	}

	/**
	 * The bounds {left, top, width, height} of the largest rectangle about the principal point that
	 * lies inside the undistorted image (no empty areas), in pixels of the undistorted image with the
	 * size of the source, transformed by a homography (null: none). For a barrel distortion the
	 * middles of the borders limit it, so that it is wider than the source for a strong distortion.
	 * Null if the border of the source has no undistorted position.
	 */
	public int[] innerBounds(int w, int h, Homography after) {
		double[][] border = border(w, h, 256, after);
		if (border == null) {
			return null;
		}
		Calibration c = scaled(w, h);
		double[] center = { c.cx + 0.5, c.cy + 0.5 };
		if (after != null) {
			center = after.apply(center[0], center[1]);
		}
		/*
		 * the best rectangle about the principal point, then about centers around it (the undistorted
		 * image is not symmetric about it, e.g. after a perspective correction): a coarse grid over 20 %
		 * of the image size, then a finer one about the best center
		 */
		double[] best = rectangle(border, center[0], center[1], 400);
		double step = 0.4 * Math.max(w, h) / 14;
		for (int pass = 0; pass < 3; pass++) {
			double bx = best[0], by = best[1];
			for (int i = -7; i <= 7; i++) {
				for (int j = -7; j <= 7; j++) {
					double[] r = rectangle(border, bx + i * step, by + j * step, 100);
					if (r[2] * r[3] > best[2] * best[3]) {
						best = r;
					}
				}
			}
			step /= 7;
		}
		best = rectangle(border, best[0], best[1], 800);
		/* rounded inwards */
		int left = (int) Math.ceil(best[0] - best[2]), top = (int) Math.ceil(best[1] - best[3]);
		int right = (int) Math.floor(best[0] + best[2]), bottom = (int) Math.floor(best[1] + best[3]);
		return new int[] { left, top, Math.max(1, right - left), Math.max(1, bottom - top) };
	}

	/*
	 * The largest rectangle {center x, center y, half width, half height} about a center without a
	 * border point inside: with the half sides s sqrt(r), s / sqrt(r) it contains a point if s >
	 * max(|x| / sqrt(r), |y| sqrt(r)); the largest s of each aspect ratio r, the largest area over r.
	 * The center must lie inside the border (a ray to the right crosses it an odd number of times),
	 * else the area is 0.
	 */
	private static double[] rectangle(double[][] border, double cx, double cy, int ratios) {
		if (!inside(border, cx, cy)) {
			return new double[] { cx, cy, 0, 0 };
		}
		double best = -1, bestA = 0, bestB = 0;
		for (int i = 0; i <= ratios; i++) {
			double r = Math.exp(Math.log(0.125) + i * Math.log(64) / ratios), sr = Math.sqrt(r), s = Double.MAX_VALUE;
			for (double[] q : border) {
				s = Math.min(s, Math.max(Math.abs(q[0] - cx) / sr, Math.abs(q[1] - cy) * sr));
			}
			if (s * s > best) {
				best = s * s;
				bestA = s * sr;
				bestB = s / sr;
			}
		}
		return new double[] { cx, cy, bestA, bestB };
	}

	/* the border points (4 sides, n + 1 points each, in the order of border()) as a closed polygon: point inside */
	private static boolean inside(double[][] border, double x, double y) {
		int n = border.length / 4;
		/* top left to right, right top to bottom, bottom right to left, left bottom to top */
		double[][] poly = new double[4 * n][];
		for (int i = 0; i < n; i++) {
			poly[i] = border[4 * i];
			poly[n + i] = border[4 * i + 3];
			poly[2 * n + i] = border[4 * (n - 1 - i) + 1];
			poly[3 * n + i] = border[4 * (n - 1 - i) + 2];
		}
		boolean in = false;
		for (int i = 0, j = poly.length - 1; i < poly.length; j = i++) {
			if ((poly[i][1] > y) != (poly[j][1] > y) && x < (poly[j][0] - poly[i][0]) * (y - poly[i][1]) / (poly[j][1] - poly[i][1]) + poly[i][0]) {
				in = !in;
			}
		}
		return in;
	}

	/** {@link #wholeBounds(int, int, double, Homography)} without a homography. */
	public int[] wholeBounds(int w, int h, double maxFactor) {
		return wholeBounds(w, h, maxFactor, null);
	}

	/**
	 * The bounds {left, top, width, height} of the whole undistorted image (the border of the source)
	 * in pixels of the undistorted image with the size of the source, transformed by a homography
	 * (null: none), reduced about its center to at most {@code maxFactor} times the pixels of the
	 * source (the corners of a strong barrel distortion stretch far out). Null if the border of the
	 * source has no undistorted position.
	 */
	public int[] wholeBounds(int w, int h, double maxFactor, Homography after) {
		double[][] border = border(w, h, 256, after);
		if (border == null) {
			return null;
		}
		double minX = Double.MAX_VALUE, minY = Double.MAX_VALUE, maxX = -Double.MAX_VALUE, maxY = -Double.MAX_VALUE;
		for (double[] q : border) {
			minX = Math.min(minX, q[0]);
			maxX = Math.max(maxX, q[0]);
			minY = Math.min(minY, q[1]);
			maxY = Math.max(maxY, q[1]);
		}
		double bw = maxX - minX, bh = maxY - minY, f = Math.sqrt(maxFactor * w * h / (bw * bh));
		if (f < 1) {
			double mx = (minX + maxX) / 2, my = (minY + maxY) / 2;
			bw *= f;
			bh *= f;
			minX = mx - bw / 2;
			minY = my - bh / 2;
		}
		int left = (int) Math.floor(minX), top = (int) Math.floor(minY);
		return new int[] { left, top, (int) Math.ceil(minX + bw) - left, (int) Math.ceil(minY + bh) - top };
	}

	/** The largest displacement of the distortion at the image border in pixels. */
	public double maxDistortion() {
		double max = 0;
		for (int i = 0; i <= 64; i++) {
			double t = i / 64.0;
			double[][] pts = { { t * (width - 1), 0 }, { t * (width - 1), height - 1 }, { 0, t * (height - 1) }, { width - 1, t * (height - 1) } };
			for (double[] q : pts) {
				double[] u = undistort((q[0] - cx) / fx, (q[1] - cy) / fy);
				max = Math.max(max, Math.hypot((u[0] * fx + cx) - q[0], (u[1] * fy + cy) - q[1]));
			}
		}
		return max;
	}

	/** The horizontal and vertical field of view of the undistorted image in degrees. */
	public double[] fieldOfView() {
		return new double[] { Math.toDegrees(Math.atan((cx + 0.5) / fx) + Math.atan((width - cx - 0.5) / fx)), Math.toDegrees(Math.atan((cy + 0.5) / fy) + Math.atan((height - cy - 0.5) / fy)) };
	}

	/* ---------------------------------------------------------------- file */

	/** The calibration in the YAML format of OpenCV (camera_matrix, distortion_coefficients k1, k2, p1, p2, k3). */
	public String toYaml(String comment) {
		StringBuilder s = new StringBuilder("%YAML:1.0\n---\n");
		if (comment != null) {
			for (String line : comment.split("\n")) {
				s.append("# ").append(line).append('\n');
			}
		}
		s.append("image_width: ").append(width).append('\n');
		s.append("image_height: ").append(height).append('\n');
		s.append("camera_matrix: !!opencv-matrix\n   rows: 3\n   cols: 3\n   dt: d\n   data: [ ");
		s.append(num(fx)).append(", 0., ").append(num(cx)).append(", 0., ").append(num(fy)).append(", ").append(num(cy)).append(", 0., 0., 1. ]\n");
		s.append("distortion_coefficients: !!opencv-matrix\n   rows: 1\n   cols: 5\n   dt: d\n   data: [ ");
		s.append(num(k1)).append(", ").append(num(k2)).append(", ").append(num(p1)).append(", ").append(num(p2)).append(", ").append(num(k3)).append(" ]\n");
		if (Double.isFinite(rms)) {
			s.append("avg_reprojection_error: ").append(num(rms)).append('\n');
		}
		return s.toString();
	}

	public void write(Path file, String comment) throws IOException {
		Files.writeString(file, toYaml(comment), StandardCharsets.UTF_8);
	}

	private static final Pattern WIDTH = Pattern.compile("(?m)^\\s*image_width\\s*:\\s*(\\d+)");
	private static final Pattern HEIGHT = Pattern.compile("(?m)^\\s*image_height\\s*:\\s*(\\d+)");
	private static final Pattern RMS = Pattern.compile("(?m)^\\s*avg_reprojection_error\\s*:\\s*([-+0-9.eE]+)");

	/**
	 * Reads a calibration in the YAML format of OpenCV (as written by its calibration sample and by
	 * {@link #toYaml}). Distortion coefficients beyond k3 (the rational and thin prism models) must be 0.
	 */
	public static Calibration read(Path file) throws IOException {
		String s = Files.readString(file, StandardCharsets.UTF_8);
		double[] k = matrix(s, "camera_matrix");
		double[] d = matrix(s, "distortion_coefficients");
		Matcher w = WIDTH.matcher(s), h = HEIGHT.matcher(s), r = RMS.matcher(s);
		if (k == null || k.length != 9 || d == null || !w.find() || !h.find()) {
			throw new IOException("Not a camera calibration of OpenCV (image_width, image_height, camera_matrix, distortion_coefficients): " + file.getFileName());
		}
		if (d.length < 4) {
			throw new IOException("At least 4 distortion coefficients (k1, k2, p1, p2) are needed: " + file.getFileName());
		}
		for (int i = 5; i < d.length; i++) {
			if (d[i] != 0) {
				throw new IOException("The rational or thin prism distortion (coefficient " + (i + 1) + ") is not supported: " + file.getFileName());
			}
		}
		if (Math.abs(k[1]) > 1e-9 * Math.abs(k[0])) {
			throw new IOException("A camera matrix with skew is not supported: " + file.getFileName());
		}
		return new Calibration(Integer.parseInt(w.group(1)), Integer.parseInt(h.group(1)), k[0], k[4], k[2], k[5], d[0], d[1], d.length > 4 ? d[4] : 0, d[2], d[3],
				r.find() ? Double.parseDouble(r.group(1)) : Double.NaN);
	}

	/* the data of a matrix: "name: !!opencv-matrix ... data: [ ... ]" */
	private static double[] matrix(String s, String name) {
		Matcher m = Pattern.compile("(?s)(?m:^)\\s*" + name + "\\s*:.*?data\\s*:\\s*\\[([^\\]]*)\\]").matcher(s);
		if (!m.find()) {
			return null;
		}
		String[] parts = m.group(1).trim().split("[\\s,]+");
		double[] v = new double[parts.length];
		for (int i = 0; i < parts.length; i++) {
			v[i] = Double.parseDouble(parts[i]);
		}
		return v;
	}

	/* the shortest text that reads back as the same number */
	private static String num(double v) {
		return Double.toString(v);
	}

	@Override
	public String toString() {
		return String.format(Locale.ROOT, "%d x %d px, fx %.3f, fy %.3f, cx %.3f, cy %.3f, k1 %.6g, k2 %.6g, k3 %.6g, p1 %.6g, p2 %.6g", width, height, fx, fy, cx, cy, k1, k2, k3, p1, p2);
	}
}
