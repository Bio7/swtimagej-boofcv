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
		Calibration c = scaled(imp.getWidth(), imp.getHeight());
		return Warp.apply(imp, (u, v, p) -> {
			double[] d = c.distort((u - 0.5 - c.cx) / c.fx, (v - 0.5 - c.cy) / c.fy);
			p[0] = d[0] * c.fx + c.cx + 0.5;
			p[1] = d[1] * c.fy + c.cy + 0.5;
			return Double.isFinite(p[0]) && Double.isFinite(p[1]);
		}, imp.getWidth(), imp.getHeight(), bilinear, Tools.title(imp, "_undistorted"));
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
