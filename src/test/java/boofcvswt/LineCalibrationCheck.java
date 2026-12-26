package boofcvswt;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Locale;
import java.util.Random;

import ij.ImagePlus;
import ij.process.FloatProcessor;

/**
 * Checks the lens calibration from lines with synthetic lines straight in the scene, bent by a known
 * strong barrel distortion (image of a drone camera, 2352 x 1568): the straightness after the
 * correction, the correction compared with the true one, the fitted center, the refusals, the fold
 * of the model, the whole undistorted image and the YAML file.
 * Run: java -cp ... boofcvswt.LineCalibrationCheck
 */
public class LineCalibrationCheck {

	static final int W = 2352, H = 1568;
	static final double F = Math.hypot(W, H) / 2;

	static int failures;

	public static void main(String[] args) throws Exception {
		/* 1. k1 and k2 with the image center, noise 0.3 px */
		Calibration truth = new Calibration(W, H, F, F, (W - 1) / 2.0, (H - 1) / 2.0, -0.32, 0.07, 0, 0, 0, Double.NaN);
		List<double[][]> lines = lines(truth, 12, 0.3, 1);
		LineCalibration.Result r = LineCalibration.calibrate(lines, W, H, 2, false);
		double dev = deviation(r.calibration(), truth);
		check(String.format(Locale.ROOT, "1. k1, k2 (image center): straightness %.2f -> %.3f px, k1 %.5f (true -0.32), k2 %.5f (true 0.07), correction within %.2f px of the true one, %d iterations",
				r.rmsBefore(), r.rmsAfter(), r.calibration().k1(), r.calibration().k2(), dev, r.iterations()), r.rmsAfter() < 0.4 && r.rmsBefore() > 10 && dev < 1.5);

		/* 2. without noise: exact */
		r = LineCalibration.calibrate(lines(truth, 12, 0, 1), W, H, 2, false);
		dev = deviation(r.calibration(), truth);
		check(String.format(Locale.ROOT, "2. without noise: straightness %.2e px, correction within %.2e px", r.rmsAfter(), dev), r.rmsAfter() < 1e-3 && dev < 0.01);

		/* 3. a shifted distortion center */
		Calibration shifted = new Calibration(W, H, F, F, (W - 1) / 2.0 + 25, (H - 1) / 2.0 - 15, -0.32, 0.07, 0, 0, 0, Double.NaN);
		List<double[][]> sl = lines(shifted, 12, 0.3, 2);
		r = LineCalibration.calibrate(sl, W, H, 2, true);
		double dc = Math.hypot(r.calibration().cx() - shifted.cx(), r.calibration().cy() - shifted.cy());
		dev = deviation(r.calibration(), shifted);
		LineCalibration.Result fixed = LineCalibration.calibrate(sl, W, H, 2, false);
		check(String.format(Locale.ROOT, "3. fitted center: %.1f, %.1f (true %.1f, %.1f, off %.1f px), straightness %.3f px (fixed center: %.3f px), correction within %.2f px",
				r.calibration().cx(), r.calibration().cy(), shifted.cx(), shifted.cy(), dc, r.rmsAfter(), fixed.rmsAfter(), dev), dc < 5 && r.rmsAfter() < 0.4 && fixed.rmsAfter() > 2 * r.rmsAfter() && dev < 3);

		/* 4. k1 only for a lens with k1 only */
		Calibration k1only = new Calibration(W, H, F, F, (W - 1) / 2.0, (H - 1) / 2.0, -0.12, 0, 0, 0, 0, Double.NaN);
		r = LineCalibration.calibrate(lines(k1only, 8, 0.3, 3), W, H, 1, false);
		check(String.format(Locale.ROOT, "4. k1 only: k1 %.5f (true -0.12), straightness %.3f px", r.calibration().k1(), r.rmsAfter()), Math.abs(r.calibration().k1() + 0.12) < 0.002);

		/* 5. refusals: too few points */
		boolean refused = false;
		try {
			LineCalibration.calibrate(List.<double[][]>of(new double[][] { { 10, 10 }, { 50, 12 }, { 90, 10 } }), W, H, 3, true);
		} catch (IllegalArgumentException e) {
			refused = e.getMessage().startsWith("Too few points");
		}
		check("5. too few points for 5 parameters refused", refused);

		/* 6. the fold of the model */
		Calibration folded = new Calibration(W, H, F, F, (W - 1) / 2.0, (H - 1) / 2.0, -0.6, 0, 0, 0, 0, Double.NaN);
		check(String.format(Locale.ROOT, "6. fold: k1 -0.6 folds at r %.3f (expected %.3f), not invertible in the image: %b; the true lens is invertible: %b", folded.foldRadius(),
				Math.sqrt(1 / 1.8), !folded.invertibleInImage(), truth.invertibleInImage()),
				Math.abs(folded.foldRadius() - Math.sqrt(1 / 1.8)) < 2e-3 && !folded.invertibleInImage() && truth.invertibleInImage());

		/* 7. the whole undistorted image: a pixel at the undistorted position of a source position has its value */
		int w = 600, h = 400;
		Calibration small = truth.scaled(w, h);
		float[] px = new float[w * h];
		for (int y = 0; y < h; y++) {
			for (int x = 0; x < w; x++) {
				px[y * w + x] = x + 2 * y;
			}
		}
		ImagePlus src = new ImagePlus("ramp", new FloatProcessor(w, h, px));
		int[] b = small.wholeBounds(w, h, 4);
		ImagePlus whole = small.undistortImage(src, true, b);
		double maxErr = 0;
		int tested = 0;
		Random rnd = new Random(5);
		for (int i = 0; i < 400; i++) {
			double sx = 5 + rnd.nextDouble() * (w - 11), sy = 5 + rnd.nextDouble() * (h - 11);
			double[] u = small.undistortPixel(sx, sy);
			double ox = u[0] + 0.5 - b[0], oy = u[1] + 0.5 - b[1];
			if (ox < 1 || oy < 1 || ox > b[2] - 2 || oy > b[3] - 2) {
				continue;
			}
			double v = whole.getProcessor().getInterpolatedValue(ox - 0.5, oy - 0.5);
			maxErr = Math.max(maxErr, Math.abs(v - (sx + 2 * sy)));
			tested++;
		}
		boolean bigger = b[2] > w && b[3] > h && (double) b[2] * b[3] <= 4.01 * w * h;
		check(String.format(Locale.ROOT, "7. whole image %d x %d (source %d x %d, offset %d, %d): %d positions within %.3f of the source value", b[2], b[3], w, h, b[0], b[1], tested, maxErr),
				bigger && tested > 300 && maxErr < 0.6);
		int[] capped = small.wholeBounds(w, h, 1.5);
		check(String.format(Locale.ROOT, "   reduced to 1.5 times the pixels: %d x %d (%.2f)", capped[2], capped[3], (double) capped[2] * capped[3] / (w * h)),
				(double) capped[2] * capped[3] <= 1.52 * w * h);

		/* 8. YAML */
		Path f = Files.createTempFile("lens", ".yaml");
		r.calibration().write(f, "test");
		Calibration back = Calibration.read(f);
		Files.delete(f);
		check("8. YAML read back unchanged", back.equals(r.calibration()));

		/* 9. an indexed color image (palette: 0 red, 255 blue, all other indexes random colors with green) is interpolated as RGB */
		byte[] rr = new byte[256], gg = new byte[256], bb = new byte[256];
		Random pal = new Random(9);
		for (int i = 1; i < 255; i++) {
			rr[i] = (byte) pal.nextInt(256);
			gg[i] = (byte) (1 + pal.nextInt(255));
			bb[i] = (byte) pal.nextInt(256);
		}
		rr[0] = (byte) 255;
		bb[255] = (byte) 255;
		ij.process.ByteProcessor bp = new ij.process.ByteProcessor(w, h);
		for (int y = 0; y < h; y++) {
			for (int x = w / 2; x < w; x++) {
				bp.set(x, y, 255);
			}
		}
		bp.setColorModel(new java.awt.image.IndexColorModel(8, 256, rr, gg, bb));
		ImagePlus indexed = new ImagePlus("indexed", bp);
		ImagePlus ir = small.undistortImage(indexed, true);
		int green = 0, mixed = 0;
		int[] rgb = (int[]) ir.getProcessor().convertToRGB().getPixels();
		for (int v : rgb) {
			int cr = (v >> 16) & 255, cg = (v >> 8) & 255, cb = v & 255;
			green += cg > 0 ? 1 : 0;
			mixed += cr > 0 && cb > 0 ? 1 : 0;
		}
		check(String.format(Locale.ROOT, "9. indexed colors: result RGB %b, %d green pixels (index interpolation), %d red-blue mixtures at the edge",
				ir.getType() == ImagePlus.COLOR_RGB, green, mixed), ir.getType() == ImagePlus.COLOR_RGB && green == 0 && mixed > 0);

		/* 10. a tilted camera: the lines of a rectangular grid converge; lens and perspective corrected, the largest rectangle without empty areas */
		double cxT = (W - 1) / 2.0, cyT = (H - 1) / 2.0;
		Homography tilt = Homography.translation(cxT, cyT).times(new Homography(1, 0.03, 0, -0.02, 1, 0, 6e-5, -9e-5, 1)).times(Homography.translation(-cxT, -cyT));
		List<double[][]> tl = lines(truth, 12, 0, 4, tilt);
		r = LineCalibration.calibrate(tl, W, H, 2, false);
		List<double[][]> ijLines = new ArrayList<>();
		for (double[][] l : tl) {
			double[][] q = new double[l.length][];
			for (int i = 0; i < l.length; i++) {
				q[i] = new double[] { l[i][0] + 0.5, l[i][1] + 0.5 };
			}
			ijLines.add(q);
		}
		Homography persp = Calibrate_Lens_Lines.perspective(r.calibration(), ijLines, W, H);
		double maxAngle = 0, maxOff = 0;
		for (double[][] l : ijLines) {
			double[][] e = new double[l.length][];
			for (int i = 0; i < l.length; i++) {
				double[] u = r.calibration().undistortPixel(l[i][0] - 0.5, l[i][1] - 0.5);
				e[i] = persp.apply(u[0] + 0.5, u[1] + 0.5);
			}
			double dx = e[e.length - 1][0] - e[0][0], dy = e[e.length - 1][1] - e[0][1];
			maxAngle = Math.max(maxAngle, Math.toDegrees(Math.atan2(Math.min(Math.abs(dx), Math.abs(dy)), Math.max(Math.abs(dx), Math.abs(dy)))));
			for (double v : LineCalibration.distances(e)) {
				maxOff = Math.max(maxOff, Math.abs(v));
			}
		}
		check(String.format(Locale.ROOT, "10. tilted camera: straightness %.2f -> %.1e px, after the perspective all lines within %.1e deg of the axes and %.1e px of straight", r.rmsBefore(),
				r.rmsAfter(), maxAngle, maxOff), persp != null && r.rmsAfter() < 1e-3 && maxAngle < 1e-3 && maxOff < 1e-2);
		int[] ib = r.calibration().innerBounds(600, 400, null);
		int[] ibp = Calibrate_Lens_Lines.bounds(r.calibration().scaled(600, 400), 0, 600, 400, scaledPerspective(persp, 600.0 / W));
		int nan = 0, nanWhole = 0;
		ImagePlus ones = new ImagePlus("ones", new FloatProcessor(600, 400, filled(600 * 400)));
		for (float v : (float[]) r.calibration().undistortImage(ones, true, ibp, scaledPerspective(persp, 600.0 / W)).getProcessor().getPixels()) {
			nan += Float.isNaN(v) ? 1 : 0;
		}
		int[] wb = r.calibration().wholeBounds(600, 400, 4, scaledPerspective(persp, 600.0 / W));
		for (float v : (float[]) r.calibration().undistortImage(ones, true, wb, scaledPerspective(persp, 600.0 / W)).getProcessor().getPixels()) {
			nanWhole += Float.isNaN(v) ? 1 : 0;
		}
		check(String.format(Locale.ROOT, "   largest rectangle: %d x %d without perspective, %d x %d with it: %d empty pixels (whole image %d x %d: %d empty)", ib[2], ib[3], ibp[2], ibp[3], nan,
				wb[2], wb[3], nanWhole), nan == 0 && nanWhole > 0 && ibp[2] > 600 && ib[2] > 600);

		System.out.println(failures == 0 ? "All checks passed." : failures + " check(s) failed.");
		System.exit(failures == 0 ? 0 : 1);
	}

	/**
	 * Lines straight in the scene through the image (horizontal, vertical and oblique, also near the
	 * edges), bent by the lens: points along each line in the undistorted image, distorted, kept
	 * inside the image, with Gaussian noise.
	 */
	static List<double[][]> lines(Calibration c, int pointsPerLine, double noise, long seed) {
		return lines(c, pointsPerLine, noise, seed, null);
	}

	/** The same seen with a tilted camera: the homography (OpenCV pixel coordinates) before the lens; no oblique lines. */
	static List<double[][]> lines(Calibration c, int pointsPerLine, double noise, long seed, Homography tilt) {
		Random rnd = new Random(seed);
		List<double[][]> out = new ArrayList<>();
		/* the undistorted image is larger than the image for a barrel distortion: lines over it */
		double[][] defs = { { 0.08, 0 }, { 0.25, 0 }, { 0.5, 0 }, { 0.8, 0 }, { 0.93, 0 }, { 0.06, 1 }, { 0.3, 1 }, { 0.7, 1 }, { 0.94, 1 }, { 0.2, 2 }, { 0.6, 2 } };
		for (double[] d : defs) {
			if (tilt != null && d[1] == 2) {
				continue;
			}
			List<double[]> pts = new ArrayList<>();
			for (int i = 0; i <= 400 && pts.size() < 400; i++) {
				double t = i / 400.0, x, y;
				if (d[1] == 0) {
					/* horizontal in the scene, at a height through the image */
					x = -0.3 * W + t * 1.6 * W;
					y = d[0] * H;
				} else if (d[1] == 1) {
					x = d[0] * W;
					y = -0.3 * H + t * 1.6 * H;
				} else {
					x = -0.2 * W + t * 1.4 * W;
					y = d[0] * H + (t - 0.5) * 0.5 * H;
				}
				/* the scene line through the undistorted image (scaled about the center so that it reaches the corners) */
				double ux = c.cx() + (x - c.cx()) * 1.3, uy = c.cy() + (y - c.cy()) * 1.3;
				if (tilt != null) {
					double[] tp = tilt.apply(ux, uy);
					ux = tp[0];
					uy = tp[1];
				}
				double[] dn = c.distort((ux - c.cx()) / c.fx(), (uy - c.cy()) / c.fy());
				double px = dn[0] * c.fx() + c.cx(), py = dn[1] * c.fy() + c.cy();
				double r2 = Math.pow((ux - c.cx()) / c.fx(), 2) + Math.pow((uy - c.cy()) / c.fy(), 2);
				if (r2 < c.foldRadius() * c.foldRadius() && px >= 0 && py >= 0 && px <= W - 1 && py <= H - 1) {
					pts.add(new double[] { px, py });
				}
			}
			if (pts.size() < pointsPerLine) {
				continue;
			}
			double[][] l = new double[pointsPerLine][];
			for (int i = 0; i < pointsPerLine; i++) {
				double[] q = pts.get((int) Math.round(i * (pts.size() - 1.0) / (pointsPerLine - 1)));
				l[i] = new double[] { q[0] + noise * rnd.nextGaussian(), q[1] + noise * rnd.nextGaussian() };
			}
			out.add(l);
		}
		return out;
	}

	/* the homography for an image reduced by the factor f (pixel coordinates with the origin at the upper left corner) */
	static Homography scaledPerspective(Homography h, double f) {
		return Homography.scaling(f, f).times(h).times(Homography.scaling(1 / f, 1 / f));
	}

	static float[] filled(int n) {
		float[] a = new float[n];
		java.util.Arrays.fill(a, 1f);
		return a;
	}

	/* the largest difference of the corrected positions of the fitted and the true lens over the image (pixels) */
	static double deviation(Calibration fit, Calibration truth) {
		double max = 0;
		for (int i = 0; i <= 40; i++) {
			for (int j = 0; j <= 40; j++) {
				double x = i * (W - 1) / 40.0, y = j * (H - 1) / 40.0;
				double[] a = fit.undistortPixel(x, y), b = truth.undistortPixel(x, y);
				max = Math.max(max, a == null || b == null ? Double.POSITIVE_INFINITY : Math.hypot(a[0] - b[0], a[1] - b[1]));
			}
		}
		return max;
	}

	static void check(String what, boolean ok) {
		System.out.println((ok ? "PASS " : "FAIL ") + what);
		if (!ok) {
			failures++;
		}
	}
}
