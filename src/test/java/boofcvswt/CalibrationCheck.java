package boofcvswt;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Locale;
import java.util.Random;

import boofcv.abst.fiducial.calib.ConfigGridDimen;
import boofcv.abst.geo.calibration.DetectSingleFiducialCalibration;
import boofcv.alg.distort.brown.LensDistortionBrown;
import boofcv.alg.geo.calibration.CalibrationObservation;
import boofcv.factory.fiducial.FactoryFiducialCalibration;
import boofcv.struct.calib.CameraPinholeBrown;
import boofcv.struct.distort.Point2Transform2_F64;
import georegression.struct.point.Point2D_F64;
import ij.ImagePlus;
import ij.ImageStack;
import ij.process.ByteProcessor;
import ij.process.FloatProcessor;
import ij.process.ImageProcessor;

/**
 * Checks the lens calibration with synthetic photos of a checkerboard taken by a camera with a
 * known lens (rendered with the distortion model of BoofCV): the calibrated values, the
 * straightness of lines after the correction, the YAML file and the undistorted image.
 * Run: java -cp ... boofcvswt.CalibrationCheck
 */
public class CalibrationCheck {

	static final int W = 1280, H = 960, ROWS = 7, COLS = 10;
	/* the true camera (pixel centers at integers, as in OpenCV and BoofCV) */
	static final Calibration TRUE = new Calibration(W, H, 1100, 1100, 652.4, 471.8, -0.25, 0.09, -0.012, 0.0008, -0.0005, Double.NaN);

	static int failures;

	public static void main(String[] args) throws Exception {
		CameraPinholeBrown boof = new CameraPinholeBrown(TRUE.fx(), TRUE.fy(), 0, TRUE.cx(), TRUE.cy(), W, H).fsetRadial(TRUE.k1(), TRUE.k2(), TRUE.k3())
				.fsetTangential(TRUE.p1(), TRUE.p2());
		LensDistortionBrown lens = new LensDistortionBrown(boof);

		/* 1. the distortion model is the one of BoofCV */
		Point2Transform2_F64 nToN = lens.distort_F64(false, false), backN = lens.undistort_F64(false, false);
		double maxD = 0, maxU = 0;
		Point2D_F64 q = new Point2D_F64();
		for (double y = -0.45; y <= 0.45; y += 0.05) {
			for (double x = -0.6; x <= 0.6; x += 0.05) {
				nToN.compute(x, y, q);
				double[] d = TRUE.distort(x, y);
				maxD = Math.max(maxD, Math.hypot(d[0] - q.x, d[1] - q.y));
				backN.compute(d[0], d[1], q);
				double[] u = TRUE.undistort(d[0], d[1]);
				maxU = Math.max(maxU, Math.hypot(u[0] - q.x, u[1] - q.y));
			}
		}
		check("1. distortion like BoofCV: distort " + e(maxD) + ", undistort " + e(maxU) + " (normalized)", maxD < 1e-12 && maxU < 1e-8);

		/* 2. synthetic photos of the board */
		long t0 = System.currentTimeMillis();
		float[][] rays = rays(lens);
		double[][] poses = { { 0, 0, 0, 0, 0, 14 }, { 30, 0, 5, 0, 0, 15 }, { -30, 0, -5, 0, 0, 15 }, { 0, 30, 10, 0, 0, 15 }, { 0, -30, -10, 0, 0, 15 }, { 25, 25, 20, -1.8, -1.2, 16 },
				{ -25, 25, -15, 1.8, -1.2, 16 }, { 25, -25, 15, -1.8, 1.2, 16 }, { -25, -25, -20, 1.8, 1.2, 16 }, { 40, 10, 0, 0, 0.8, 17 }, { 10, 40, 30, 0.8, 0, 17 },
				{ -15, 35, 45, -1.5, 1.0, 17 }, { 0, 0, 90, 0, 0, 20 }, { 20, -10, 0, 2.5, 1.6, 21 },
				/* near the image corners */
				{ 15, -15, 5, 6.5, 4.6, 22 }, { -15, -15, -5, -6.5, 4.6, 22 }, { 15, 15, -5, 6.5, -4.6, 22 }, { -15, 15, 5, -6.5, -4.6, 22 } };
		Random rnd = new Random(7);
		List<ImageProcessor> photos = new ArrayList<>();
		for (double[] p : poses) {
			photos.add(render(rays, p, rnd));
		}
		ImageStack st = new ImageStack(W, H);
		for (int i = 0; i < photos.size(); i++) {
			st.addSlice("board" + (i + 1), photos.get(i));
		}
		ImagePlus stack = new ImagePlus("boards", st);
		if (args.length > 0) {
			ij.IJ.saveAsTiff(stack, Path.of(args[0], "checkerboards.tif").toString());
		}
		System.out.printf(Locale.ROOT, "   rendered %d photos %d x %d in %d ms%n", photos.size(), W, H, System.currentTimeMillis() - t0);

		t0 = System.currentTimeMillis();
		Calibrate_Lens.Result r = Calibrate_Lens.calibrate(new Calibrate_Lens.StackPhotos(stack), ROWS, COLS, 0, 0);
		Calibration c = r.calibration();
		System.out.printf(Locale.ROOT, "   calibrated with %d of %d photos in %d ms: %s, RMS %.3f px%n", r.used(), photos.size(), System.currentTimeMillis() - t0, c, c.rms());
		check(String.format(Locale.ROOT, "2. board found in %d of %d photos, RMS %.3f px, corners cover %.0f %% of the image", r.used(), photos.size(), c.rms(), r.coverage() * 100),
				r.used() >= 16 && c.rms() < 0.15 && r.coverage() >= 0.85);
		double dfx = Math.abs(c.fx() / TRUE.fx() - 1), dfy = Math.abs(c.fy() / TRUE.fy() - 1), dc = Math.hypot(c.cx() - TRUE.cx(), c.cy() - TRUE.cy());
		check(String.format(Locale.ROOT, "2b. focal length off by %.3f %% / %.3f %%, principal point off by %.2f px", dfx * 100, dfy * 100, dc), dfx < 0.002 && dfy < 0.002 && dc < 0.35);

		/* 3. straight lines: true lines through the image, distorted by the true lens, corrected with the calibration */
		double straight = 0, before = 0;
		for (double[] line : new double[][] { { -0.55, -0.4, 0.55, -0.4 }, { -0.55, 0.4, 0.55, 0.42 }, { -0.55, -0.42, -0.53, 0.4 }, { 0.55, -0.4, 0.56, 0.4 }, { -0.5, -0.4, 0.5, 0.4 } }) {
			List<double[]> corrected = new ArrayList<>(), raw = new ArrayList<>();
			for (int i = 0; i <= 40; i++) {
				double t = i / 40.0, x = line[0] + t * (line[2] - line[0]), y = line[1] + t * (line[3] - line[1]);
				double[] d = TRUE.distort(x, y);
				double px = d[0] * TRUE.fx() + TRUE.cx(), py = d[1] * TRUE.fy() + TRUE.cy();
				raw.add(new double[] { px, py });
				double[] u = c.undistort((px - c.cx()) / c.fx(), (py - c.cy()) / c.fy());
				corrected.add(new double[] { u[0] * c.fx() + c.cx(), u[1] * c.fy() + c.cy() });
			}
			straight = Math.max(straight, deviation(corrected));
			before = Math.max(before, deviation(raw));
		}
		check(String.format(Locale.ROOT, "3. lines bent by up to %.1f px, after the correction %.3f px", before, straight), straight < 0.1 && before > 10);

		/* 4. the YAML file of OpenCV */
		Path tmp = Files.createTempFile("calibration", ".yaml");
		c.write(tmp, "test\nsecond line");
		Calibration back = Calibration.read(tmp);
		Files.delete(tmp);
		check("4. YAML read back unchanged", back.equals(c));
		String opencv = "%YAML:1.0\n---\ncalibration_time: \"x\"\nimage_width: 640\nimage_height: 480\nflags: 0\ncamera_matrix: !!opencv-matrix\n   rows: 3\n   cols: 3\n   dt: d\n"
				+ "   data: [ 5.3e+02, 0., 3.2e+02, 0.,\n       5.31e+02, 2.4e+02, 0., 0., 1. ]\ndistortion_coefficients: !!opencv-matrix\n   rows: 5\n   cols: 1\n   dt: d\n"
				+ "   data: [ -2.8e-01, 9.0e-02, 1.0e-03, -2.0e-04, 0. ]\navg_reprojection_error: 3.1e-01\n";
		Path tmp2 = Files.createTempFile("opencv", ".yml");
		Files.writeString(tmp2, opencv);
		Calibration o = Calibration.read(tmp2);
		Files.delete(tmp2);
		check("4b. OpenCV sample file: " + o, o.width() == 640 && o.fy() == 531 && o.cy() == 240 && o.k1() == -0.28 && o.p1() == 0.001 && o.p2() == -0.0002 && o.k3() == 0 && o.rms() == 0.31);

		/* 5. the undistorted photo: the corners of the board on straight lines */
		ImagePlus und = TRUE.undistortImage(new ImagePlus("board1", photos.get(5)), true);
		DetectSingleFiducialCalibration det = FactoryFiducialCalibration.chessboardX(null, new ConfigGridDimen(ROWS, COLS, 1));
		double[] scale = new double[1];
		boolean found = det.process(Tools.gray(und.getProcessor(), 0, scale));
		double rowDev = Double.NaN, rawDev = Double.NaN;
		if (found) {
			rowDev = rows(det.getDetectedPoints());
			det.process(Tools.gray(photos.get(5), 0, scale));
			rawDev = rows(det.getDetectedPoints());
		}
		check(String.format(Locale.ROOT, "5. undistorted photo: corners off straight rows by %.3f px (photo: %.1f px)", rowDev, rawDev), found && rowDev < 0.25 && rawDev > 1);

		/* 6. detection on a reduced copy, calibration of a reduced image */
		Calibrate_Lens.Result small = Calibrate_Lens.calibrate(new Calibrate_Lens.StackPhotos(stack), ROWS, COLS, 0, 800);
		Calibration sc = small.calibration();
		double ds = Math.abs(sc.fx() / TRUE.fx() - 1), dcs = Math.hypot(sc.cx() - TRUE.cx(), sc.cy() - TRUE.cy());
		check(String.format(Locale.ROOT, "6. detection at 800 px: focal length off by %.3f %%, principal point by %.2f px, RMS %.3f px", ds * 100, dcs, sc.rms()),
				small.used() >= 16 && ds < 0.003 && dcs < 0.6);
		Calibration half = TRUE.scaled(W / 2, H / 2);
		check("6b. scaled to half size: " + half, Math.abs(half.cx() - ((TRUE.cx() + 0.5) / 2 - 0.5)) < 1e-12 && half.fx() == TRUE.fx() / 2);
		boolean refused = false;
		try {
			TRUE.scaled(W, W);
		} catch (IllegalArgumentException ex) {
			refused = true;
		}
		check("6c. other aspect ratio refused", refused);

		/* 7. too few boards */
		boolean error = false;
		try {
			Calibrate_Lens.calibrate(new Calibrate_Lens.StackPhotos(stack), ROWS + 1, COLS, 0, 0);
		} catch (IllegalArgumentException ex) {
			error = true;
		}
		check("7. wrong board size: error", error);

		System.out.println(failures == 0 ? "ALL OK" : failures + " FAILED");
		System.exit(failures == 0 ? 0 : 1);
	}

	/* the normalized undistorted coordinates of 2 x 2 samples per pixel */
	static float[][] rays(LensDistortionBrown lens) {
		Point2Transform2_F64 pToN = lens.undistort_F64(true, false);
		float[] x = new float[W * H * 4], y = new float[W * H * 4];
		Point2D_F64 n = new Point2D_F64();
		int k = 0;
		for (int py = 0; py < H; py++) {
			for (int px = 0; px < W; px++) {
				for (int s = 0; s < 4; s++) {
					pToN.compute(px + (s % 2 == 0 ? -0.25 : 0.25), py + (s < 2 ? -0.25 : 0.25), n);
					x[k] = (float) n.x;
					y[k++] = (float) n.y;
				}
			}
		}
		return new float[][] { x, y };
	}

	/* a photo of the board: rotations about x, y, z in degrees, the position of the board center */
	static ImageProcessor render(float[][] rays, double[] pose, Random rnd) {
		double ax = Math.toRadians(pose[0]), ay = Math.toRadians(pose[1]), az = Math.toRadians(pose[2]);
		double[][] rx = { { 1, 0, 0 }, { 0, Math.cos(ax), -Math.sin(ax) }, { 0, Math.sin(ax), Math.cos(ax) } };
		double[][] ry = { { Math.cos(ay), 0, Math.sin(ay) }, { 0, 1, 0 }, { -Math.sin(ay), 0, Math.cos(ay) } };
		double[][] rz = { { Math.cos(az), -Math.sin(az), 0 }, { Math.sin(az), Math.cos(az), 0 }, { 0, 0, 1 } };
		double[][] r = mul(rx, mul(ry, rz));
		double[] t = { pose[3], pose[4], pose[5] };
		FloatProcessor fp = new FloatProcessor(W, H);
		float[] out = (float[]) fp.getPixels();
		for (int i = 0; i < W * H; i++) {
			double sum = 0;
			for (int s = 0; s < 4; s++) {
				double dx = rays[0][i * 4 + s], dy = rays[1][i * 4 + s];
				/* s d = X r1 + Y r2 + t: [r1 r2 -d] (X, Y, s) = -t (Cramer) */
				double[][] m = { { r[0][0], r[0][1], -dx }, { r[1][0], r[1][1], -dy }, { r[2][0], r[2][1], -1 } };
				double det = det(m);
				double X = det(col(m, 0, t)) / det, Y = det(col(m, 1, t)) / det, sc = det(col(m, 2, t)) / det;
				sum += sc > 0 ? board(X, Y) : 110;
			}
			out[i] = (float) (sum / 4);
		}
		fp.blurGaussian(0.6);
		for (int i = 0; i < W * H; i++) {
			out[i] += (float) (rnd.nextGaussian() * 2);
		}
		fp.setMinAndMax(0, 255);
		return fp.convertToByteProcessor(true) instanceof ByteProcessor b ? b : null;
	}

	/* the board: COLS x ROWS squares of size 1 around 0, a white margin, a gray background */
	static double board(double x, double y) {
		double hx = COLS / 2.0, hy = ROWS / 2.0;
		if (Math.abs(x) < hx && Math.abs(y) < hy) {
			return ((int) Math.floor(x + hx) + (int) Math.floor(y + hy)) % 2 == 0 ? 30 : 225;
		}
		return Math.abs(x) < hx + 0.6 && Math.abs(y) < hy + 0.6 ? 225 : 110;
	}

	static double[][] col(double[][] m, int c, double[] t) {
		double[][] r = new double[3][];
		for (int i = 0; i < 3; i++) {
			r[i] = m[i].clone();
			r[i][c] = -t[i];
		}
		return r;
	}

	static double det(double[][] m) {
		return m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0]) + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
	}

	static double[][] mul(double[][] a, double[][] b) {
		double[][] c = new double[3][3];
		for (int i = 0; i < 3; i++) {
			for (int j = 0; j < 3; j++) {
				for (int k = 0; k < 3; k++) {
					c[i][j] += a[i][k] * b[k][j];
				}
			}
		}
		return c;
	}

	/* the largest distance of the points from their least squares line */
	static double deviation(List<double[]> pts) {
		double mx = 0, my = 0;
		for (double[] p : pts) {
			mx += p[0];
			my += p[1];
		}
		mx /= pts.size();
		my /= pts.size();
		double sxx = 0, syy = 0, sxy = 0;
		for (double[] p : pts) {
			sxx += (p[0] - mx) * (p[0] - mx);
			syy += (p[1] - my) * (p[1] - my);
			sxy += (p[0] - mx) * (p[1] - my);
		}
		double a = 0.5 * Math.atan2(2 * sxy, sxx - syy), nx = -Math.sin(a), ny = Math.cos(a), max = 0;
		for (double[] p : pts) {
			max = Math.max(max, Math.abs((p[0] - mx) * nx + (p[1] - my) * ny));
		}
		return max;
	}

	/* the largest deviation of the corners of a row (or column) of the board from a straight line */
	static double rows(CalibrationObservation o) {
		int nc = COLS - 1, nr = ROWS - 1;
		double max = 0;
		for (int i = 0; i < nr; i++) {
			List<double[]> row = new ArrayList<>();
			for (int j = 0; j < nc; j++) {
				row.add(point(o, i * nc + j));
			}
			max = Math.max(max, deviation(row));
		}
		for (int j = 0; j < nc; j++) {
			List<double[]> column = new ArrayList<>();
			for (int i = 0; i < nr; i++) {
				column.add(point(o, i * nc + j));
			}
			max = Math.max(max, deviation(column));
		}
		return max;
	}

	static double[] point(CalibrationObservation o, int index) {
		for (var p : o.points) {
			if (p.index == index) {
				return new double[] { p.p.x, p.p.y };
			}
		}
		throw new IllegalStateException("corner " + index + " missing");
	}

	static void check(String what, boolean ok) {
		System.out.println((ok ? "OK   " : "FAIL ") + what);
		if (!ok) {
			failures++;
		}
	}

	static String e(double v) {
		return String.format(Locale.ROOT, "%.1e", v);
	}
}
