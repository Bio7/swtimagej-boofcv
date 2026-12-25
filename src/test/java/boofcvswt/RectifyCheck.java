package boofcvswt;

import java.util.ArrayList;
import java.util.List;
import java.util.Locale;
import java.util.Random;

import ij.ImagePlus;
import ij.process.ByteProcessor;

/**
 * Checks of the three tools with a synthetic facade (a grid of windows on a textured wall) seen
 * in a known perspective: the lines and the rectangle are taken from the known geometry, Auto
 * Upright and the registration work on the pixels.
 */
public class RectifyCheck {

	static final int W = 1200, H = 900;
	/* window grid: columns and rows of the edges */
	static final double[] XS = { 150, 270, 390, 510, 690, 810, 930, 1050 }, YS = { 120, 260, 340, 480, 560, 700, 780 };

	public static void main(String[] args) {
		ImagePlus wall = facade();
		/* perspective: looking up at the facade (verticals converge) and from the side (horizontals converge) */
		Homography view = Rectifier.fromPoints(new double[] { 0, 0, W, 0, W, H, 0, H }, new double[] { 180, 40, 1020, 110, 1110, 860, 60, 830 });
		ImagePlus photo = Warp.apply(wall, view, W, H, true, "photo");
		int fails = 0;

		/* 1. lines: three horizontal and three vertical edges of the facade, as seen in the photo */
		List<double[]> hor = new ArrayList<>(), ver = new ArrayList<>();
		for (double y : new double[] { YS[0], YS[3], YS[6] }) {
			hor.add(seg(view, XS[0], y, XS[7], y));
		}
		for (double x : new double[] { XS[0], XS[4], XS[7] }) {
			ver.add(seg(view, x, YS[0], x, YS[6]));
		}
		Rectifier r = new Rectifier(W, H);
		Rectifier.Result res = r.fromVanishingPoints(r.vanishingPoint(hor), r.vanishingPoint(ver));
		Homography total = res.toOutput().times(view);
		double[] dev = axisDeviation(total);
		System.out.printf(Locale.ROOT, "1. lines: all grid lines after the rectification: horizontal max %.2e px, vertical max %.2e px off; result %d x %d%n", dev[0], dev[1], res.width(),
				res.height());
		fails += dev[0] < 1e-6 && dev[1] < 1e-6 ? 0 : 1;

		/* 1b. vertical lines only: verticals vertical, the horizon unchanged otherwise */
		res = r.fromVanishingPoints(null, r.vanishingPoint(ver));
		dev = axisDeviation(res.toOutput().times(view));
		System.out.printf(Locale.ROOT, "1b. vertical lines only: vertical max %.2e px off (horizontal lines still converge: %.1f px)%n", dev[1], dev[0]);
		fails += dev[1] < 1e-6 && dev[0] > 1 ? 0 : 1;

		/* 2. rectangle: the window block XS[1]..XS[6] x YS[1]..YS[5] is 6.6 m x 4.4 m (100 px per m on the wall) */
		double[] q = new double[8];
		double[][] c = { { XS[1], YS[1] }, { XS[6], YS[1] }, { XS[6], YS[5] }, { XS[1], YS[5] } };
		double[] xs = new double[4], ys = new double[4];
		int[] shuffled = { 2, 0, 3, 1 };
		for (int i = 0; i < 4; i++) {
			double[] p = view.apply(c[shuffled[i]][0], c[shuffled[i]][1]);
			xs[i] = p[0];
			ys[i] = p[1];
		}
		q = Rectifier.orderCorners(xs, ys);
		double size = 0.02; // m per pixel
		double pw = 6.6 / size, ph = 4.4 / size;
		Homography rect = Rectifier.fromPoints(q, new double[] { 0, 0, pw, 0, pw, ph, 0, ph });
		Homography t = rect.times(view);
		double err = 0;
		for (double x : XS) {
			for (double y : YS) {
				double[] p = t.apply(x, y);
				double ex = (x - XS[1]) / 100 / size, ey = (y - YS[1]) / 100 / size;
				err = Math.max(err, Math.hypot(p[0] - ex, p[1] - ey));
			}
		}
		System.out.printf(Locale.ROOT, "2. rectangle (corners given in shuffled order): all window corners at their true metric position within %.2e px%n", err);
		fails += err < 1e-6 ? 0 : 1;

		/* 3. Auto Upright on the pixels of the photo */
		List<double[]> segs = Auto_Upright.detect(photo, 1200);
		List<double[]> h2 = new ArrayList<>(), v2 = new ArrayList<>(), hi = new ArrayList<>(), vi = new ArrayList<>();
		Auto_Upright.families(segs, 30, h2, v2);
		double[] vy = r.vanishingPointRansac(v2, 1.5, 3, vi), vx = r.vanishingPointRansac(h2, 1.5, 3, hi);
		res = r.fromVanishingPoints(vx, vy);
		double[] ang = axisAngles(res.toOutput().times(view));
		System.out.printf(Locale.ROOT, "3. Auto Upright: %d segments (%d near vertical, %d agree; %d near horizontal, %d agree); grid lines afterwards: horizontal max %.2f deg, vertical max %.2f deg%n",
				segs.size(), v2.size(), vi.size(), h2.size(), hi.size(), ang[0], ang[1]);
		double[] before = axisAngles(view);
		System.out.printf(Locale.ROOT, "   (in the photo: horizontal max %.1f deg, vertical max %.1f deg)%n", before[0], before[1]);
		fails += ang[0] < 0.5 && ang[1] < 0.5 ? 0 : 1;

		/* 4. registration of the photo to the wall (with noise in the photo) */
		ImagePlus noisy = photo.duplicate();
		Random random = new Random(3);
		byte[] px = (byte[]) noisy.getProcessor().getPixels();
		for (int i = 0; i < px.length; i++) {
			px[i] = (byte) Math.max(0, Math.min(255, (px[i] & 0xff) + (int) Math.round(random.nextGaussian() * 6)));
		}
		for (boolean sift : new boolean[] { true, false }) {
			long t0 = System.currentTimeMillis();
			Register_To_Reference.Match m = Register_To_Reference.match(noisy, wall, sift, 1600, 3000, 0.8, 3);
			long ms = System.currentTimeMillis() - t0;
			Homography back = m.toReference().times(view);
			double e = 0;
			for (double x : XS) {
				for (double y : YS) {
					double[] p = back.apply(x, y);
					e = Math.max(e, Math.hypot(p[0] - x, p[1] - y));
				}
			}
			System.out.printf(Locale.ROOT, "4. register (%s): %d matches, %d agree, RMS %.2f px; window corners back at the wall within %.2f px (max); %d ms%n", sift ? "SIFT" : "SURF",
					m.matches(), m.inliers(), m.rms(), e, ms);
			fails += e < 1 ? 0 : 1;
		}
		/* 5. the warp of the registered photo equals the wall */
		Register_To_Reference.Match m = Register_To_Reference.match(noisy, wall, true, 1600, 3000, 0.8, 3);
		ImagePlus aligned = Warp.apply(photo, m.toReference(), W, H, true, "aligned");
		byte[] a = (byte[]) aligned.getProcessor().getPixels(), b = (byte[]) wall.getProcessor().getPixels();
		double se = 0;
		int n = 0;
		for (int y = 60; y < H - 60; y++) {
			for (int x = 80; x < W - 80; x++) {
				int i = y * W + x;
				double d = (a[i] & 0xff) - (b[i] & 0xff);
				se += d * d;
				n++;
			}
		}
		System.out.printf(Locale.ROOT, "5. aligned photo against the wall: RMS %.1f gray values (wall contrast 0-255, two bilinear resamplings)%n", Math.sqrt(se / n));
		System.out.println(fails == 0 ? "ALL OK" : fails + " FAILED");
		System.exit(fails == 0 ? 0 : 1);
	}

	static double[] seg(Homography h, double x1, double y1, double x2, double y2) {
		double[] a = h.apply(x1, y1), b = h.apply(x2, y2);
		return new double[] { a[0], a[1], b[0], b[1] };
	}

	/* The largest deviation from horizontal (y difference) and vertical (x difference) of all grid lines */
	static double[] axisDeviation(Homography t) {
		double dh = 0, dv = 0;
		for (double y : YS) {
			double[] a = t.apply(XS[0], y), b = t.apply(XS[XS.length - 1], y);
			dh = Math.max(dh, Math.abs(a[1] - b[1]));
		}
		for (double x : XS) {
			double[] a = t.apply(x, YS[0]), b = t.apply(x, YS[YS.length - 1]);
			dv = Math.max(dv, Math.abs(a[0] - b[0]));
		}
		return new double[] { dh, dv };
	}

	/* The largest angle of the grid lines to horizontal and vertical (degrees) */
	static double[] axisAngles(Homography t) {
		double ah = 0, av = 0;
		for (double y : YS) {
			double[] a = t.apply(XS[0], y), b = t.apply(XS[XS.length - 1], y);
			ah = Math.max(ah, Math.toDegrees(Math.atan2(Math.abs(b[1] - a[1]), Math.abs(b[0] - a[0]))));
		}
		for (double x : XS) {
			double[] a = t.apply(x, YS[0]), b = t.apply(x, YS[YS.length - 1]);
			av = Math.max(av, Math.toDegrees(Math.atan2(Math.abs(b[0] - a[0]), Math.abs(b[1] - a[1]))));
		}
		return new double[] { ah, av };
	}

	/* A wall with plaster texture and dark window frames along the grid */
	static ImagePlus facade() {
		Random random = new Random(1);
		float[] noise = new float[W * H];
		for (int i = 0; i < noise.length; i++) {
			noise[i] = (float) random.nextGaussian();
		}
		ij.process.FloatProcessor fp = new ij.process.FloatProcessor(W, H, noise);
		fp.blurGaussian(3);
		ByteProcessor bp = new ByteProcessor(W, H);
		for (int y = 0; y < H; y++) {
			for (int x = 0; x < W; x++) {
				double v = 170 + 220 * fp.getf(x, y);
				bp.set(x, y, (int) Math.max(0, Math.min(255, v)));
			}
		}
		/* windows: dark glass with a light frame, between the grid lines */
		for (int i = 0; i + 1 < XS.length; i += 2) {
			for (int j = 0; j + 1 < YS.length; j += 2) {
				for (int y = (int) YS[j]; y < YS[j + 1]; y++) {
					for (int x = (int) XS[i]; x < XS[i + 1]; x++) {
						boolean frame = x < XS[i] + 8 || x >= XS[i + 1] - 8 || y < YS[j] + 8 || y >= YS[j + 1] - 8;
						bp.set(x, y, frame ? 245 : 40 + (int) (30 * random.nextDouble()));
					}
				}
			}
		}
		/* edge of the building at the grid ends */
		for (int y = (int) YS[0] - 40; y < YS[YS.length - 1] + 40; y++) {
			for (int x = (int) XS[0] - 50; x < XS[XS.length - 1] + 50; x++) {
				if (x < XS[0] - 40 || x >= XS[XS.length - 1] + 40 || y < YS[0] - 30 || y >= YS[YS.length - 1] + 30) {
					bp.set(x, y, 60);
				}
			}
		}
		return new ImagePlus("wall", bp);
	}
}
