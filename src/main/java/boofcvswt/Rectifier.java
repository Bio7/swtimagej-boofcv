package boofcvswt;

import java.util.ArrayList;
import java.util.List;
import java.util.Random;

import org.ejml.data.DMatrixRMaj;
import org.ejml.dense.row.factory.DecompositionFactory_DDRM;
import org.ejml.interfaces.decomposition.SingularValueDecomposition_F64;

import boofcv.abst.geo.h.HomographyDLT_to_Epipolar;
import boofcv.factory.geo.FactoryMultiView;
import boofcv.struct.geo.AssociatedPair;

/**
 * The geometry of the perspective rectification: vanishing points of line segments, the
 * homography that makes the lines of one or two directions parallel to the image axes, the
 * homography of four points to a rectangle, and the size of the result.
 * <p>
 * Line segments are {x1, y1, x2, y2} in pixel coordinates. The calculations use coordinates
 * normalized to the image (center 0, half of the longer side 1).
 */
public final class Rectifier {

	/** The transform of the source pixels to the result pixels and the size of the result. */
	public record Result(Homography toOutput, int width, int height, boolean cropped) {
	}

	/** At most this many times the pixels of the source in the result (very strong corrections are cropped). */
	public static final double MAX_AREA_FACTOR = 4;

	final int w, h;
	final double cx, cy, s;

	public Rectifier(int width, int height) {
		w = width;
		h = height;
		cx = width / 2.0;
		cy = height / 2.0;
		s = Math.max(width, height) / 2.0;
	}

	/** True for a segment closer to the horizontal than to the vertical. */
	public static boolean horizontal(double[] seg) {
		return Math.abs(seg[2] - seg[0]) >= Math.abs(seg[3] - seg[1]);
	}

	public static double length(double[] seg) {
		return Math.hypot(seg[2] - seg[0], seg[3] - seg[1]);
	}

	/* The homogeneous line through the normalized end points, scaled to a^2 + b^2 = 1 */
	double[] line(double[] seg) {
		double x1 = (seg[0] - cx) / s, y1 = (seg[1] - cy) / s, x2 = (seg[2] - cx) / s, y2 = (seg[3] - cy) / s;
		double a = y1 - y2, b = x2 - x1, c = x1 * y2 - x2 * y1;
		double n = Math.hypot(a, b);
		return new double[] { a / n, b / n, c / n };
	}

	/**
	 * The vanishing point (homogeneous, normalized coordinates, unit length) of segments: the point
	 * with the least squared distance to their lines, weighted by the segment lengths. A point at
	 * infinity (w = 0) means parallel lines.
	 */
	public double[] vanishingPoint(List<double[]> segs) {
		DMatrixRMaj mtx = new DMatrixRMaj(3, 3);
		for (double[] seg : segs) {
			double[] l = line(seg);
			double wt = length(seg) / s;
			for (int i = 0; i < 3; i++) {
				for (int j = 0; j < 3; j++) {
					mtx.add(i, j, wt * l[i] * l[j]);
				}
			}
		}
		SingularValueDecomposition_F64<DMatrixRMaj> svd = DecompositionFactory_DDRM.svd(3, 3, false, true, true);
		if (!svd.decompose(mtx)) {
			throw new IllegalArgumentException("The vanishing point could not be computed");
		}
		double[] sv = svd.getSingularValues();
		DMatrixRMaj v = svd.getV(null, false);
		int k = 0;
		for (int i = 1; i < 3; i++) {
			if (sv[i] < sv[k]) {
				k = i;
			}
		}
		double[] p = { v.get(0, k), v.get(1, k), v.get(2, k) };
		double n = Math.sqrt(p[0] * p[0] + p[1] * p[1] + p[2] * p[2]);
		return new double[] { p[0] / n, p[1] / n, p[2] / n };
	}

	/**
	 * The vanishing point of the segments by RANSAC: the point that most (by length) of the segments
	 * point to within the angle tolerance, refined with these segments. Null if fewer than
	 * {@code minSegments} agree.
	 *
	 * @param inliers receives the segments that agree (may be null)
	 */
	public double[] vanishingPointRansac(List<double[]> segs, double toleranceDegrees, int minSegments, List<double[]> inliers) {
		if (segs.size() < Math.max(2, minSegments)) {
			return null;
		}
		double tol = Math.toRadians(toleranceDegrees);
		Random random = new Random(42);
		double total = 0;
		for (double[] seg : segs) {
			total += length(seg);
		}
		double best = 0;
		double[] bestV = null;
		for (int it = 0; it < 2000; it++) {
			double[] a = pick(segs, total, random), b = pick(segs, total, random);
			if (a == b) {
				continue;
			}
			double[] v = cross(line(a), line(b));
			double n = Math.sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
			if (n < 1e-12) {
				continue;
			}
			double score = 0;
			for (double[] seg : segs) {
				if (agrees(seg, v, tol)) {
					score += length(seg);
				}
			}
			if (score > best) {
				best = score;
				bestV = v;
			}
		}
		if (bestV == null) {
			return null;
		}
		List<double[]> in = new ArrayList<>();
		for (double[] seg : segs) {
			if (agrees(seg, bestV, tol)) {
				in.add(seg);
			}
		}
		if (in.size() < minSegments) {
			return null;
		}
		double[] v = vanishingPoint(in);
		/* the refined point with the segments that agree with it */
		in.clear();
		for (double[] seg : segs) {
			if (agrees(seg, v, tol)) {
				in.add(seg);
			}
		}
		if (in.size() < minSegments) {
			return null;
		}
		if (inliers != null) {
			inliers.addAll(in);
		}
		return vanishingPoint(in);
	}

	private static double[] pick(List<double[]> segs, double total, Random random) {
		double r = random.nextDouble() * total;
		for (double[] seg : segs) {
			r -= length(seg);
			if (r <= 0) {
				return seg;
			}
		}
		return segs.get(segs.size() - 1);
	}

	/* True if the segment points to the vanishing point v (normalized coordinates) within the tolerance */
	boolean agrees(double[] seg, double[] v, double tol) {
		double mx = ((seg[0] + seg[2]) / 2 - cx) / s, my = ((seg[1] + seg[3]) / 2 - cy) / s;
		double dx = seg[2] - seg[0], dy = seg[3] - seg[1];
		double tx, ty;
		if (Math.abs(v[2]) < 1e-9) {
			tx = v[0];
			ty = v[1];
		} else {
			tx = v[0] / v[2] - mx;
			ty = v[1] / v[2] - my;
		}
		double cos = Math.abs(dx * tx + dy * ty) / (Math.hypot(dx, dy) * Math.hypot(tx, ty));
		return Math.acos(Math.min(1, cos)) <= tol;
	}

	static double[] cross(double[] a, double[] b) {
		return new double[] { a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0] };
	}

	/**
	 * The rectification by vanishing points: lines through {@code vx} become horizontal, lines
	 * through {@code vy} vertical. A null vanishing point keeps that direction of the image. The
	 * scale at the image center is kept along both directions.
	 */
	public Result fromVanishingPoints(double[] vx, double[] vy) {
		if (vx == null) {
			vx = new double[] { 1, 0, 0 };
		}
		if (vy == null) {
			vy = new double[] { 0, 1, 0 };
		}
		/* The inverse maps (1,0,0) to vx, (0,1,0) to vy and (0,0,1) to the center; alpha and beta keep the scale and orientation at the center */
		double lx = Math.hypot(vx[0], vx[1]), ly = Math.hypot(vy[0], vy[1]);
		if (lx < 1e-12 || ly < 1e-12) {
			throw new IllegalArgumentException("A vanishing point lies at the image center");
		}
		double alpha = Math.copySign(1 / lx, vx[0]), beta = Math.copySign(1 / ly, vy[1]);
		Homography inv = new Homography(alpha * vx[0], beta * vy[0], 0, alpha * vx[1], beta * vy[1], 0, alpha * vx[2], beta * vy[2], 1);
		Homography hn;
		try {
			hn = inv.inverse();
		} catch (IllegalArgumentException e) {
			throw new IllegalArgumentException("The two directions are the same (the vanishing points and the image center lie on one line)");
		}
		Homography toNorm = new Homography(1 / s, 0, -cx / s, 0, 1 / s, -cy / s, 0, 0, 1);
		Homography toPixels = Homography.scaling(s, s);
		return bounded(toPixels.times(hn).times(toNorm));
	}

	/**
	 * The homography of four points to four points (pixel coordinates, {x1, y1, ..., x4, y4}),
	 * by BoofCV's normalized DLT.
	 */
	public static Homography fromPoints(double[] src, double[] dst) {
		List<AssociatedPair> pairs = new ArrayList<>();
		for (int i = 0; i < src.length / 2; i++) {
			pairs.add(new AssociatedPair(src[2 * i], src[2 * i + 1], dst[2 * i], dst[2 * i + 1]));
		}
		HomographyDLT_to_Epipolar dlt = FactoryMultiView.homographyDLT(true);
		DMatrixRMaj m = new DMatrixRMaj(3, 3);
		if (!dlt.process(pairs, m)) {
			throw new IllegalArgumentException("The points do not define a perspective transform (three on one line?)");
		}
		return new Homography(m.data);
	}

	/**
	 * Four points as a convex quadrilateral in the order top left, top right, bottom right, bottom
	 * left (clockwise on the screen).
	 */
	public static double[] orderCorners(double[] xs, double[] ys) {
		double mx = 0, my = 0;
		for (int i = 0; i < 4; i++) {
			mx += xs[i] / 4;
			my += ys[i] / 4;
		}
		Integer[] idx = { 0, 1, 2, 3 };
		final double fx = mx, fy = my;
		java.util.Arrays.sort(idx, (a, b) -> Double.compare(Math.atan2(ys[a] - fy, xs[a] - fx), Math.atan2(ys[b] - fy, xs[b] - fx)));
		int start = 0;
		for (int i = 1; i < 4; i++) {
			if (xs[idx[i]] + ys[idx[i]] < xs[idx[start]] + ys[idx[start]]) {
				start = i;
			}
		}
		double[] r = new double[8];
		for (int i = 0; i < 4; i++) {
			int k = idx[(start + i) % 4];
			r[2 * i] = xs[k];
			r[2 * i + 1] = ys[k];
		}
		return r;
	}

	/**
	 * The result of a transform of the whole source: the bounding box of the transformed source,
	 * shifted to the origin. Very strong corrections are cropped to {@link #MAX_AREA_FACTOR} times
	 * the source pixels (around the transformed center).
	 *
	 * @throws IllegalArgumentException if the vanishing line crosses the source
	 */
	public Result bounded(Homography hom) {
		Homography h = hom;
		final int h0 = this.h;
		double side = Math.signum(h.w(cx, cy));
		double minX = Double.MAX_VALUE, minY = Double.MAX_VALUE, maxX = -Double.MAX_VALUE, maxY = -Double.MAX_VALUE;
		int n = 32;
		for (int i = 0; i <= n; i++) {
			double t = (double) i / n;
			double[][] pts = { { t * w, 0 }, { t * w, h0 }, { 0, t * h0 }, { w, t * h0 } };
			for (double[] p : pts) {
				if (h.w(p[0], p[1]) * side <= 0) {
					throw new IllegalArgumentException("The lines meet inside the image (the vanishing line crosses it): the correction is not possible for the whole image");
				}
				double[] q = h.apply(p[0], p[1]);
				minX = Math.min(minX, q[0]);
				maxX = Math.max(maxX, q[0]);
				minY = Math.min(minY, q[1]);
				maxY = Math.max(maxY, q[1]);
			}
		}
		boolean cropped = false;
		double area = (maxX - minX) * (maxY - minY), max = MAX_AREA_FACTOR * w * h0;
		if (area > max) {
			double k = Math.sqrt(max / area);
			double[] c = h.apply(cx, cy);
			minX = c[0] + (minX - c[0]) * k;
			maxX = c[0] + (maxX - c[0]) * k;
			minY = c[1] + (minY - c[1]) * k;
			maxY = c[1] + (maxY - c[1]) * k;
			cropped = true;
		}
		double x0 = Math.floor(minX), y0 = Math.floor(minY);
		int width = (int) Math.ceil(maxX - x0), height = (int) Math.ceil(maxY - y0);
		return new Result(Homography.translation(-x0, -y0).times(h), Math.max(1, width), Math.max(1, height), cropped);
	}

	/** The result of a transform with a given output box (e.g. the rectangle of four points). */
	public static Result box(Homography h, double minX, double minY, double maxX, double maxY) {
		double x0 = Math.floor(minX), y0 = Math.floor(minY);
		return new Result(Homography.translation(-x0, -y0).times(h), Math.max(1, (int) Math.ceil(maxX - x0)), Math.max(1, (int) Math.ceil(maxY - y0)), false);
	}
}
