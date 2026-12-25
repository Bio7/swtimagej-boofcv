package boofcvswt;

import java.util.Locale;

import georegression.struct.homography.Homography2D_F64;

/**
 * A plane projective transform (homography) of pixel coordinates, a row-major 3 x 3 matrix. The
 * pixel (i, j) covers [i, i + 1) x [j, j + 1), its center is (i + 0.5, j + 0.5), as the
 * coordinates of ImageJ selections.
 */
public final class Homography {

	final double[] m;

	public Homography(double... m) {
		if (m.length != 9) {
			throw new IllegalArgumentException("A homography has 9 elements");
		}
		this.m = m.clone();
	}

	public static Homography identity() {
		return new Homography(1, 0, 0, 0, 1, 0, 0, 0, 1);
	}

	public static Homography translation(double dx, double dy) {
		return new Homography(1, 0, dx, 0, 1, dy, 0, 0, 1);
	}

	public static Homography scaling(double sx, double sy) {
		return new Homography(sx, 0, 0, 0, sy, 0, 0, 0, 1);
	}

	static Homography of(Homography2D_F64 h) {
		return new Homography(h.a11, h.a12, h.a13, h.a21, h.a22, h.a23, h.a31, h.a32, h.a33);
	}

	/** The homogeneous w of a point (its sign tells the side of the vanishing line). */
	public double w(double x, double y) {
		return m[6] * x + m[7] * y + m[8];
	}

	/** The transformed point. */
	public double[] apply(double x, double y) {
		double w = w(x, y);
		return new double[] { (m[0] * x + m[1] * y + m[2]) / w, (m[3] * x + m[4] * y + m[5]) / w };
	}

	/** This transform after the other one: this(other(p)). */
	public Homography times(Homography o) {
		double[] r = new double[9];
		for (int i = 0; i < 3; i++) {
			for (int j = 0; j < 3; j++) {
				r[i * 3 + j] = m[i * 3] * o.m[j] + m[i * 3 + 1] * o.m[3 + j] + m[i * 3 + 2] * o.m[6 + j];
			}
		}
		return new Homography(r).normalized();
	}

	public Homography inverse() {
		double a = m[0], b = m[1], c = m[2], d = m[3], e = m[4], f = m[5], g = m[6], h = m[7], k = m[8];
		double det = a * (e * k - f * h) - b * (d * k - f * g) + c * (d * h - e * g);
		if (det == 0 || !Double.isFinite(det)) {
			throw new IllegalArgumentException("The transform cannot be inverted");
		}
		return new Homography((e * k - f * h) / det, (c * h - b * k) / det, (b * f - c * e) / det, (f * g - d * k) / det, (a * k - c * g) / det, (c * d - a * f) / det,
				(d * h - e * g) / det, (b * g - a * h) / det, (a * e - b * d) / det).normalized();
	}

	/* Scaled to a33 = 1 if possible (only for readability, a homography is defined up to a factor) */
	private Homography normalized() {
		double s = Math.abs(m[8]) > 1e-12 ? m[8] : 1;
		for (int i = 0; i < 9; i++) {
			m[i] /= s;
		}
		return this;
	}

	/** The nine elements, row by row, separated by spaces (for image properties and macros). */
	@Override
	public String toString() {
		StringBuilder s = new StringBuilder();
		for (int i = 0; i < 9; i++) {
			s.append(i > 0 ? " " : "").append(String.format(Locale.ROOT, "%.12g", m[i]));
		}
		return s.toString();
	}

	/** Reads the nine elements written by {@link #toString()}. */
	public static Homography parse(String s) {
		String[] p = s.trim().split("[\\s,;]+");
		double[] v = new double[9];
		for (int i = 0; i < 9; i++) {
			v[i] = Double.parseDouble(p[i]);
		}
		return new Homography(v);
	}
}
