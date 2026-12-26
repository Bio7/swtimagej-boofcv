package boofcvswt;

import java.util.ArrayList;
import java.util.List;

/**
 * The radial lens distortion from lines that are straight in the scene ("plumb line" method): the
 * radial coefficients (k1, optionally k2 and k3) and optionally the distortion center of the
 * Brown-Conrady model, fitted by Levenberg-Marquardt so that the points of the lines lie on
 * straight lines after the correction.
 * <p>
 * Lines do not determine the focal length: with another focal length f the same correction has
 * the coefficients k1 f^2, k2 f^4, k3 f^6 (relative to f). The calibration uses half of the image
 * diagonal as focal length (fx = fy), so that the normalized radius is at most about 1 in the
 * image. The tangential distortion is not fitted (0).
 * <p>
 * Points are in pixel coordinates with the center of the first pixel at 0 (OpenCV).
 */
public final class LineCalibration {

	/**
	 * @param calibration the fitted calibration
	 * @param rmsBefore   the RMS distance of the points to the straight line fitted to each line
	 *                    before the correction (pixels)
	 * @param rmsAfter    the same after the correction (in pixels of the photo: each corrected line
	 *                    scaled back to its length in the photo)
	 * @param lineBefore  the RMS distance of each line before the correction
	 * @param lineAfter   the RMS distance of each line after the correction
	 * @param iterations  the iterations of Levenberg-Marquardt
	 */
	public record Result(Calibration calibration, double rmsBefore, double rmsAfter, double[] lineBefore, double[] lineAfter, int iterations) {
	}

	private final List<double[][]> lines;
	private final int w, h, radial;
	private final boolean center;
	private final double f, cx0, cy0;

	private LineCalibration(List<double[][]> lines, int w, int h, int radial, boolean center) {
		this.lines = lines;
		this.w = w;
		this.h = h;
		this.radial = radial;
		this.center = center;
		f = Math.hypot(w, h) / 2;
		cx0 = (w - 1) / 2.0;
		cy0 = (h - 1) / 2.0;
	}

	/**
	 * Fits the distortion.
	 *
	 * @param lines  the lines, each with at least 3 points {x, y}
	 * @param radial the number of radial coefficients (1 to 3)
	 * @param center true to fit the distortion center too (else the image center)
	 * @throws IllegalArgumentException if there are too few points for the coefficients, or the
	 *                                  fitted distortion is not invertible over the image
	 */
	public static Result calibrate(List<double[][]> lines, int width, int height, int radial, boolean center) {
		if (radial < 1 || radial > 3) {
			throw new IllegalArgumentException("1 to 3 radial coefficients");
		}
		List<double[][]> used = new ArrayList<>();
		int points = 0;
		for (double[][] l : lines) {
			if (l.length >= 3) {
				used.add(l);
				points += l.length;
			}
		}
		int params = radial + (center ? 2 : 0);
		/* each line uses 2 of its points for its own straight line */
		if (used.isEmpty() || points - 2 * used.size() < 2 * params) {
			throw new IllegalArgumentException("Too few points: " + used.size() + " lines with at least 3 points (" + points + " points) for " + params + " parameters.\n"
					+ "Draw segmented lines with more points along edges that are straight in the scene.");
		}
		return new LineCalibration(used, width, height, radial, center).fit();
	}

	/* ---------------------------------------------------------------- model */

	Calibration calibration(double[] p) {
		double k1 = p[0], k2 = radial > 1 ? p[1] : 0, k3 = radial > 2 ? p[2] : 0;
		double cx = cx0 + (center ? p[radial] : 0), cy = cy0 + (center ? p[radial + 1] : 0);
		return new Calibration(w, h, f, f, cx, cy, k1, k2, k3, 0, 0, Double.NaN);
	}

	/*
	 * The explicit undistortion of the first stage: the undistorted position is the distorted one
	 * moved from the center by the factor 1 + a1 rd^2 + a2 rd^4 + a3 rd^6 (rd: the normalized
	 * distorted radius), defined for all parameters
	 */
	private double[] explicitUndistort(double[] p, double x, double y) {
		double cx = cx0 + (center ? p[radial] : 0), cy = cy0 + (center ? p[radial + 1] : 0);
		double dx = x - cx, dy = y - cy, s = (dx * dx + dy * dy) / (f * f), fac = 1, sp = 1;
		for (int i = 0; i < radial; i++) {
			sp *= s;
			fac += p[i] * sp;
		}
		return new double[] { cx + dx * fac, cy + dy * fac };
	}

	/*
	 * The Brown-Conrady coefficients (and the same center) closest to the explicit undistortion over
	 * the radii of the image (linear least squares of the distorted radius)
	 */
	double[] toBrown(double[] a) {
		double cx = cx0 + (center ? a[radial] : 0), cy = cy0 + (center ? a[radial + 1] : 0);
		double rmax = 0;
		for (double[] q : new double[][] { { -0.5, -0.5 }, { w - 0.5, -0.5 }, { -0.5, h - 0.5 }, { w - 0.5, h - 0.5 } }) {
			rmax = Math.max(rmax, Math.hypot(q[0] - cx, q[1] - cy) / f);
		}
		double[][] m = new double[radial][radial];
		double[] b = new double[radial];
		for (int i = 1; i <= 400; i++) {
			double rd = rmax * i / 400, s = rd * rd, fac = 1, sp = 1;
			for (int j = 0; j < radial; j++) {
				sp *= s;
				fac += a[j] * sp;
			}
			double ru = rd * fac;
			/* rd - ru = k1 ru^3 + k2 ru^5 + k3 ru^7 */
			double[] row = new double[radial];
			double t = ru;
			for (int j = 0; j < radial; j++) {
				t *= ru * ru;
				row[j] = t;
			}
			for (int j = 0; j < radial; j++) {
				for (int k = 0; k < radial; k++) {
					m[j][k] += row[j] * row[k];
				}
				b[j] += row[j] * (rd - ru);
			}
		}
		double[] k = solve(m, b);
		double[] out = a.clone();
		if (k != null) {
			System.arraycopy(k, 0, out, 0, radial);
		}
		return out;
	}

	/**
	 * The distances of the corrected points to the straight line fitted to each line, scaled by the
	 * length of the line before and after the correction (so that a correction which shrinks the
	 * image is not preferred), or null if a point has no corrected position.
	 *
	 * @param explicit true: the explicit undistortion of the first stage; false: the inverse of the
	 *                 Brown-Conrady distortion
	 */
	double[] residuals(double[] p, boolean explicit) {
		Calibration c = calibration(p);
		int n = 0;
		for (double[][] l : lines) {
			n += l.length;
		}
		double[] r = new double[n];
		int k = 0;
		double fold = explicit ? 0 : c.foldRadius();
		for (double[][] l : lines) {
			double[][] u = new double[l.length][];
			for (int i = 0; i < l.length; i++) {
				u[i] = explicit ? explicitUndistort(p, l[i][0], l[i][1]) : c.undistortPixel(l[i][0], l[i][1], fold);
				if (u[i] == null) {
					return null;
				}
			}
			double[] d = distances(u);
			double lu = Math.hypot(u[u.length - 1][0] - u[0][0], u[u.length - 1][1] - u[0][1]);
			double ld = Math.hypot(l[l.length - 1][0] - l[0][0], l[l.length - 1][1] - l[0][1]);
			double s = lu > 0 ? ld / lu : 1;
			for (double v : d) {
				r[k++] = v * s;
			}
		}
		return r;
	}

	/** The signed distances of the points to their straight line (total least squares). */
	static double[] distances(double[][] pts) {
		double mx = 0, my = 0;
		for (double[] q : pts) {
			mx += q[0];
			my += q[1];
		}
		mx /= pts.length;
		my /= pts.length;
		double sxx = 0, sxy = 0, syy = 0;
		for (double[] q : pts) {
			double dx = q[0] - mx, dy = q[1] - my;
			sxx += dx * dx;
			sxy += dx * dy;
			syy += dy * dy;
		}
		/* the direction of the largest spread; the normal is perpendicular to it */
		double angle = 0.5 * Math.atan2(2 * sxy, sxx - syy);
		double nx = -Math.sin(angle), ny = Math.cos(angle);
		double[] d = new double[pts.length];
		for (int i = 0; i < pts.length; i++) {
			d[i] = (pts[i][0] - mx) * nx + (pts[i][1] - my) * ny;
		}
		return d;
	}

	/**
	 * The segment {x1, y1, x2, y2} of the straight line through the points (total least squares)
	 * between the projections of the first and the last point.
	 */
	static double[] segment(double[][] pts) {
		double mx = 0, my = 0;
		for (double[] q : pts) {
			mx += q[0];
			my += q[1];
		}
		mx /= pts.length;
		my /= pts.length;
		double sxx = 0, sxy = 0, syy = 0;
		for (double[] q : pts) {
			double dx = q[0] - mx, dy = q[1] - my;
			sxx += dx * dx;
			sxy += dx * dy;
			syy += dy * dy;
		}
		double angle = 0.5 * Math.atan2(2 * sxy, sxx - syy), ux = Math.cos(angle), uy = Math.sin(angle);
		double[] a = pts[0], b = pts[pts.length - 1];
		double ta = (a[0] - mx) * ux + (a[1] - my) * uy, tb = (b[0] - mx) * ux + (b[1] - my) * uy;
		return new double[] { mx + ta * ux, my + ta * uy, mx + tb * ux, my + tb * uy };
	}

	static double rms(double[] d) {
		double s = 0;
		for (double v : d) {
			s += v * v;
		}
		return Math.sqrt(s / d.length);
	}

	/*
	 * the RMS distance of each line to its straight line, in pixels of the photo (corrected lines
	 * scaled by their length before and after the correction, as in the fit)
	 */
	double[] lineRms(Calibration c) {
		double[] out = new double[lines.size()];
		for (int j = 0; j < lines.size(); j++) {
			double[][] l = lines.get(j), u = new double[l.length][];
			for (int i = 0; i < l.length; i++) {
				u[i] = c == null ? l[i] : c.undistortPixel(l[i][0], l[i][1]);
				if (u[i] == null) {
					out[j] = Double.NaN;
					break;
				}
			}
			if (!Double.isNaN(out[j])) {
				double lu = Math.hypot(u[u.length - 1][0] - u[0][0], u[u.length - 1][1] - u[0][1]);
				double ld = Math.hypot(l[l.length - 1][0] - l[0][0], l[l.length - 1][1] - l[0][1]);
				out[j] = rms(distances(u)) * (lu > 0 ? ld / lu : 1);
			}
		}
		return out;
	}

	static double total(double[] perLine, List<double[][]> lines) {
		double s = 0;
		int n = 0;
		for (int j = 0; j < perLine.length; j++) {
			int m = lines.get(j).length;
			s += perLine[j] * perLine[j] * m;
			n += m;
		}
		return Math.sqrt(s / n);
	}

	/* ---------------------------------------------------------------- Levenberg-Marquardt */

	private Result fit() {
		int n = radial + (center ? 2 : 0);
		/*
		 * 1. the explicit undistortion from no distortion (the inverse of the Brown-Conrady model is not
		 * defined beyond its fold, which blocks the way to strong distortions); 2. the Brown-Conrady
		 * model from the closest coefficients
		 */
		double[] p = lm(new double[n], true);
		int it = iterations;
		double[] brown = toBrown(p);
		if (residuals(brown, false) == null) {
			throw new IllegalArgumentException("The distortion of the lines cannot be expressed by the model (" + radial + " radial coefficient" + (radial > 1 ? "s" : "")
					+ ") over the whole image.\nDraw lines nearer to the image corners, or fit more radial coefficients.");
		}
		p = lm(brown, false);
		it += iterations;
		Calibration c = calibration(p);
		if (!c.invertibleInImage()) {
			throw new IllegalArgumentException("The fitted distortion (k1 " + (float) c.k1() + ", k2 " + (float) c.k2() + ", k3 " + (float) c.k3()
					+ ") folds back inside the image (it is not invertible near the image corners).\n"
					+ "Draw lines nearer to the image corners, or " + (radial == 1 ? "fit the radial coefficients k1, k2." : "fit fewer radial coefficients" + (center ? " or the image center." : ".")));
		}
		double[] before = lineRms(null), after = lineRms(c);
		return new Result(c, total(before, lines), total(after, lines), before, after, it);
	}

	private int iterations;

	/* Levenberg-Marquardt from p (residuals defined there) */
	private double[] lm(double[] p, boolean explicit) {
		int n = p.length;
		double[] r = residuals(p, explicit);
		double cost = dot(r, r), lambda = 1e-3;
		int it = 0;
		boolean converged = false;
		while (!converged && it < 300) {
			it++;
			double[][] jac = jacobian(p, r, explicit);
			double[][] a = new double[n][n];
			double[] g = new double[n];
			for (int i = 0; i < n; i++) {
				for (int j = 0; j < n; j++) {
					a[i][j] = dot(jac[i], jac[j]);
				}
				g[i] = dot(jac[i], r);
			}
			boolean improved = false;
			double[] step;
			while (lambda < 1e12) {
				double[][] m = new double[n][n];
				for (int i = 0; i < n; i++) {
					m[i] = a[i].clone();
					m[i][i] += lambda * (a[i][i] + 1e-12);
				}
				step = solve(m, g);
				if (step == null) {
					lambda *= 10;
					continue;
				}
				double[] q = new double[n];
				for (int i = 0; i < n; i++) {
					q[i] = p[i] - step[i];
				}
				double[] rq = residuals(q, explicit);
				double cq = rq == null ? Double.POSITIVE_INFINITY : dot(rq, rq);
				if (cq < cost) {
					double gain = cost - cq;
					p = q;
					r = rq;
					cost = cq;
					lambda = Math.max(lambda / 3, 1e-12);
					improved = true;
					converged = gain < 1e-14 * (1 + cost);
					break;
				}
				lambda *= 4;
			}
			converged |= !improved;
		}
		iterations = it;
		return p;
	}

	/* the numerical Jacobian (central differences), one row per parameter */
	private double[][] jacobian(double[] p, double[] r, boolean explicit) {
		int n = p.length;
		double[][] jac = new double[n][];
		for (int i = 0; i < n; i++) {
			/* coefficients: relative to the normalized radius (at most about 1); center: pixels */
			double e = i < radial ? 1e-6 : 1e-3;
			double[] a = p.clone(), b = p.clone();
			a[i] += e;
			b[i] -= e;
			double[] ra = residuals(a, explicit), rb = residuals(b, explicit);
			double[] row = new double[r.length];
			if (ra != null && rb != null) {
				for (int k = 0; k < r.length; k++) {
					row[k] = (ra[k] - rb[k]) / (2 * e);
				}
			} else if (ra != null) {
				for (int k = 0; k < r.length; k++) {
					row[k] = (ra[k] - r[k]) / e;
				}
			} else if (rb != null) {
				for (int k = 0; k < r.length; k++) {
					row[k] = (r[k] - rb[k]) / e;
				}
			}
			jac[i] = row;
		}
		return jac;
	}

	private static double dot(double[] a, double[] b) {
		double s = 0;
		for (int i = 0; i < a.length; i++) {
			s += a[i] * b[i];
		}
		return s;
	}

	/* Gaussian elimination with partial pivoting (null: singular) */
	static double[] solve(double[][] m, double[] b) {
		int n = b.length;
		double[][] a = new double[n][];
		for (int i = 0; i < n; i++) {
			a[i] = new double[n + 1];
			System.arraycopy(m[i], 0, a[i], 0, n);
			a[i][n] = b[i];
		}
		for (int c = 0; c < n; c++) {
			int piv = c;
			for (int i = c + 1; i < n; i++) {
				if (Math.abs(a[i][c]) > Math.abs(a[piv][c])) {
					piv = i;
				}
			}
			if (Math.abs(a[piv][c]) < 1e-300) {
				return null;
			}
			double[] t = a[c];
			a[c] = a[piv];
			a[piv] = t;
			for (int i = c + 1; i < n; i++) {
				double k = a[i][c] / a[c][c];
				for (int j = c; j <= n; j++) {
					a[i][j] -= k * a[c][j];
				}
			}
		}
		double[] x = new double[n];
		for (int i = n - 1; i >= 0; i--) {
			double s = a[i][n];
			for (int j = i + 1; j < n; j++) {
				s -= a[i][j] * x[j];
			}
			x[i] = s / a[i][i];
		}
		return x;
	}
}
