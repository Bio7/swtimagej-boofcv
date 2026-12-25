package boofcvswt;

import java.util.ArrayList;
import java.util.List;

import org.ddogleg.optimization.FactoryOptimization;
import org.ddogleg.optimization.UnconstrainedLeastSquares;
import org.ddogleg.optimization.functions.FunctionNtoM;
import org.ddogleg.optimization.lm.ConfigLevenbergMarquardt;
import org.ejml.data.DMatrixRMaj;

import boofcv.alg.geo.calibration.CalibrationObservation;
import boofcv.alg.geo.calibration.Zhang99CalibrationMatrixFromHomographies;
import boofcv.alg.geo.calibration.Zhang99ComputeTargetHomography;
import boofcv.alg.geo.calibration.Zhang99DecomposeHomography;
import boofcv.struct.geo.PointIndex2D_F64;
import georegression.geometry.ConvertRotation3D_F64;
import georegression.struct.point.Point2D_F64;
import georegression.struct.se.Se3_F64;
import georegression.struct.so.Rodrigues_F64;

/**
 * The calibration of a camera from views of a flat target (Zhang's method): the linear estimate of
 * BoofCV from the homographies of the views, refined with the lens distortion by a dense
 * Levenberg-Marquardt adjustment of the camera and the poses of all views (the projection of the
 * target points to their detected positions). Zero skew.
 */
final class PlanarCalibration {

	/**
	 * @param calibration the camera (rms: of all points)
	 * @param meanErrors  the mean reprojection error of each view in pixels
	 * @param maxErrors   the largest reprojection error of each view in pixels
	 */
	record Result(Calibration calibration, double[] meanErrors, double[] maxErrors) {
	}

	private PlanarCalibration() {
	}

	/**
	 * @param layout     the target points (x, y in the plane of the target) by their index
	 * @param views      the detected target points of each view (pixel centers at integers)
	 * @param radial     the number of radial coefficients (0 to 3)
	 * @param tangential with the tangential distortion
	 * @throws IllegalStateException if the linear estimate fails (e.g., all views from the same direction)
	 */
	static Result calibrate(List<Point2D_F64> layout, List<CalibrationObservation> views, int width, int height, int radial, boolean tangential) {
		/* the linear estimate */
		Zhang99ComputeTargetHomography homography = new Zhang99ComputeTargetHomography();
		homography.setTargetLayout(layout);
		List<DMatrixRMaj> hs = new ArrayList<>();
		for (CalibrationObservation v : views) {
			if (!homography.computeHomography(v.points)) {
				throw new IllegalStateException("The homography of a view could not be computed.");
			}
			hs.add(homography.getCopyOfHomography());
		}
		Zhang99CalibrationMatrixFromHomographies km = new Zhang99CalibrationMatrixFromHomographies(true);
		km.process(hs);
		DMatrixRMaj k = km.getCalibrationMatrix();
		double fx = k.get(0, 0), fy = k.get(1, 1);
		if (!(fx > 0 && fy > 0 && Double.isFinite(k.get(0, 2)) && Double.isFinite(k.get(1, 2)))) {
			throw new IllegalStateException("The linear estimate of the camera failed: please use photos of the board from more different directions (tilted).");
		}
		Zhang99DecomposeHomography decompose = new Zhang99DecomposeHomography();
		decompose.setCalibrationMatrix(k);
		int nd = radial + (tangential ? 2 : 0), np = 4 + nd + 6 * views.size();
		double[] p = new double[np];
		p[0] = fx;
		p[1] = fy;
		p[2] = k.get(0, 2);
		p[3] = k.get(1, 2);
		for (int i = 0; i < views.size(); i++) {
			Se3_F64 pose = decompose.decompose(hs.get(i));
			Rodrigues_F64 r = ConvertRotation3D_F64.matrixToRodrigues(pose.R, null);
			int o = 4 + nd + 6 * i;
			p[o] = r.unitAxisRotation.x * r.theta;
			p[o + 1] = r.unitAxisRotation.y * r.theta;
			p[o + 2] = r.unitAxisRotation.z * r.theta;
			p[o + 3] = pose.T.x;
			p[o + 4] = pose.T.y;
			p[o + 5] = pose.T.z;
		}

		/* the adjustment */
		Residuals f = new Residuals(layout, views, radial, tangential, np);
		ConfigLevenbergMarquardt config = new ConfigLevenbergMarquardt();
		UnconstrainedLeastSquares<DMatrixRMaj> lm = FactoryOptimization.levenbergMarquardt(config, true);
		lm.setFunction(f, null);
		lm.initialize(p, 1e-14, 1e-14);
		for (int i = 0; i < 500 && !lm.iterate(); i++) {
			/* until converged */
		}
		double[] q = lm.getParameters().clone();
		Calibration c = f.calibration(q, width, height, Double.NaN);

		/* the errors */
		double[] res = new double[f.getNumOfOutputsM()];
		f.process(q, res);
		double[] mean = new double[views.size()], max = new double[views.size()];
		double sum = 0;
		int r = 0, total = 0;
		for (int i = 0; i < views.size(); i++) {
			int n = views.get(i).size();
			for (int j = 0; j < n; j++, r += 2) {
				double e2 = res[r] * res[r] + res[r + 1] * res[r + 1], e = Math.sqrt(e2);
				mean[i] += e / n;
				max[i] = Math.max(max[i], e);
				sum += e2;
				total++;
			}
		}
		Calibration withRms = new Calibration(c.width(), c.height(), c.fx(), c.fy(), c.cx(), c.cy(), c.k1(), c.k2(), c.k3(), c.p1(), c.p2(), Math.sqrt(sum / total));
		return new Result(withRms, mean, max);
	}

	/* the differences of the projected and the detected target points (x, y of each point of each view) */
	private static final class Residuals implements FunctionNtoM {

		private final List<Point2D_F64> layout;
		private final List<CalibrationObservation> views;
		private final int radial, n, m;
		private final boolean tangential;

		Residuals(List<Point2D_F64> layout, List<CalibrationObservation> views, int radial, boolean tangential, int n) {
			this.layout = layout;
			this.views = views;
			this.radial = radial;
			this.tangential = tangential;
			this.n = n;
			this.m = 2 * views.stream().mapToInt(CalibrationObservation::size).sum();
		}

		Calibration calibration(double[] p, int width, int height, double rms) {
			double[] k = new double[3];
			for (int i = 0; i < radial; i++) {
				k[i] = p[4 + i];
			}
			double p1 = tangential ? p[4 + radial] : 0, p2 = tangential ? p[5 + radial] : 0;
			return new Calibration(width, height, p[0], p[1], p[2], p[3], k[0], k[1], k[2], p1, p2, rms);
		}

		@Override
		public void process(double[] p, double[] out) {
			Calibration c = calibration(p, 0, 0, Double.NaN);
			int nd = radial + (tangential ? 2 : 0), r = 0;
			DMatrixRMaj rot = new DMatrixRMaj(3, 3);
			for (int i = 0; i < views.size(); i++) {
				int o = 4 + nd + 6 * i;
				ConvertRotation3D_F64.rodriguesToMatrix(p[o], p[o + 1], p[o + 2], rot);
				double[] a = rot.data;
				for (PointIndex2D_F64 obs : views.get(i).points) {
					Point2D_F64 t = layout.get(obs.index);
					double x = a[0] * t.x + a[1] * t.y + p[o + 3], y = a[3] * t.x + a[4] * t.y + p[o + 4], z = a[6] * t.x + a[7] * t.y + p[o + 5];
					double[] d = c.distort(x / z, y / z);
					out[r++] = d[0] * c.fx() + c.cx() - obs.p.x;
					out[r++] = d[1] * c.fy() + c.cy() - obs.p.y;
				}
			}
		}

		@Override
		public int getNumOfInputsN() {
			return n;
		}

		@Override
		public int getNumOfOutputsM() {
			return m;
		}
	}
}
