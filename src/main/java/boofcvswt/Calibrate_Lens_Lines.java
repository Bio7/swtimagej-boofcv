package boofcvswt;

import java.awt.Color;
import java.io.IOException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Locale;

import ij.IJ;
import ij.ImagePlus;
import ij.gui.GenericDialog;
import ij.gui.Overlay;
import ij.gui.PolygonRoi;
import ij.gui.Roi;
import ij.io.SaveDialog;
import ij.measure.ResultsTable;
import ij.plugin.PlugIn;

/**
 * Calibrates the radial lens distortion from lines that are straight in the scene (e.g., field
 * borders, roads, walls), drawn as segmented lines along their curved images ("plumb line"
 * method, {@link LineCalibration}). Useful when no photos of a checkerboard are available, e.g.
 * for a single photo of a drone or action camera. The calibration is saved in the YAML format of
 * OpenCV like the one from the checkerboard, so that "Undistort with Calibration" corrects further
 * photos of the same camera and mode. Lines do not determine the focal length: the calibration
 * uses half of the image diagonal, and only the distortion is meaningful.
 */
public class Calibrate_Lens_Lines implements PlugIn {

	static final String[] DISTORTIONS = { "Radial k1", "Radial k1, k2", "Radial k1, k2, k3" };
	static final String[] RESULTS = { "Rectilinear (largest rectangle without empty areas)", "Whole image (larger)", "Same size (the borders cropped)" };

	private static int distortion = 1, result = 0, interpolation = 0;
	private static boolean center = false, undistort = true, perspective = true, showLines = true, save = true, copy = false;

	@Override
	public void run(String arg) {
		ImagePlus imp = IJ.getImage();
		List<double[][]> all = Tools.polylines(imp);
		List<double[][]> lines = new ArrayList<>();
		int points = 0, straight = 0;
		for (double[][] l : all) {
			if (l.length >= 3) {
				lines.add(l);
				points += l.length;
			} else {
				straight++;
			}
		}
		if (lines.isEmpty()) {
			IJ.error("Calibrate Lens from Lines", "Please draw segmented lines (at least 3 points each) along edges that are straight in the scene,\n"
					+ "e.g. field borders, roads or walls, and add them to the ROI Manager (key t).\n \n"
					+ "Several long lines near the image edges and corners, in different directions, give the best result."
					+ (straight > 0 ? "\n \nFound " + straight + " straight line(s) with 2 points: they show no bending." : ""));
			return;
		}
		GenericDialog gd = new GenericDialog("Calibrate Lens from Lines");
		gd.addMessage(lines.size() + " segmented line(s) with " + points + " points (selection and ROI Manager)" + (straight > 0 ? ", " + straight + " straight line(s) left out" : "")
				+ ".\nThe lines follow edges that are straight in the scene.");
		gd.addChoice("Distortion:", DISTORTIONS, DISTORTIONS[distortion]);
		gd.addCheckbox("Fit the distortion center (else the image center)", center);
		gd.addCheckbox("Undistort the image", undistort);
		gd.addCheckbox("Make the lines horizontal and vertical (perspective)", perspective);
		gd.addChoice("Result:", RESULTS, RESULTS[result]);
		gd.addChoice("Interpolation:", Warp.INTERPOLATIONS, Warp.INTERPOLATIONS[interpolation]);
		gd.addCheckbox("Show the corrected lines on the result", showLines);
		gd.addCheckbox("Save the calibration (OpenCV YAML)", save);
		gd.addCheckbox("Copy the calibration to the clipboard", copy);
		gd.showDialog();
		if (gd.wasCanceled()) {
			return;
		}
		distortion = gd.getNextChoiceIndex();
		center = gd.getNextBoolean();
		undistort = gd.getNextBoolean();
		perspective = gd.getNextBoolean();
		result = gd.getNextChoiceIndex();
		interpolation = gd.getNextChoiceIndex();
		showLines = gd.getNextBoolean();
		save = gd.getNextBoolean();
		copy = gd.getNextBoolean();

		/* to pixel coordinates with the center of the first pixel at 0 (OpenCV) */
		List<double[][]> cv = new ArrayList<>();
		for (double[][] l : lines) {
			double[][] q = new double[l.length][];
			for (int i = 0; i < l.length; i++) {
				q[i] = new double[] { l[i][0] - 0.5, l[i][1] - 0.5 };
			}
			cv.add(q);
		}
		long t0 = System.currentTimeMillis();
		IJ.showStatus("Calibrate Lens from Lines: fitting...");
		LineCalibration.Result r;
		try {
			r = LineCalibration.calibrate(cv, imp.getWidth(), imp.getHeight(), distortion + 1, center);
		} catch (IllegalArgumentException e) {
			IJ.showStatus("");
			IJ.error("Calibrate Lens from Lines", e.getMessage());
			return;
		}
		IJ.showStatus("");
		report(r, System.currentTimeMillis() - t0);
		Calibration c = r.calibration();

		if (undistort) {
			Homography h = perspective ? perspective(c, lines, imp.getWidth(), imp.getHeight()) : null;
			int[] bounds = bounds(c, result, imp.getWidth(), imp.getHeight(), h);
			ImagePlus out = c.undistortImage(imp, interpolation == 0, bounds, h);
			if (h != null) {
				out.setProp("Homography", h.toString());
			}
			if (showLines) {
				out.setOverlay(overlay(c, lines, bounds, h));
			}
			out.show();
		}
		String comment = "Lens distortion from " + lines.size() + " lines straight in the scene (" + points + " points), plumb line method, " + DISTORTIONS[distortion]
				+ (center ? ", fitted distortion center" : ", image center") + "\n"
				+ "The focal length is not determined by lines: fx = fy = half of the image diagonal (the coefficients refer to it)\n"
				+ "Principal point: pixel coordinates with the center of the first pixel at 0 (OpenCV)";
		if (copy) {
			Calibrate_Lens.toClipboard(c.toYaml(comment));
			IJ.log("  The calibration is in the clipboard (OpenCV YAML).");
		}
		if (save) {
			SaveDialog sd = new SaveDialog("Save the calibration", Tools.title(imp, "_lens"), ".yaml");
			if (sd.getFileName() != null) {
				Path file = Path.of(sd.getDirectory(), sd.getFileName());
				try {
					c.write(file, comment);
					IJ.log("Saved: " + file);
				} catch (IOException e) {
					IJ.error("Calibrate Lens from Lines", "The calibration could not be saved: " + e.getMessage());
				}
			}
		}
	}

	/** The part of the undistorted image of a choice of {@link #RESULTS} (null: the size of the image). */
	static int[] bounds(Calibration c, int result, int w, int h) {
		return bounds(c, result, w, h, null);
	}

	/** The same with a homography after the undistortion (null: none). */
	static int[] bounds(Calibration c, int result, int w, int h, Homography after) {
		if (result == 2) {
			if (after == null) {
				return null;
			}
			/* the size of the image about the transformed image center */
			Calibration s = c.scaled(w, h);
			double[] m = after.apply(s.cx() + 0.5, s.cy() + 0.5);
			return new int[] { (int) Math.round(m[0] - w / 2.0), (int) Math.round(m[1] - h / 2.0), w, h };
		}
		int[] b = result == 0 ? c.innerBounds(w, h, after) : c.wholeBounds(w, h, Rectifier.MAX_AREA_FACTOR, after);
		if (b == null) {
			IJ.log("  The border of the image has no undistorted position: the result has the size of the image.");
		}
		return b;
	}

	private static void report(LineCalibration.Result r, long ms) {
		Calibration c = r.calibration();
		IJ.log(String.format(Locale.ROOT, "Calibrate Lens from Lines: %d lines, straightness (RMS distance to a straight line) %.2f pixels before, %.3f pixels after (%d iterations, %.1f s)",
				r.lineBefore().length, r.rmsBefore(), r.rmsAfter(), r.iterations(), ms / 1000.0));
		IJ.log(String.format(Locale.ROOT, "  Distortion k1 %s, k2 %s, k3 %s with fx = fy = %.3f pixels (half of the image diagonal; lines do not determine the focal length)", g(c.k1()),
				g(c.k2()), g(c.k3()), c.fx()));
		IJ.log(String.format(Locale.ROOT, "  Distortion center %.3f, %.3f (from the upper left image corner: %.3f, %.3f), largest displacement at the border %.1f pixels", c.cx(), c.cy(),
				c.cx() + 0.5, c.cy() + 0.5, c.maxDistortion()));
		double off = Math.hypot(c.cx() - (c.width() - 1) / 2.0, c.cy() - (c.height() - 1) / 2.0);
		if (off > 0.1 * Math.hypot(c.width(), c.height())) {
			IJ.log(String.format(Locale.ROOT, "  The fitted distortion center is %.0f pixels from the image center: probably not determined by the lines. Fit with the image center, or draw more lines in all directions.", off));
		}
		ResultsTable rt = new ResultsTable();
		double median = median(r.lineAfter());
		List<String> suspicious = new ArrayList<>();
		for (int i = 0; i < r.lineBefore().length; i++) {
			rt.incrementCounter();
			rt.addValue("Line", i + 1);
			rt.addValue("RMS before", r.lineBefore()[i]);
			rt.addValue("RMS after", r.lineAfter()[i]);
			if (r.lineAfter()[i] > Math.max(3 * median, 1)) {
				suspicious.add(String.valueOf(i + 1));
			}
		}
		rt.show("Lens from lines");
		if (!suspicious.isEmpty()) {
			IJ.log("  Lines " + String.join(", ", suspicious)
					+ " stay much less straight than the others (not straight in the scene, or imprecise points?). Removing or redrawing them may improve the calibration.");
		}
	}

	private static double median(double[] v) {
		double[] s = v.clone();
		Arrays.sort(s);
		return s.length == 0 ? 0 : s[s.length / 2];
	}

	/**
	 * The homography that makes the corrected lines horizontal and vertical (lines closer to the
	 * horizontal or to the vertical; a direction needs at least two lines), or null if no direction
	 * has two lines.
	 */
	static Homography perspective(Calibration c, List<double[][]> lines, int w, int h) {
		List<double[]> hor = new ArrayList<>(), ver = new ArrayList<>();
		for (double[][] l : lines) {
			double[][] u = corrected(c, l);
			if (u.length < 2) {
				continue;
			}
			/* the end points projected onto the straight line through the corrected points */
			double[] seg = LineCalibration.segment(u);
			if (Rectifier.length(seg) >= 1) {
				(Rectifier.horizontal(seg) ? hor : ver).add(seg);
			}
		}
		if (hor.size() < 2 && ver.size() < 2) {
			IJ.log("  Perspective: at least two horizontal or two vertical lines are needed; not corrected.");
			return null;
		}
		Rectifier r = new Rectifier(w, h);
		try {
			Homography hom = r.fromVanishingPoints(hor.size() >= 2 ? r.vanishingPoint(hor) : null, ver.size() >= 2 ? r.vanishingPoint(ver) : null).toOutput();
			IJ.log("  Perspective: " + (hor.size() >= 2 ? hor.size() : 0) + " horizontal and " + (ver.size() >= 2 ? ver.size() : 0) + " vertical lines made parallel to the image axes.");
			return hom;
		} catch (IllegalArgumentException e) {
			IJ.log("  Perspective: " + e.getMessage() + "; not corrected.");
			return null;
		}
	}

	/* the corrected points of a line (pixel coordinates with the origin at the upper left corner) */
	private static double[][] corrected(Calibration c, double[][] l) {
		List<double[]> out = new ArrayList<>();
		for (double[] q : l) {
			double[] u = c.undistortPixel(q[0] - 0.5, q[1] - 0.5);
			if (u != null) {
				out.add(new double[] { u[0] + 0.5, u[1] + 0.5 });
			}
		}
		return out.toArray(new double[0][]);
	}

	/* the corrected lines on the result */
	private static Overlay overlay(Calibration c, List<double[][]> lines, int[] bounds, Homography after) {
		Overlay o = new Overlay();
		double ox = bounds == null ? 0 : bounds[0], oy = bounds == null ? 0 : bounds[1];
		for (double[][] l : lines) {
			float[] x = new float[l.length], y = new float[l.length];
			int n = 0;
			for (double[] u : corrected(c, l)) {
				double[] e = after == null ? u : after.apply(u[0], u[1]);
				x[n] = (float) (e[0] - ox);
				y[n++] = (float) (e[1] - oy);
			}
			if (n >= 2) {
				PolygonRoi p = new PolygonRoi(Arrays.copyOf(x, n), Arrays.copyOf(y, n), n, Roi.POLYLINE);
				p.setStrokeColor(Color.cyan);
				p.setStrokeWidth(2);
				o.add(p);
			}
		}
		return o;
	}

	private static String g(double v) {
		return String.format(Locale.ROOT, "%.6g", v);
	}
}
