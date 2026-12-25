package boofcvswt;

import java.awt.Color;
import java.util.ArrayList;
import java.util.List;
import java.util.Locale;

import boofcv.abst.feature.detect.line.DetectLineSegment;
import boofcv.factory.feature.detect.line.ConfigLineRansac;
import boofcv.factory.feature.detect.line.FactoryDetectLine;
import boofcv.struct.image.GrayF32;
import georegression.struct.line.LineSegment2D_F32;
import ij.IJ;
import ij.ImagePlus;
import ij.gui.GenericDialog;
import ij.gui.Overlay;
import ij.plugin.PlugIn;

/**
 * Automatic perspective correction ("upright") of buildings, facades, documents and other scenes
 * with straight edges: BoofCV detects line segments, the near-vertical and near-horizontal
 * segments vote by RANSAC for their vanishing points, and the image is rectified so that these
 * lines become vertical and horizontal. Not for scenes without straight edges (e.g. fields seen
 * from above).
 */
public class Auto_Upright implements PlugIn {

	static final String[] MODES = { "Vertical and horizontal lines", "Vertical lines only", "Horizontal lines only" };

	private static int mode = 1, interpolation = 0, detectSize = 1200;
	private static double maxTilt = 30, tolerance = 1.5;
	private static boolean showLines = true;

	@Override
	public void run(String arg) {
		ImagePlus imp = IJ.getImage();
		GenericDialog gd = new GenericDialog("Auto Upright");
		gd.addChoice("Correct:", MODES, MODES[mode]);
		gd.addNumericField("Lines within (degrees of vertical or horizontal):", maxTilt, 1);
		gd.addNumericField("Agreement of the lines (degrees):", tolerance, 2);
		gd.addNumericField("Image size for the line detection (pixels):", detectSize, 0);
		gd.addChoice("Interpolation:", Warp.INTERPOLATIONS, Warp.INTERPOLATIONS[interpolation]);
		gd.addCheckbox("Show the lines used on the result", showLines);
		gd.showDialog();
		if (gd.wasCanceled()) {
			return;
		}
		mode = gd.getNextChoiceIndex();
		maxTilt = gd.getNextNumber();
		tolerance = gd.getNextNumber();
		detectSize = (int) gd.getNextNumber();
		interpolation = gd.getNextChoiceIndex();
		showLines = gd.getNextBoolean();
		if (!(maxTilt > 0 && maxTilt < 45 && tolerance > 0 && detectSize >= 200)) {
			IJ.error("Auto Upright", "The angle must be between 0 and 45 degrees, the agreement positive, the size at least 200 pixels.");
			return;
		}
		IJ.showStatus("Auto Upright: detecting lines...");
		List<double[]> segs = detect(imp, detectSize);
		Rectifier r = new Rectifier(imp.getWidth(), imp.getHeight());
		List<double[]> hor = new ArrayList<>(), ver = new ArrayList<>();
		families(segs, maxTilt, hor, ver);
		List<double[]> horIn = new ArrayList<>(), verIn = new ArrayList<>();
		double[] vy = mode != 2 ? r.vanishingPointRansac(ver, tolerance, 3, verIn) : null;
		double[] vx = mode != 1 ? r.vanishingPointRansac(hor, tolerance, 3, horIn) : null;
		IJ.showStatus("");
		String found = String.format(Locale.ROOT, "%d line segments: %d near vertical (%d agree), %d near horizontal (%d agree)", segs.size(), ver.size(), verIn.size(), hor.size(),
				horIn.size());
		if (vx == null && vy == null) {
			IJ.error("Auto Upright", "No common vanishing point found (" + found + ").\nTry 'Rectify by Lines' with lines drawn along the edges.");
			return;
		}
		try {
			Rectifier.Result res = r.fromVanishingPoints(vx, vy);
			ImagePlus out = Warp.apply(imp, res.toOutput(), res.width(), res.height(), interpolation == 0, Tools.title(imp, "_upright"));
			if (showLines) {
				Overlay o = Tools.overlay(verIn, res.toOutput(), Color.yellow);
				Tools.overlay(horIn, res.toOutput(), Color.cyan).forEach(o::add);
				out.setOverlay(o);
			}
			out.setProp("Homography", res.toOutput().toString());
			out.show();
			IJ.log("Auto Upright: " + found + (vy == null && mode != 2 ? "; vertical not corrected" : "") + (vx == null && mode != 1 ? "; horizontal not corrected" : "")
					+ String.format(Locale.ROOT, "; result %d x %d%s", res.width(), res.height(), res.cropped() ? " (cropped: very strong correction)" : ""));
		} catch (IllegalArgumentException e) {
			IJ.error("Auto Upright", e.getMessage());
		}
	}

	/** The line segments of the current plane, in pixel coordinates of the full image. */
	static List<double[]> detect(ImagePlus imp, int detectSize) {
		double[] f = new double[1];
		GrayF32 g = Tools.gray(imp.getProcessor(), detectSize, f);
		DetectLineSegment<GrayF32> detector = FactoryDetectLine.lineRansac(new ConfigLineRansac(40, 30, 2.36, true), GrayF32.class);
		List<double[]> segs = new ArrayList<>();
		double minLength = 0.03 * Math.max(g.width, g.height);
		for (LineSegment2D_F32 s : detector.detect(g)) {
			double[] seg = { (s.a.x + 0.5) / f[0], (s.a.y + 0.5) / f[0], (s.b.x + 0.5) / f[0], (s.b.y + 0.5) / f[0] };
			if (Rectifier.length(seg) * f[0] >= minLength) {
				segs.add(seg);
			}
		}
		return segs;
	}

	/* Near-horizontal and near-vertical segments (within maxTilt degrees) */
	static void families(List<double[]> segs, double maxTilt, List<double[]> hor, List<double[]> ver) {
		for (double[] s : segs) {
			double a = Math.toDegrees(Math.atan2(Math.abs(s[3] - s[1]), Math.abs(s[2] - s[0])));
			if (a <= maxTilt) {
				hor.add(s);
			} else if (a >= 90 - maxTilt) {
				ver.add(s);
			}
		}
	}
}
