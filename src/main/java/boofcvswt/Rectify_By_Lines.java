package boofcvswt;

import java.awt.Color;
import java.util.ArrayList;
import java.util.List;
import java.util.Locale;

import ij.IJ;
import ij.ImagePlus;
import ij.gui.GenericDialog;
import ij.gui.Roi;
import ij.measure.Calibration;
import ij.plugin.PlugIn;
import ij.process.FloatPolygon;

/**
 * Perspective rectification of the current image.
 * <ul>
 * <li>Lines: straight (or segmented) lines along edges that should be horizontal or vertical, in
 * the selection and the ROI Manager. At least two lines of a direction remove its convergence
 * (vanishing point); the lines become parallel to the image axes.</li>
 * <li>Rectangle: a selection of four points (polygon or multi-point) on a rectangle of known size,
 * e.g. a sheet, a plot frame or a facade. The result is calibrated in the given unit.</li>
 * </ul>
 * The transform (source to result) is stored in the result as the property "Homography".
 */
public class Rectify_By_Lines implements PlugIn {

	static final String[] CORRECT = { "Horizontal and vertical lines", "Vertical lines only", "Horizontal lines only" };

	private static int correct = 0, interpolation = 0;
	private static boolean showLines = true, crop = false;
	private static double rectWidth = 1, rectHeight = 1, pixelSize = 0;
	private static String unit = "m";

	@Override
	public void run(String arg) {
		ImagePlus imp = IJ.getImage();
		Roi roi = imp.getRoi();
		if (roi != null && (roi.getType() == Roi.POLYGON || roi.getType() == Roi.POINT) && roi.getFloatPolygon().npoints == 4) {
			rectangle(imp, roi.getFloatPolygon());
		} else {
			lines(imp);
		}
	}

	private void lines(ImagePlus imp) {
		List<double[]> segs = Tools.segments(imp);
		List<double[]> hor = new ArrayList<>(), ver = new ArrayList<>();
		for (double[] s : segs) {
			(Rectifier.horizontal(s) ? hor : ver).add(s);
		}
		if (hor.size() < 2 && ver.size() < 2) {
			IJ.error("Rectify by Lines",
					"Please draw at least two straight lines along edges that should be vertical\n(or horizontal), and add them to the ROI Manager (key t).\n \nOr select four points of a rectangle of known size (polygon or multi-point)\nto rectify the image to this rectangle.\n \nFound: "
							+ hor.size() + " horizontal and " + ver.size() + " vertical lines.");
			return;
		}
		int def = hor.size() >= 2 && ver.size() >= 2 ? correct : ver.size() >= 2 ? 1 : 2;
		GenericDialog gd = new GenericDialog("Rectify by Lines");
		gd.addMessage(hor.size() + " horizontal and " + ver.size() + " vertical lines (selection and ROI Manager).\nTwo or more lines of a direction remove its convergence.");
		gd.addChoice("Correct:", CORRECT, CORRECT[def]);
		gd.addChoice("Interpolation:", Warp.INTERPOLATIONS, Warp.INTERPOLATIONS[interpolation]);
		gd.addCheckbox("Show the lines on the result", showLines);
		gd.showDialog();
		if (gd.wasCanceled()) {
			return;
		}
		int c = gd.getNextChoiceIndex();
		interpolation = gd.getNextChoiceIndex();
		showLines = gd.getNextBoolean();
		if (hor.size() >= 2 && ver.size() >= 2) {
			correct = c;
		}
		boolean useHor = c != 1, useVer = c != 2;
		if (useHor && hor.size() < 2 || useVer && ver.size() < 2) {
			IJ.error("Rectify by Lines", "This needs at least two " + (useVer && ver.size() < 2 ? "vertical" : "horizontal") + " lines.");
			return;
		}
		Rectifier r = new Rectifier(imp.getWidth(), imp.getHeight());
		try {
			double[] vx = useHor ? r.vanishingPoint(hor) : null, vy = useVer ? r.vanishingPoint(ver) : null;
			Rectifier.Result res = r.fromVanishingPoints(vx, vy);
			ImagePlus out = Warp.apply(imp, res.toOutput(), res.width(), res.height(), interpolation == 0, Tools.title(imp, "_rectified"));
			if (showLines) {
				List<double[]> used = new ArrayList<>();
				if (useHor) {
					used.addAll(hor);
				}
				if (useVer) {
					used.addAll(ver);
				}
				out.setOverlay(Tools.overlay(used, res.toOutput(), Color.yellow));
			}
			out.setProp("Homography", res.toOutput().toString());
			out.show();
			IJ.log(String.format(Locale.ROOT, "Rectify by Lines: %s, %d horizontal, %d vertical lines, result %d x %d%s", CORRECT[c], useHor ? hor.size() : 0, useVer ? ver.size() : 0,
					res.width(), res.height(), res.cropped() ? " (cropped: very strong correction)" : ""));
		} catch (IllegalArgumentException e) {
			IJ.error("Rectify by Lines", e.getMessage());
		}
	}

	private void rectangle(ImagePlus imp, FloatPolygon p) {
		double[] xs = new double[4], ys = new double[4];
		for (int i = 0; i < 4; i++) {
			xs[i] = p.xpoints[i];
			ys[i] = p.ypoints[i];
		}
		double[] q = Rectifier.orderCorners(xs, ys);
		GenericDialog gd = new GenericDialog("Rectify to Rectangle");
		gd.addMessage("The four points are the corners of a rectangle (top left, top right,\nbottom right, bottom left as seen in the image).");
		gd.addNumericField("Width of the rectangle:", rectWidth, 3);
		gd.addNumericField("Height of the rectangle:", rectHeight, 3);
		gd.addStringField("Unit:", unit);
		gd.addNumericField("Pixel size (0: automatic):", pixelSize, 5);
		gd.addCheckbox("Crop to the rectangle", crop);
		gd.addChoice("Interpolation:", Warp.INTERPOLATIONS, Warp.INTERPOLATIONS[interpolation]);
		gd.showDialog();
		if (gd.wasCanceled()) {
			return;
		}
		rectWidth = gd.getNextNumber();
		rectHeight = gd.getNextNumber();
		unit = gd.getNextString().trim();
		pixelSize = gd.getNextNumber();
		crop = gd.getNextBoolean();
		interpolation = gd.getNextChoiceIndex();
		if (!(rectWidth > 0 && rectHeight > 0) || Double.isNaN(pixelSize) || pixelSize < 0) {
			IJ.error("Rectify to Rectangle", "The width, the height and the pixel size must be positive.");
			return;
		}
		/* automatic: the mean side of the rectangle keeps its length in pixels */
		double perimeter = 0;
		for (int i = 0; i < 4; i++) {
			perimeter += Math.hypot(q[(2 * i + 2) % 8] - q[2 * i], q[(2 * i + 3) % 8] - q[2 * i + 1]);
		}
		double size = pixelSize > 0 ? pixelSize : 2 * (rectWidth + rectHeight) / perimeter;
		double pw = rectWidth / size, ph = rectHeight / size;
		try {
			Homography h = Rectifier.fromPoints(q, new double[] { 0, 0, pw, 0, pw, ph, 0, ph });
			Rectifier.Result res = crop ? Rectifier.box(h, 0, 0, pw, ph) : new Rectifier(imp.getWidth(), imp.getHeight()).bounded(h);
			if ((double) res.width() * res.height() > 4e8) {
				IJ.error("Rectify to Rectangle", "The result would be too large (" + res.width() + " x " + res.height() + "): choose a larger pixel size.");
				return;
			}
			ImagePlus out = Warp.apply(imp, res.toOutput(), res.width(), res.height(), interpolation == 0, Tools.title(imp, "_rectified"));
			Calibration cal = out.getCalibration();
			cal.pixelWidth = size;
			cal.pixelHeight = size;
			cal.setUnit(unit.isEmpty() ? "pixel" : unit);
			/* the origin at the top left corner of the rectangle */
			double[] o = res.toOutput().apply(q[0], q[1]);
			cal.xOrigin = o[0];
			cal.yOrigin = o[1];
			out.setProp("Homography", res.toOutput().toString());
			out.show();
			IJ.log(String.format(Locale.ROOT, "Rectify to Rectangle: %s x %s %s, pixel size %s %s, result %d x %d%s", fmt(rectWidth), fmt(rectHeight), unit, fmt(size), unit, res.width(),
					res.height(), res.cropped() ? " (cropped: very strong correction)" : ""));
		} catch (IllegalArgumentException e) {
			IJ.error("Rectify to Rectangle", e.getMessage());
		}
	}

	/* up to 6 significant digits, without trailing zeros */
	private static String fmt(double v) {
		return new java.math.BigDecimal(v).round(new java.math.MathContext(6)).stripTrailingZeros().toPlainString();
	}
}
