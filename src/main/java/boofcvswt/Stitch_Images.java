package boofcvswt;

import java.io.File;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Locale;

import ij.IJ;
import ij.ImagePlus;
import ij.WindowManager;
import ij.gui.GenericDialog;
import ij.measure.ResultsTable;
import ij.plugin.PlugIn;

/**
 * Stitches overlapping images (the open images or the files of a folder): BoofCV features (SIFT
 * or SURF) matched in pairs with a perspective transform, tie points set by hand, all overlaps
 * adjusted together, the brightness balanced and the overlaps blended. Stacks and hyperstacks of
 * the same size are aligned on their current planes and stitched plane by plane.
 */
public class Stitch_Images implements PlugIn {

	static final String[] SOURCES = { "All open images (sorted by title)", "Files of a folder (sorted by name)" };
	static final String[] FEATURES = { "SIFT", "SURF (faster)", "None (tie points only)" };

	private static int source = 0, features = 0, detectSize = 1600, maxFeatures = 3000, neighbours = 0, model = Stitcher.PERSPECTIVE, blending = 0, interpolation = 0;
	private static double ratio = 0.8, distance = 3, scale = 100;
	private static boolean ties = true, adjust = true, gain = true;

	@Override
	public void run(String arg) {
		GenericDialog gd = new GenericDialog("Stitch Images by Features");
		gd.addChoice("Images:", SOURCES, SOURCES[source]);
		gd.addChoice("Features:", FEATURES, FEATURES[features]);
		gd.addNumericField("Image size for the features (pixels):", detectSize, 0);
		gd.addNumericField("Maximum features per image:", maxFeatures, 0);
		gd.addNumericField("Match ratio (best to second best):", ratio, 2);
		gd.addNumericField("Inlier distance (pixels):", distance, 1);
		gd.addNumericField("Neighbours in the order (0: all pairs):", neighbours, 0);
		gd.addChoice("Transform:", Stitcher.MODELS, Stitcher.MODELS[model]);
		gd.addCheckbox("Use the tie points (Add Tie Points for Stitching)", ties);
		gd.addCheckbox("Adjust all overlaps together (bundle adjustment)", adjust);
		gd.addChoice("Overlaps:", Stitcher.BLENDING, Stitcher.BLENDING[blending]);
		gd.addCheckbox("Balance the brightness", gain);
		gd.addNumericField("Output scale (%):", scale, 0);
		gd.addChoice("Interpolation:", Warp.INTERPOLATIONS, Warp.INTERPOLATIONS[interpolation]);
		gd.showDialog();
		if (gd.wasCanceled()) {
			return;
		}
		source = gd.getNextChoiceIndex();
		features = gd.getNextChoiceIndex();
		detectSize = (int) gd.getNextNumber();
		maxFeatures = (int) gd.getNextNumber();
		ratio = gd.getNextNumber();
		distance = gd.getNextNumber();
		neighbours = (int) gd.getNextNumber();
		model = gd.getNextChoiceIndex();
		ties = gd.getNextBoolean();
		adjust = gd.getNextBoolean();
		blending = gd.getNextChoiceIndex();
		gain = gd.getNextBoolean();
		scale = gd.getNextNumber();
		interpolation = gd.getNextChoiceIndex();
		if (!(detectSize >= 200 && maxFeatures >= 50 && ratio > 0 && ratio <= 1 && distance > 0 && scale >= 1 && scale <= 400)) {
			IJ.error("Stitch Images", "Size at least 200, at least 50 features, a ratio between 0 and 1, a positive distance and a scale of 1 to 400 %, please.");
			return;
		}
		if (features == 2 && !ties) {
			IJ.error("Stitch Images", "Without features the tie points are needed.");
			return;
		}
		List<ImagePlus> imps = source == 0 ? openImages() : folder();
		if (imps == null) {
			return;
		}
		if (imps.size() < 2) {
			IJ.error("Stitch Images", "At least two images are needed.");
			return;
		}
		Stitcher.Options o = new Stitcher.Options(features < 2, features == 0, detectSize, maxFeatures, ratio, distance, neighbours, model, ties, adjust, blending, gain,
				scale, interpolation == 0, Math.max(1, Runtime.getRuntime().availableProcessors() - 1));
		long t0 = System.nanoTime();
		try {
			Stitcher.Result r = Stitcher.stitch(imps, o, s -> IJ.showStatus("Stitch: " + s + "..."));
			IJ.showStatus("");
			report(r);
			if (r.imp() == null) {
				IJ.error("Stitch Images", "No image could be placed.");
				return;
			}
			r.imp().show();
			long placed = r.views().stream().filter(v -> v.placed).count();
			IJ.log(String.format(Locale.ROOT, "Stitch Images: %d of %d images, %d overlaps, %s features, RMS %.2f pixels%s%s, %.1f s", placed, imps.size(), r.edges(),
					FEATURES[features].replaceFirst(" .*", ""), r.rmsAfter(), adjust && r.rmsAfter() != r.rmsBefore() ? String.format(Locale.ROOT, " (before the adjustment %.2f)", r.rmsBefore()) : "",
					r.ties() > 0 ? String.format(Locale.ROOT, ", %d tie point(s) with RMS %.2f pixels", r.ties(), r.tieRms()) : "", (System.nanoTime() - t0) / 1e9));
		} catch (IllegalArgumentException e) {
			IJ.showStatus("");
			IJ.error("Stitch Images", e.getMessage());
		}
	}

	private static void report(Stitcher.Result r) {
		ResultsTable rt = new ResultsTable();
		for (Stitcher.View v : r.views()) {
			rt.incrementCounter();
			rt.addValue("Image", v.name);
			rt.addValue("Placed", v.placed ? "yes" : "no");
			rt.addValue("Overlaps", v.links);
			rt.addValue("Matches", v.inliers);
			rt.addValue("Tie points", v.ties);
			rt.addValue("Gain", v.gain);
			rt.addValue("Message", v.message);
		}
		rt.show("Stitching");
	}

	/* The open images in the natural order of their titles */
	static List<ImagePlus> openImages() {
		int[] ids = WindowManager.getIDList();
		List<ImagePlus> res = new ArrayList<>();
		if (ids != null) {
			for (int id : ids) {
				ImagePlus imp = WindowManager.getImage(id);
				if (imp != null && !imp.getTitle().startsWith("Stitched")) {
					res.add(imp);
				}
			}
		}
		res.sort((a, b) -> natural(a.getTitle(), b.getTitle()));
		return res;
	}

	private static List<ImagePlus> folder() {
		String dir = IJ.getDirectory("Folder with the images");
		if (dir == null) {
			return null;
		}
		String[] names = new File(dir).list((d, n) -> n.toLowerCase(Locale.ROOT).matches(".*\\.(jpe?g|tiff?|png)$") && !n.startsWith("."));
		if (names == null) {
			return List.of();
		}
		Arrays.sort(names, Stitch_Images::natural);
		List<ImagePlus> res = new ArrayList<>();
		for (int i = 0; i < names.length; i++) {
			IJ.showStatus("Stitch: reading " + names[i] + "...");
			IJ.showProgress(i, names.length);
			ImagePlus imp = IJ.openImage(new File(dir, names[i]).getPath());
			if (imp != null) {
				res.add(imp);
			}
		}
		IJ.showProgress(1.0);
		return res;
	}

	/* Numbers in names compared by value (photo_2 before photo_10) */
	static int natural(String a, String b) {
		int i = 0, j = 0;
		while (i < a.length() && j < b.length()) {
			char ca = a.charAt(i), cb = b.charAt(j);
			if (Character.isDigit(ca) && Character.isDigit(cb)) {
				int si = i, sj = j;
				while (i < a.length() && Character.isDigit(a.charAt(i))) {
					i++;
				}
				while (j < b.length() && Character.isDigit(b.charAt(j))) {
					j++;
				}
				int c = new java.math.BigInteger(a.substring(si, i)).compareTo(new java.math.BigInteger(b.substring(sj, j)));
				if (c != 0) {
					return c;
				}
			} else {
				int c = Character.compare(Character.toLowerCase(ca), Character.toLowerCase(cb));
				if (c != 0) {
					return c;
				}
				i++;
				j++;
			}
		}
		return Integer.compare(a.length() - i, b.length() - j);
	}
}
