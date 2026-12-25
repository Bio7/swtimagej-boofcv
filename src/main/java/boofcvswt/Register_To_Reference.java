package boofcvswt;

import java.util.ArrayList;
import java.util.List;
import java.util.Locale;
import java.util.Map;

import org.ddogleg.fitting.modelset.ModelMatcher;
import org.ddogleg.struct.DogArray;
import org.ddogleg.struct.FastAccess;

import boofcv.abst.feature.associate.AssociateDescription;
import boofcv.abst.feature.detdesc.ConfigCompleteSift;
import boofcv.abst.feature.detdesc.DetectDescribePoint;
import boofcv.abst.feature.detect.interest.ConfigFastHessian;
import boofcv.factory.feature.associate.ConfigAssociateGreedy;
import boofcv.factory.feature.associate.FactoryAssociation;
import boofcv.factory.feature.detdesc.FactoryDetectDescribe;
import boofcv.factory.geo.ConfigHomography;
import boofcv.factory.geo.ConfigRansac;
import boofcv.factory.geo.FactoryMultiViewRobust;
import boofcv.struct.feature.AssociatedIndex;
import boofcv.struct.feature.TupleDesc_F64;
import boofcv.struct.geo.AssociatedPair;
import boofcv.struct.image.GrayF32;
import georegression.struct.homography.Homography2D_F64;
import georegression.struct.point.Point2D_F64;
import ij.IJ;
import ij.ImagePlus;
import ij.WindowManager;
import ij.gui.GenericDialog;
import ij.gui.PointRoi;
import ij.plugin.PlugIn;

/**
 * Aligns an image to a reference image (e.g. a photo to an orthophoto or a map, or an image of a
 * series to the first one): BoofCV finds SIFT or SURF features in both images and matches them,
 * RANSAC finds the perspective transform (homography) of the matches that agree. The aligned
 * image has the size, the calibration and the properties (e.g. a georeference) of the reference.
 * The transform (image to reference) is stored as the property "Homography".
 */
public class Register_To_Reference implements PlugIn {

	static final String[] FEATURES = { "SIFT", "SURF (faster)" };

	private static int features = 0, interpolation = 0, detectSize = 1600, maxFeatures = 3000;
	private static double ratio = 0.8, distance = 3;
	private static boolean showPoints = true;

	/** The result of a registration. */
	record Match(Homography toReference, int matches, int inliers, double rms, List<AssociatedPair> pairs) {
	}

	@Override
	public void run(String arg) {
		int[] ids = WindowManager.getIDList();
		if (ids == null || ids.length < 2) {
			IJ.error("Register to Reference", "This needs two open images: the image to align and the reference.");
			return;
		}
		String[] titles = new String[ids.length];
		for (int i = 0; i < ids.length; i++) {
			titles[i] = WindowManager.getImage(ids[i]).getTitle();
		}
		ImagePlus current = WindowManager.getCurrentImage();
		String first = current != null ? current.getTitle() : titles[titles.length - 1];
		/* the reference: the image opened last before the current one */
		String second = null;
		for (int i = titles.length - 1; i >= 0 && second == null; i--) {
			if (!titles[i].equals(first)) {
				second = titles[i];
			}
		}
		GenericDialog gd = new GenericDialog("Register to Reference");
		gd.addChoice("Image to align:", titles, first);
		gd.addChoice("Reference:", titles, second);
		gd.addChoice("Features:", FEATURES, FEATURES[features]);
		gd.addNumericField("Image size for the features (pixels):", detectSize, 0);
		gd.addNumericField("Maximum features per image:", maxFeatures, 0);
		gd.addNumericField("Match ratio (best to second best):", ratio, 2);
		gd.addNumericField("Inlier distance (pixels of the reference):", distance, 1);
		gd.addChoice("Interpolation:", Warp.INTERPOLATIONS, Warp.INTERPOLATIONS[interpolation]);
		gd.addCheckbox("Show the matched points", showPoints);
		gd.showDialog();
		if (gd.wasCanceled()) {
			return;
		}
		ImagePlus src = WindowManager.getImage(ids[gd.getNextChoiceIndex()]);
		ImagePlus ref = WindowManager.getImage(ids[gd.getNextChoiceIndex()]);
		features = gd.getNextChoiceIndex();
		detectSize = (int) gd.getNextNumber();
		maxFeatures = (int) gd.getNextNumber();
		ratio = gd.getNextNumber();
		distance = gd.getNextNumber();
		interpolation = gd.getNextChoiceIndex();
		showPoints = gd.getNextBoolean();
		if (src == ref) {
			IJ.error("Register to Reference", "Please choose two different images.");
			return;
		}
		if (!(detectSize >= 200 && maxFeatures >= 50 && ratio > 0 && ratio <= 1 && distance > 0)) {
			IJ.error("Register to Reference", "Size at least 200, at least 50 features, a ratio between 0 and 1 and a positive distance, please.");
			return;
		}
		try {
			Match m = match(src, ref, features == 0, detectSize, maxFeatures, ratio, distance);
			ImagePlus out = Warp.apply(src, m.toReference(), ref.getWidth(), ref.getHeight(), interpolation == 0, Tools.title(src, "_aligned"));
			copyReference(ref, out);
			out.setProp("Homography", m.toReference().toString());
			if (showPoints) {
				float[] sx = new float[m.pairs().size()], sy = new float[sx.length], rx = new float[sx.length], ry = new float[sx.length];
				for (int i = 0; i < sx.length; i++) {
					AssociatedPair p = m.pairs().get(i);
					sx[i] = (float) p.p1.x;
					sy[i] = (float) p.p1.y;
					rx[i] = (float) p.p2.x;
					ry[i] = (float) p.p2.y;
				}
				src.setRoi(new PointRoi(sx, sy));
				ref.setRoi(new PointRoi(rx, ry));
				out.setRoi(new PointRoi(rx, ry));
			}
			out.show();
			IJ.log(String.format(Locale.ROOT, "Register to Reference: %s to %s with %s, %d matches, %d agree (RANSAC), RMS %.2f pixels of the reference", src.getTitle(), ref.getTitle(),
					FEATURES[features], m.matches(), m.inliers(), m.rms()));
		} catch (IllegalArgumentException e) {
			IJ.error("Register to Reference", e.getMessage());
		}
	}

	/** The homography of the image to the reference from matched features. */
	static Match match(ImagePlus src, ImagePlus ref, boolean sift, int detectSize, int maxFeatures, double ratio, double distance) {
		IJ.showStatus("Register: features of " + src.getTitle() + "...");
		double[] fs = new double[1], fr = new double[1];
		GrayF32 gs = Tools.gray(src.getProcessor(), detectSize, fs), gr = Tools.gray(ref.getProcessor(), detectSize, fr);
		DetectDescribePoint<GrayF32, TupleDesc_F64> dd = detector(sift, maxFeatures);
		List<Point2D_F64> ps = new ArrayList<>(), pr = new ArrayList<>();
		DogArray<TupleDesc_F64> ds = describe(dd, gs, fs[0], ps), dr;
		IJ.showStatus("Register: features of " + ref.getTitle() + "...");
		dr = describe(dd, gr, fr[0], pr);
		if (ps.size() < 4 || pr.size() < 4) {
			throw new IllegalArgumentException("Too few features (" + ps.size() + " and " + pr.size() + ").");
		}
		IJ.showStatus("Register: matching " + ps.size() + " and " + pr.size() + " features...");
		AssociateDescription<TupleDesc_F64> assoc = FactoryAssociation.greedy(new ConfigAssociateGreedy(true, ratio), FactoryAssociation.defaultScore(TupleDesc_F64.class));
		assoc.setSource(ds);
		assoc.setDestination(dr);
		assoc.associate();
		FastAccess<AssociatedIndex> matches = assoc.getMatches();
		List<AssociatedPair> pairs = new ArrayList<>();
		for (int i = 0; i < matches.size; i++) {
			AssociatedIndex a = matches.get(i);
			pairs.add(new AssociatedPair(ps.get(a.src), pr.get(a.dst)));
		}
		if (pairs.size() < 4) {
			throw new IllegalArgumentException("Too few matches (" + pairs.size() + "): are the images of the same scene?");
		}
		IJ.showStatus("Register: RANSAC of " + pairs.size() + " matches...");
		ModelMatcher<Homography2D_F64, AssociatedPair> ransac = FactoryMultiViewRobust.homographyRansac(new ConfigHomography(true), new ConfigRansac(5000, distance));
		if (!ransac.process(pairs)) {
			throw new IllegalArgumentException("No perspective transform agrees with the matches.");
		}
		List<AssociatedPair> in = new ArrayList<>();
		for (AssociatedPair p : ransac.getMatchSet()) {
			in.add(p.copy());
		}
		if (in.size() < 8) {
			throw new IllegalArgumentException("Only " + in.size() + " matches agree: are the images of the same scene?");
		}
		/* least squares of all matches that agree */
		Homography h = Rectifier.fromPoints(flatten(in, true), flatten(in, false));
		double se = 0;
		for (AssociatedPair p : in) {
			double[] q = h.apply(p.p1.x, p.p1.y);
			se += (q[0] - p.p2.x) * (q[0] - p.p2.x) + (q[1] - p.p2.y) * (q[1] - p.p2.y);
		}
		IJ.showStatus("");
		return new Match(h, pairs.size(), in.size(), Math.sqrt(se / in.size()), in);
	}

	private static double[] flatten(List<AssociatedPair> pairs, boolean first) {
		double[] r = new double[pairs.size() * 2];
		for (int i = 0; i < pairs.size(); i++) {
			Point2D_F64 p = first ? pairs.get(i).p1 : pairs.get(i).p2;
			r[2 * i] = p.x;
			r[2 * i + 1] = p.y;
		}
		return r;
	}

	private static DetectDescribePoint<GrayF32, TupleDesc_F64> detector(boolean sift, int maxFeatures) {
		if (sift) {
			ConfigCompleteSift c = new ConfigCompleteSift();
			c.detector.maxFeaturesAll = maxFeatures;
			return FactoryDetectDescribe.sift(c, GrayF32.class);
		}
		ConfigFastHessian c = new ConfigFastHessian();
		c.maxFeaturesAll = maxFeatures;
		return FactoryDetectDescribe.surfStable(c, null, null, GrayF32.class);
	}

	/* The features of an image; the positions in pixel coordinates of the full image */
	private static DogArray<TupleDesc_F64> describe(DetectDescribePoint<GrayF32, TupleDesc_F64> dd, GrayF32 g, double scale, List<Point2D_F64> points) {
		dd.detect(g);
		DogArray<TupleDesc_F64> desc = new DogArray<>(dd::createDescription);
		for (int i = 0; i < dd.getNumberOfFeatures(); i++) {
			Point2D_F64 p = dd.getLocation(i);
			points.add(new Point2D_F64((p.x + 0.5) / scale, (p.y + 0.5) / scale));
			desc.grow().setTo(dd.getDescription(i));
		}
		return desc;
	}

	/* The calibration and the properties of the reference (e.g. its georeference) */
	static void copyReference(ImagePlus ref, ImagePlus out) {
		out.setCalibration(ref.getCalibration().copy());
		java.util.Properties p = ref.getProperties();
		if (p != null) {
			for (Map.Entry<Object, Object> e : p.entrySet()) {
				if (e.getKey() instanceof String k && !"Info".equals(k) && !"Label".equals(k)) {
					out.setProperty(k, e.getValue());
				}
			}
		}
		String[] props = ref.getPropertiesAsArray();
		if (props != null) {
			for (int i = 0; i + 1 < props.length; i += 2) {
				if (!"Homography".equals(props[i])) {
					out.setProp(props[i], props[i + 1]);
				}
			}
		}
	}
}
