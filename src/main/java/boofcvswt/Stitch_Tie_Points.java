package boofcvswt;

import java.awt.Color;
import java.util.ArrayList;
import java.util.List;
import java.util.Locale;

import boofcv.struct.geo.AssociatedPair;
import ij.IJ;
import ij.ImagePlus;
import ij.WindowManager;
import ij.gui.GenericDialog;
import ij.gui.Overlay;
import ij.gui.PointRoi;
import ij.gui.Roi;
import ij.plugin.PlugIn;
import ij.process.FloatPolygon;

/**
 * Tie points for Stitch Images: the point selections of two overlapping images (the same places in
 * the same order) are stored in the first image (property "Stitching tie points", saved with a
 * TIFF) and shown as overlays. Stitch Images uses them as matches with a higher weight; they also
 * connect images without matching features (1 point: a shift, 2: a shift, rotation and scale, 3:
 * an affine transform, 4 and more: a perspective transform).
 */
public class Stitch_Tie_Points implements PlugIn {

	static final String[] ACTIONS = { "Add the point selections as tie points", "Remove the tie points of the two images", "Show the tie points" };
	static final String OVERLAY = "stitching tie points";

	private static int action = 0;

	@Override
	public void run(String arg) {
		int[] ids = WindowManager.getIDList();
		if (ids == null || ids.length < 2) {
			IJ.error("Tie Points", "This needs two open images with point selections at the same places.");
			return;
		}
		String[] titles = new String[ids.length];
		for (int i = 0; i < ids.length; i++) {
			titles[i] = WindowManager.getImage(ids[i]).getTitle();
		}
		ImagePlus current = WindowManager.getCurrentImage();
		String first = current != null ? current.getTitle() : titles[0];
		/* The second: the other image with a point selection, else the next one */
		String second = null;
		for (int i = titles.length - 1; i >= 0; i--) {
			ImagePlus imp = WindowManager.getImage(ids[i]);
			if (!titles[i].equals(first) && (second == null || imp.getRoi() instanceof PointRoi)) {
				second = titles[i];
				if (imp.getRoi() instanceof PointRoi) {
					break;
				}
			}
		}
		GenericDialog gd = new GenericDialog("Add Tie Points for Stitching");
		gd.addChoice("First image:", titles, first);
		gd.addChoice("Second image:", titles, second);
		gd.addChoice("Action:", ACTIONS, ACTIONS[action]);
		gd.addMessage("Set a point selection (multi-point tool) in each image at the same places,\nin the same order (point 1 in both images is the same place).");
		gd.showDialog();
		if (gd.wasCanceled()) {
			return;
		}
		ImagePlus a = WindowManager.getImage(ids[gd.getNextChoiceIndex()]);
		ImagePlus b = WindowManager.getImage(ids[gd.getNextChoiceIndex()]);
		action = gd.getNextChoiceIndex();
		if (a == b) {
			IJ.error("Tie Points", "Please choose two different images.");
			return;
		}
		switch (action) {
		case 0 -> {
			Roi ra = a.getRoi(), rb = b.getRoi();
			if (!(ra instanceof PointRoi) || !(rb instanceof PointRoi)) {
				IJ.error("Tie Points", "Both images need a point selection (multi-point tool).");
				return;
			}
			FloatPolygon pa = ra.getFloatPolygon(), pb = rb.getFloatPolygon();
			if (pa.npoints != pb.npoints) {
				IJ.error("Tie Points", "The point selections have " + pa.npoints + " and " + pb.npoints + " points: please set the same places in the same order.");
				return;
			}
			List<AssociatedPair> p = new ArrayList<>();
			for (int i = 0; i < pa.npoints; i++) {
				p.add(new AssociatedPair(pa.xpoints[i], pa.ypoints[i], pb.xpoints[i], pb.ypoints[i]));
			}
			add(a, b, p);
			a.deleteRoi();
			b.deleteRoi();
			IJ.showStatus(String.format(Locale.ROOT, "%d tie point(s) added, %d between %s and %s", p.size(), count(a, b), a.getTitle(), b.getTitle()));
		}
		case 1 -> {
			remove(a, b);
			remove(b, a);
			IJ.showStatus("Tie points of " + a.getTitle() + " and " + b.getTitle() + " removed");
		}
		default -> IJ.showStatus(count(a, b) + " tie point(s) between " + a.getTitle() + " and " + b.getTitle());
		}
		show(a);
		show(b);
	}

	/** Adds tie points (pairs: point of a, point of b) to image a. */
	static void add(ImagePlus a, ImagePlus b, List<AssociatedPair> pairs) {
		StringBuilder s = new StringBuilder(a.getProp(Stitcher.TIE_POINTS) == null ? "" : a.getProp(Stitcher.TIE_POINTS));
		for (AssociatedPair p : pairs) {
			if (s.length() > 0 && s.charAt(s.length() - 1) != '\n') {
				s.append('\n');
			}
			s.append(b.getTitle()).append(String.format(Locale.ROOT, "\t%.3f\t%.3f\t%.3f\t%.3f", p.p1.x, p.p1.y, p.p2.x, p.p2.y));
		}
		a.setProp(Stitcher.TIE_POINTS, s.toString());
	}

	private static void remove(ImagePlus a, ImagePlus b) {
		String text = a.getProp(Stitcher.TIE_POINTS);
		if (text == null) {
			return;
		}
		StringBuilder s = new StringBuilder();
		for (String line : text.split("\\R")) {
			if (!line.isBlank() && !line.startsWith(b.getTitle() + "\t")) {
				s.append(s.length() > 0 ? "\n" : "").append(line);
			}
		}
		a.setProp(Stitcher.TIE_POINTS, s.length() > 0 ? s.toString() : null);
	}

	private static int count(ImagePlus a, ImagePlus b) {
		return Stitcher.tiePoints(a, b).size() + Stitcher.tiePoints(b, a).size();
	}

	/* All tie points of an image as an overlay (yellow, numbered per partner) */
	static void show(ImagePlus imp) {
		Overlay ov = imp.getOverlay() == null ? new Overlay() : imp.getOverlay();
		for (int i = ov.size() - 1; i >= 0; i--) {
			if (OVERLAY.equals(ov.get(i).getName())) {
				ov.remove(i);
			}
		}
		List<float[]> pts = new ArrayList<>();
		int[] ids = WindowManager.getIDList();
		String own = imp.getProp(Stitcher.TIE_POINTS);
		if (own != null) {
			for (String line : own.split("\\R")) {
				String[] f = line.split("\t");
				if (f.length == 5) {
					pts.add(new float[] { Float.parseFloat(f[1]), Float.parseFloat(f[2]) });
				}
			}
		}
		if (ids != null) {
			for (int id : ids) {
				ImagePlus o = WindowManager.getImage(id);
				if (o != null && o != imp) {
					for (AssociatedPair p : Stitcher.tiePoints(o, imp)) {
						pts.add(new float[] { (float) p.p2.x, (float) p.p2.y });
					}
				}
			}
		}
		if (!pts.isEmpty()) {
			float[] x = new float[pts.size()], y = new float[pts.size()];
			for (int i = 0; i < x.length; i++) {
				x[i] = pts.get(i)[0];
				y[i] = pts.get(i)[1];
			}
			PointRoi r = new PointRoi(x, y);
			r.setName(OVERLAY);
			r.setStrokeColor(Color.yellow);
			r.setPointType(PointRoi.CROSSHAIR);
			r.setSize(3);
			ov.add(r);
		}
		imp.setOverlay(ov.size() > 0 ? ov : null);
	}
}
