package boofcvswt;

import java.awt.Color;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;

import boofcv.struct.image.GrayF32;
import ij.ImagePlus;
import ij.gui.Line;
import ij.gui.Overlay;
import ij.gui.Roi;
import ij.plugin.frame.RoiManager;
import ij.process.ColorProcessor;
import ij.process.FloatPolygon;
import ij.process.ImageProcessor;

/** Helpers shared by the plugins. */
final class Tools {

	private Tools() {
	}

	/**
	 * The straight line segments {x1, y1, x2, y2} of the selection and of the ROI Manager: straight
	 * lines, and the segments of segmented lines. Duplicates (the selection is often also in the ROI
	 * Manager) are left out.
	 */
	static List<double[]> segments(ImagePlus imp) {
		List<Roi> rois = new ArrayList<>();
		if (imp.getRoi() != null) {
			rois.add(imp.getRoi());
		}
		RoiManager rm = RoiManager.getInstance();
		if (rm != null) {
			for (Roi r : rm.getRoisAsArray()) {
				rois.add(r);
			}
		}
		List<double[]> segs = new ArrayList<>();
		for (Roi r : rois) {
			if (r.getType() == Roi.LINE && r instanceof Line l) {
				add(segs, new double[] { l.x1d, l.y1d, l.x2d, l.y2d });
			} else if (r.getType() == Roi.POLYLINE) {
				FloatPolygon p = r.getFloatPolygon();
				for (int i = 0; i + 1 < p.npoints; i++) {
					add(segs, new double[] { p.xpoints[i], p.ypoints[i], p.xpoints[i + 1], p.ypoints[i + 1] });
				}
			}
		}
		return segs;
	}

	/**
	 * The lines of the selection and of the ROI Manager as point lists {x, y} (pixel coordinates
	 * with the origin at the upper left corner of the image): segmented and freehand lines with
	 * their points, straight lines with their two end points. Duplicates are left out.
	 */
	static List<double[][]> polylines(ImagePlus imp) {
		List<Roi> rois = new ArrayList<>();
		if (imp.getRoi() != null) {
			rois.add(imp.getRoi());
		}
		RoiManager rm = RoiManager.getInstance();
		if (rm != null) {
			for (Roi r : rm.getRoisAsArray()) {
				rois.add(r);
			}
		}
		List<double[][]> out = new ArrayList<>();
		for (Roi r : rois) {
			double[][] pts;
			if (r.getType() == Roi.LINE && r instanceof Line l) {
				pts = new double[][] { { l.x1d, l.y1d }, { l.x2d, l.y2d } };
			} else if (r.getType() == Roi.POLYLINE || r.getType() == Roi.FREELINE) {
				FloatPolygon p = r.getFloatPolygon();
				pts = new double[p.npoints][];
				for (int i = 0; i < p.npoints; i++) {
					pts[i] = new double[] { p.xpoints[i], p.ypoints[i] };
				}
			} else {
				continue;
			}
			boolean dup = false;
			for (double[][] o : out) {
				dup |= Arrays.deepEquals(o, pts);
			}
			if (!dup) {
				out.add(pts);
			}
		}
		return out;
	}

	private static void add(List<double[]> segs, double[] seg) {
		if (Rectifier.length(seg) < 1) {
			return;
		}
		for (double[] o : segs) {
			boolean same = Math.abs(o[0] - seg[0]) + Math.abs(o[1] - seg[1]) + Math.abs(o[2] - seg[2]) + Math.abs(o[3] - seg[3]) < 1e-6;
			boolean reversed = Math.abs(o[0] - seg[2]) + Math.abs(o[1] - seg[3]) + Math.abs(o[2] - seg[0]) + Math.abs(o[3] - seg[1]) < 1e-6;
			if (same || reversed) {
				return;
			}
		}
		segs.add(seg);
	}

	/** The segments transformed, as an overlay (e.g. to check the result). */
	static Overlay overlay(List<double[]> segs, Homography h, Color color) {
		Overlay o = new Overlay();
		for (double[] seg : segs) {
			double[] a = h == null ? new double[] { seg[0], seg[1] } : h.apply(seg[0], seg[1]);
			double[] b = h == null ? new double[] { seg[2], seg[3] } : h.apply(seg[2], seg[3]);
			Line l = new Line(a[0], a[1], b[0], b[1]);
			l.setStrokeColor(color);
			l.setStrokeWidth(2);
			o.add(l);
		}
		return o;
	}

	/**
	 * The current plane as a BoofCV gray image (RGB: the luminance), reduced so that its longer side
	 * has at most {@code maxSize} pixels (0: the full size).
	 *
	 * @param scale receives the factor of the reduced image (reduced = scale * full)
	 */
	static GrayF32 gray(ImageProcessor ip, int maxSize, double[] scale) {
		ImageProcessor fp = ip instanceof ColorProcessor ? ((ColorProcessor) ip).getBrightness() : ip;
		fp = fp.convertToFloat();
		double f = maxSize > 0 ? Math.min(1, (double) maxSize / Math.max(ip.getWidth(), ip.getHeight())) : 1;
		if (f < 1) {
			fp.setInterpolationMethod(ImageProcessor.BILINEAR);
			fp = fp.resize((int) Math.round(ip.getWidth() * f), (int) Math.round(ip.getHeight() * f), true);
			f = (double) fp.getWidth() / ip.getWidth();
		}
		scale[0] = f;
		float[] px = (float[]) fp.getPixels();
		/* to 0..255 (the thresholds of BoofCV are for this range) */
		float min = Float.MAX_VALUE, max = -Float.MAX_VALUE;
		for (float v : px) {
			if (Float.isFinite(v)) {
				min = Math.min(min, v);
				max = Math.max(max, v);
			}
		}
		float k = max > min ? 255f / (max - min) : 1;
		GrayF32 g = new GrayF32(fp.getWidth(), fp.getHeight());
		for (int i = 0; i < px.length; i++) {
			g.data[i] = Float.isFinite(px[i]) ? (px[i] - min) * k : 0;
		}
		return g;
	}

	static String title(ImagePlus imp, String suffix) {
		String t = imp.getShortTitle();
		return (t == null || t.isEmpty() ? "image" : t) + suffix;
	}
}
