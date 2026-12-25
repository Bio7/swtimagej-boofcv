package boofcvswt;

import java.awt.Color;
import java.io.File;
import java.io.IOException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Locale;

import org.eclipse.swt.dnd.Clipboard;
import org.eclipse.swt.dnd.TextTransfer;
import org.eclipse.swt.dnd.Transfer;
import org.eclipse.swt.widgets.Display;

import boofcv.abst.fiducial.calib.ConfigGridDimen;
import boofcv.abst.geo.calibration.DetectSingleFiducialCalibration;
import boofcv.alg.geo.calibration.CalibrationObservation;
import boofcv.factory.fiducial.FactoryFiducialCalibration;
import boofcv.struct.geo.PointIndex2D_F64;
import boofcv.struct.image.GrayF32;
import ij.IJ;
import ij.ImagePlus;
import ij.gui.GenericDialog;
import ij.gui.Overlay;
import ij.gui.PointRoi;
import ij.io.SaveDialog;
import ij.measure.ResultsTable;
import ij.plugin.PlugIn;
import ij.process.ImageProcessor;

/**
 * Calibrates a camera from photos of a flat checkerboard (corners detected by BoofCV, Zhang's
 * method): the focal lengths, the principal point and the radial and tangential lens distortion.
 * The photos come from
 * the current stack or a folder; all must have the same size and show the whole checkerboard. The
 * calibration is saved in the YAML format of OpenCV, which "Undistort with Calibration" and other
 * programs read, and copied as text to the clipboard (e.g., to paste it into the lens fields of a
 * camera dialog).
 */
public class Calibrate_Lens implements PlugIn {

	static final String[] SOURCES = { "Current stack", "Folder of photos" };
	static final String[] DISTORTIONS = { "Radial k1, k2, k3 and tangential p1, p2", "Radial k1, k2 and tangential p1, p2", "Radial k1, k2", "Radial k1" };
	private static final String[] EXTENSIONS = { ".jpg", ".jpeg", ".tif", ".tiff", ".png", ".bmp" };

	private static int source = 1, distortion = 0, rows = 7, cols = 10, detectSize = 0;
	private static boolean showCorners = true, undistortFirst = true, save = true, copy = true;

	/** A photo of the checkerboard: its name and the detected corners (null: not found). */
	record View(String name, CalibrationObservation corners) {
	}

	@Override
	public void run(String arg) {
		ImagePlus current = ij.WindowManager.getCurrentImage();
		boolean stack = current != null && current.getStackSize() > 1;
		GenericDialog gd = new GenericDialog("Calibrate Lens from Checkerboard");
		gd.addMessage("Photos of a flat checkerboard from different directions and positions (10 to 20,\n"
				+ "tilted up to about 45 degrees, also near the image corners), all of the same size,\n" + "taken with the same focal length and focus.");
		gd.addChoice("Photos:", SOURCES, SOURCES[stack ? 0 : source]);
		gd.addNumericField("Squares in a row of the board:", cols, 0);
		gd.addNumericField("Squares in a column of the board:", rows, 0);
		gd.addChoice("Distortion:", DISTORTIONS, DISTORTIONS[distortion]);
		gd.addNumericField("Image size for the detection (0: full size):", detectSize, 0);
		gd.addCheckbox("Show the detected corners (current stack)", showCorners);
		gd.addCheckbox("Undistort the first photo", undistortFirst);
		gd.addCheckbox("Save the calibration (OpenCV YAML)", save);
		gd.addCheckbox("Copy the calibration to the clipboard", copy);
		gd.showDialog();
		if (gd.wasCanceled()) {
			return;
		}
		source = gd.getNextChoiceIndex();
		cols = (int) gd.getNextNumber();
		rows = (int) gd.getNextNumber();
		distortion = gd.getNextChoiceIndex();
		detectSize = (int) gd.getNextNumber();
		showCorners = gd.getNextBoolean();
		undistortFirst = gd.getNextBoolean();
		save = gd.getNextBoolean();
		copy = gd.getNextBoolean();
		if (cols < 3 || rows < 3 || cols > 100 || rows > 100) {
			IJ.error("Calibrate Lens", "The board needs at least 3 squares in a row and in a column.");
			return;
		}
		if (detectSize != 0 && detectSize < 400) {
			IJ.error("Calibrate Lens", "The image size for the detection must be 0 (the full size) or at least 400 pixels.");
			return;
		}
		Photos photos;
		if (source == 0) {
			if (current == null || current.getStackSize() < 3) {
				IJ.error("Calibrate Lens", "The current image must be a stack of at least 3 photos.");
				return;
			}
			photos = new StackPhotos(current);
		} else {
			String dir = IJ.getDirectory("Folder with the checkerboard photos");
			if (dir == null) {
				return;
			}
			File[] files = new File(dir).listFiles((d, n) -> {
				String l = n.toLowerCase(Locale.ROOT);
				return !n.startsWith(".") && Arrays.stream(EXTENSIONS).anyMatch(l::endsWith);
			});
			if (files == null || files.length < 3) {
				IJ.error("Calibrate Lens", "The folder needs at least 3 photos (JPEG, TIFF, PNG or BMP).");
				return;
			}
			Arrays.sort(files);
			photos = new FolderPhotos(files);
		}
		long t0 = System.currentTimeMillis();
		Result r;
		try {
			r = calibrate(photos, rows, cols, distortion, detectSize);
		} catch (IllegalArgumentException | IllegalStateException e) {
			IJ.showStatus("");
			IJ.showProgress(1.0);
			IJ.error("Calibrate Lens", e.getMessage());
			return;
		}
		report(r, System.currentTimeMillis() - t0);
		if (showCorners && source == 0) {
			current.setOverlay(overlay(r));
		}
		if (undistortFirst) {
			ImagePlus first = photos.first();
			if (first != null) {
				first.setTitle(r.views.get(0).name());
				r.calibration.undistortImage(first, true).show();
			}
		}
		String comment = "Camera calibration from " + r.used + " photos of a checkerboard (" + cols + " x " + rows + " squares), BoofCV (Zhang's method)\n"
				+ "Principal point: pixel coordinates with the center of the first pixel at 0 (OpenCV)";
		if (copy) {
			toClipboard(r.calibration.toYaml(comment));
			IJ.log("  The calibration is in the clipboard (OpenCV YAML).");
		}
		if (save) {
			SaveDialog sd = new SaveDialog("Save the calibration", "camera_calibration", ".yaml");
			if (sd.getFileName() != null) {
				Path file = Path.of(sd.getDirectory(), sd.getFileName());
				try {
					r.calibration.write(file, comment);
					IJ.log("Saved: " + file);
				} catch (IOException e) {
					IJ.error("Calibrate Lens", "The calibration could not be saved: " + e.getMessage());
				}
			}
		}
	}

	/* the text in the system clipboard (on the thread of the user interface) */
	static void toClipboard(String text) {
		Display display = Display.getDefault();
		display.syncExec(() -> {
			Clipboard cb = new Clipboard(display);
			try {
				cb.setContents(new Object[] { text }, new Transfer[] { TextTransfer.getInstance() });
			} finally {
				cb.dispose();
			}
		});
	}

	/* ---------------------------------------------------------------- photos */

	/** The photos to calibrate with, one at a time. */
	interface Photos {

		int size();

		String name(int i);

		/** The photo (null: not readable). */
		ImageProcessor get(int i);

		/** The first photo as an image (for the undistorted copy). */
		ImagePlus first();
	}

	record StackPhotos(ImagePlus imp) implements Photos {

		@Override
		public int size() {
			return imp.getStackSize();
		}

		@Override
		public String name(int i) {
			String label = imp.getStack().getShortSliceLabel(i + 1);
			return label != null && !label.isEmpty() ? label : "slice " + (i + 1);
		}

		@Override
		public ImageProcessor get(int i) {
			return imp.getStack().getProcessor(i + 1);
		}

		@Override
		public ImagePlus first() {
			return new ImagePlus(name(0), imp.getStack().getProcessor(1).duplicate());
		}
	}

	record FolderPhotos(File[] files) implements Photos {

		@Override
		public int size() {
			return files.length;
		}

		@Override
		public String name(int i) {
			return files[i].getName();
		}

		@Override
		public ImageProcessor get(int i) {
			ImagePlus imp = IJ.openImage(files[i].getPath());
			return imp == null ? null : imp.getProcessor();
		}

		@Override
		public ImagePlus first() {
			return IJ.openImage(files[0].getPath());
		}
	}

	/* ---------------------------------------------------------------- calibration */

	/**
	 * @param views      all photos (corners null where the board was not found)
	 * @param meanErrors the mean reprojection errors of the photos used (in the order of views)
	 * @param maxErrors  the largest reprojection errors of the photos used
	 * @param coverage   the share of the image covered by detected corners (0 to 1)
	 */
	record Result(Calibration calibration, List<View> views, double[] meanErrors, double[] maxErrors, int used, double coverage) {
	}

	/**
	 * Detects the checkerboard in each photo and calibrates the camera.
	 *
	 * @param detectSize the longer side of the reduced copy for the detection (0: the full size)
	 * @throws IllegalArgumentException if fewer than 3 photos show the board or the sizes differ
	 */
	static Result calibrate(Photos photos, int rows, int cols, int distortion, int detectSize) {
		DetectSingleFiducialCalibration detector = FactoryFiducialCalibration.chessboardX(null, new ConfigGridDimen(rows, cols, 1));
		List<View> views = new ArrayList<>();
		int w = -1, h = -1, n = photos.size();
		List<String> skipped = new ArrayList<>();
		for (int i = 0; i < n; i++) {
			IJ.showStatus("Calibrate Lens: checkerboard in photo " + (i + 1) + " of " + n);
			IJ.showProgress(i, n + 1);
			ImageProcessor ip = photos.get(i);
			if (ip == null) {
				skipped.add(photos.name(i) + " (not readable)");
				views.add(new View(photos.name(i), null));
				continue;
			}
			if (w < 0) {
				w = ip.getWidth();
				h = ip.getHeight();
			} else if (ip.getWidth() != w || ip.getHeight() != h) {
				skipped.add(photos.name(i) + " (" + ip.getWidth() + " x " + ip.getHeight() + " instead of " + w + " x " + h + ")");
				views.add(new View(photos.name(i), null));
				continue;
			}
			double[] scale = new double[1];
			GrayF32 gray = Tools.gray(ip, detectSize, scale);
			CalibrationObservation found = null;
			if (detector.process(gray)) {
				found = detector.getDetectedPoints().copy();
				/*
				 * The corners of the X-corner detector have the origin at the upper left corner of the image
				 * (measured: 0.5 pixels off the pixel center convention of OpenCV, which the calibration uses)
				 */
				for (PointIndex2D_F64 p : found.points) {
					p.p.x = p.p.x / scale[0] - 0.5;
					p.p.y = p.p.y / scale[0] - 0.5;
				}
			}
			views.add(new View(photos.name(i), found));
		}
		if (!skipped.isEmpty()) {
			IJ.log("Calibrate Lens: skipped " + String.join(", ", skipped));
		}
		List<View> used = views.stream().filter(v -> v.corners() != null).toList();
		if (used.size() < 3) {
			throw new IllegalArgumentException("The checkerboard (" + cols + " x " + rows + " squares) was found in " + used.size() + " of " + n
					+ " photos; at least 3 are needed.\nPlease check the numbers of squares (not of the inner corners) and that the whole board is visible.");
		}
		IJ.showStatus("Calibrate Lens: calibrating with " + used.size() + " photos...");
		PlanarCalibration.Result pc;
		try {
			/* the radial coefficients and the tangential distortion of the choices of DISTORTIONS */
			pc = PlanarCalibration.calibrate(detector.getLayout(), used.stream().map(View::corners).toList(), w, h, new int[] { 3, 2, 2, 1 }[distortion], distortion <= 1);
		} finally {
			IJ.showProgress(1.0);
			IJ.showStatus("");
		}
		return new Result(pc.calibration(), views, pc.meanErrors(), pc.maxErrors(), used.size(), coverage(used, w, h));
	}

	/* the share of the cells of a 8 x 6 grid over the image with detected corners */
	static double coverage(List<View> used, int w, int h) {
		boolean[] cells = new boolean[48];
		for (View v : used) {
			for (PointIndex2D_F64 p : v.corners().points) {
				int cx = (int) Math.min(7, Math.max(0, (p.p.x + 0.5) * 8 / w)), cy = (int) Math.min(5, Math.max(0, (p.p.y + 0.5) * 6 / h));
				cells[cy * 8 + cx] = true;
			}
		}
		int n = 0;
		for (boolean b : cells) {
			n += b ? 1 : 0;
		}
		return n / 48.0;
	}

	/* ---------------------------------------------------------------- output */

	private static void report(Result r, long ms) {
		Calibration c = r.calibration;
		double[] fov = c.fieldOfView();
		IJ.log(String.format(Locale.ROOT, "Calibrate Lens: checkerboard found in %d of %d photos, RMS reprojection error %.3f pixels (%.1f s)", r.used, r.views.size(), c.rms(),
				ms / 1000.0));
		IJ.log(String.format(Locale.ROOT, "  Image %d x %d, focal length fx %.3f, fy %.3f pixels, field of view %.1f x %.1f degrees", c.width(), c.height(), c.fx(), c.fy(), fov[0], fov[1]));
		IJ.log(String.format(Locale.ROOT, "  Principal point %.3f, %.3f (from the upper left image corner: %.3f, %.3f)", c.cx(), c.cy(), c.cx() + 0.5, c.cy() + 0.5));
		IJ.log(String.format(Locale.ROOT, "  Distortion k1 %s, k2 %s, k3 %s, p1 %s, p2 %s (largest displacement at the border %.1f pixels)", g(c.k1()), g(c.k2()), g(c.k3()), g(c.p1()),
				g(c.p2()), c.maxDistortion()));
		ResultsTable rt = new ResultsTable();
		double[] means = r.meanErrors.clone();
		Arrays.sort(means);
		double median = means.length == 0 ? 0 : means[means.length / 2];
		int e = 0;
		List<String> suspicious = new ArrayList<>();
		for (View v : r.views) {
			rt.incrementCounter();
			rt.addValue("Photo", v.name());
			if (v.corners() == null) {
				rt.addValue("Corners", 0);
				rt.addValue("Mean error", Double.NaN);
				rt.addValue("Max error", Double.NaN);
				continue;
			}
			double mean = r.meanErrors[e], max = r.maxErrors[e++];
			rt.addValue("Corners", v.corners().size());
			rt.addValue("Mean error", mean);
			rt.addValue("Max error", max);
			if (mean > Math.max(3 * median, 0.5)) {
				suspicious.add(v.name());
			}
		}
		rt.show("Lens calibration");
		if (!suspicious.isEmpty()) {
			IJ.log("  Much larger errors than the other photos (blurred or a bent board?): " + String.join(", ", suspicious) + ". Removing them may improve the calibration.");
		}
		IJ.log(String.format(Locale.ROOT, "  The corners cover %.0f %% of the image (cells of an 8 x 6 grid)%s", r.coverage * 100,
				r.coverage < 0.75 ? ": photos with the board near the image edges and corners would improve the distortion there" : ""));
	}

	/* the detected corners on the slices of the stack */
	private static Overlay overlay(Result r) {
		Overlay o = new Overlay();
		for (int i = 0; i < r.views.size(); i++) {
			CalibrationObservation c = r.views.get(i).corners();
			if (c == null) {
				continue;
			}
			float[] x = new float[c.size()], y = new float[c.size()];
			for (int j = 0; j < c.size(); j++) {
				x[j] = (float) (c.get(j).p.x + 0.5);
				y[j] = (float) (c.get(j).p.y + 0.5);
			}
			PointRoi p = new PointRoi(x, y, x.length);
			p.setStrokeColor(Color.yellow);
			p.setPosition(i + 1);
			o.add(p);
		}
		return o;
	}

	private static String g(double v) {
		return String.format(Locale.ROOT, "%.6g", v);
	}
}
