package boofcvswt;

import java.io.IOException;
import java.nio.file.Path;

import ij.IJ;
import ij.ImagePlus;
import ij.gui.GenericDialog;
import ij.io.OpenDialog;
import ij.plugin.PlugIn;

/**
 * Removes the lens distortion of the current image (all slices) with a camera calibration in the
 * YAML format of OpenCV (e.g., from "Calibrate Lens from Checkerboard"). The image keeps its size
 * and principal point; an image of another size with the same aspect ratio as the calibration
 * images (e.g., a reduced copy) is corrected with the scaled calibration.
 */
public class Undistort_Lens implements PlugIn {

	private static String file = "";
	private static int interpolation = 0;

	@Override
	public void run(String arg) {
		ImagePlus imp = IJ.getImage();
		OpenDialog od = new OpenDialog("Camera calibration (OpenCV YAML)", file.isEmpty() ? null : Path.of(file).getParent().toString(), file.isEmpty() ? null : Path.of(file).getFileName().toString());
		if (od.getFileName() == null) {
			return;
		}
		Path path = Path.of(od.getDirectory(), od.getFileName());
		Calibration c;
		try {
			c = Calibration.read(path);
		} catch (IOException | RuntimeException e) {
			IJ.error("Undistort with Calibration", e.getMessage());
			return;
		}
		file = path.toString();
		GenericDialog gd = new GenericDialog("Undistort with Calibration");
		gd.addMessage(path.getFileName() + ":\n" + c);
		gd.addChoice("Interpolation:", Warp.INTERPOLATIONS, Warp.INTERPOLATIONS[interpolation]);
		gd.showDialog();
		if (gd.wasCanceled()) {
			return;
		}
		interpolation = gd.getNextChoiceIndex();
		try {
			ImagePlus out = c.undistortImage(imp, interpolation == 0);
			out.setCalibration(imp.getCalibration().copy());
			out.show();
		} catch (IllegalArgumentException e) {
			IJ.error("Undistort with Calibration", e.getMessage());
		}
	}
}
