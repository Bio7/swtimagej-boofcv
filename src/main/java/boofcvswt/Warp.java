package boofcvswt;

import java.util.stream.IntStream;

import ij.CompositeImage;
import ij.ImagePlus;
import ij.ImageStack;
import ij.process.ByteProcessor;
import ij.process.ColorProcessor;
import ij.process.FloatProcessor;
import ij.process.ImageProcessor;
import ij.process.LUT;
import ij.process.ShortProcessor;

/**
 * Projects an image (all slices, all types) with a homography or another mapping into a new image.
 * Pixels outside the source are 0 (NaN in 32-bit images).
 */
public final class Warp {

	public static final String[] INTERPOLATIONS = { "Bilinear", "Nearest neighbor" };

	private Warp() {
	}

	/**
	 * @param toOutput the transform of the source pixel coordinates to the output pixel coordinates
	 * @param bilinear bilinear interpolation, else the nearest neighbor
	 */
	public static ImagePlus apply(ImagePlus src, Homography toOutput, int width, int height, boolean bilinear, String title) {
		Homography inv = toOutput.inverse();
		/* the side of the vanishing line where the source is (the sign of w at its center) */
		double[] c = toOutput.apply(src.getWidth() / 2.0, src.getHeight() / 2.0);
		double side = Math.signum(inv.w(c[0], c[1]));
		double[] m = inv.m;
		return apply(src, (u, v, p) -> {
			double ww = m[6] * u + m[7] * v + m[8];
			p[0] = (m[0] * u + m[1] * v + m[2]) / ww;
			p[1] = (m[3] * u + m[4] * v + m[5]) / ww;
			return ww * side > 0;
		}, width, height, bilinear, title);
	}

	/**
	 * The source position of an output position (both in pixel coordinates with the origin at
	 * the upper left corner of the image, the first pixel center at 0.5).
	 */
	@FunctionalInterface
	public interface Mapping {

		/** @return false if the output position has no source */
		boolean source(double u, double v, double[] p);
	}

	/** Resamples all slices: each output pixel takes the value at its source position. */
	public static ImagePlus apply(ImagePlus src, Mapping map, int width, int height, boolean bilinear, String title) {
		ImageStack in = src.getStack();
		ImageStack out = new ImageStack(width, height);
		int n = in.getSize();
		/* indexed colors (8-bit with a color table, e.g. a palette PNG): interpolated as RGB, not as indexes */
		ImageProcessor first = src.getProcessor();
		boolean indexed = bilinear && !src.isComposite() && first instanceof ByteProcessor && first.isColorLut() && !first.isPseudoColorLut();
		for (int s = 1; s <= n; s++) {
			ImageProcessor ip = in.getProcessor(s);
			out.addSlice(in.getSliceLabel(s), warp(indexed ? ip.convertToRGB() : ip, map, width, height, bilinear));
			if (n > 1) {
				ij.IJ.showProgress(s, n);
			}
		}
		ImagePlus imp = src.createImagePlus();
		imp.setTitle(title);
		imp.setStack(out, src.getNChannels(), src.getNSlices(), src.getNFrames());
		if (src.isComposite() && src.getNChannels() > 1) {
			CompositeImage ci = new CompositeImage(imp, ((CompositeImage) src).getMode());
			ci.setLuts(((CompositeImage) src).getLuts());
			imp = ci;
		} else if (!indexed) {
			ImageProcessor ip = src.getProcessor();
			LUT lut = ip.getLut();
			if (lut != null && !(ip instanceof ColorProcessor)) {
				imp.getProcessor().setLut(lut);
			}
			imp.setDisplayRange(ip.getMin(), ip.getMax());
		}
		return imp;
	}

	static ImageProcessor warp(ImageProcessor ip, Mapping map, int width, int height, boolean bilinear) {
		int w = ip.getWidth(), h = ip.getHeight();
		Object pixels = ip.getPixels();
		ImageProcessor out;
		Object dst;
		if (ip instanceof ByteProcessor) {
			out = new ByteProcessor(width, height);
		} else if (ip instanceof ShortProcessor) {
			out = new ShortProcessor(width, height);
		} else if (ip instanceof FloatProcessor) {
			out = new FloatProcessor(width, height);
		} else {
			out = new ColorProcessor(width, height);
		}
		dst = out.getPixels();
		IntStream.range(0, height).parallel().forEach(y -> {
			double v = y + 0.5;
			double[] p = new double[2];
			for (int x = 0; x < width; x++) {
				boolean valid = map.source(x + 0.5, v, p);
				/* index coordinates of the source (pixel centers at integers) */
				double sx = p[0] - 0.5, sy = p[1] - 0.5;
				int i = y * width + x;
				boolean inside = valid && sx >= -0.5 && sy >= -0.5 && sx <= w - 0.5 && sy <= h - 0.5;
				if (pixels instanceof byte[] b) {
					((byte[]) dst)[i] = inside ? (byte) Math.min(255, (int) (sample(b, w, h, sx, sy, bilinear) + 0.5)) : 0;
				} else if (pixels instanceof short[] sh) {
					((short[]) dst)[i] = inside ? (short) Math.min(65535, (int) (sample(sh, w, h, sx, sy, bilinear) + 0.5)) : 0;
				} else if (pixels instanceof float[] f) {
					((float[]) dst)[i] = inside ? (float) sample(f, w, h, sx, sy, bilinear) : Float.NaN;
				} else {
					((int[]) dst)[i] = inside ? sampleRgb((int[]) pixels, w, h, sx, sy, bilinear) : 0;
				}
			}
		});
		return out;
	}

	private static double value(Object a, int i) {
		if (a instanceof byte[] b) {
			return b[i] & 0xff;
		}
		if (a instanceof short[] s) {
			return s[i] & 0xffff;
		}
		return ((float[]) a)[i];
	}

	private static double sample(Object a, int w, int h, double x, double y, boolean bilinear) {
		if (!bilinear) {
			int ix = Math.min(w - 1, Math.max(0, (int) Math.round(x))), iy = Math.min(h - 1, Math.max(0, (int) Math.round(y)));
			return value(a, iy * w + ix);
		}
		x = Math.min(w - 1, Math.max(0, x));
		y = Math.min(h - 1, Math.max(0, y));
		int x0 = Math.min((int) x, w - 2 < 0 ? 0 : w - 2), y0 = Math.min((int) y, h - 2 < 0 ? 0 : h - 2);
		int x1 = Math.min(x0 + 1, w - 1), y1 = Math.min(y0 + 1, h - 1);
		double fx = x - x0, fy = y - y0;
		double top = value(a, y0 * w + x0) * (1 - fx) + value(a, y0 * w + x1) * fx;
		double bottom = value(a, y1 * w + x0) * (1 - fx) + value(a, y1 * w + x1) * fx;
		return top * (1 - fy) + bottom * fy;
	}

	private static int sampleRgb(int[] a, int w, int h, double x, double y, boolean bilinear) {
		if (!bilinear) {
			int ix = Math.min(w - 1, Math.max(0, (int) Math.round(x))), iy = Math.min(h - 1, Math.max(0, (int) Math.round(y)));
			return a[iy * w + ix];
		}
		x = Math.min(w - 1, Math.max(0, x));
		y = Math.min(h - 1, Math.max(0, y));
		int x0 = Math.min((int) x, Math.max(0, w - 2)), y0 = Math.min((int) y, Math.max(0, h - 2));
		int x1 = Math.min(x0 + 1, w - 1), y1 = Math.min(y0 + 1, h - 1);
		double fx = x - x0, fy = y - y0;
		int p00 = a[y0 * w + x0], p01 = a[y0 * w + x1], p10 = a[y1 * w + x0], p11 = a[y1 * w + x1];
		int rgb = 0;
		for (int shift = 16; shift >= 0; shift -= 8) {
			double top = (p00 >> shift & 0xff) * (1 - fx) + (p01 >> shift & 0xff) * fx;
			double bottom = (p10 >> shift & 0xff) * (1 - fx) + (p11 >> shift & 0xff) * fx;
			rgb |= Math.min(255, (int) (top * (1 - fy) + bottom * fy + 0.5)) << shift;
		}
		return rgb;
	}
}
