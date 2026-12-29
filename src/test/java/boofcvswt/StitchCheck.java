package boofcvswt;

import java.util.ArrayList;
import java.util.List;
import java.util.Locale;
import java.util.Random;

import boofcv.struct.geo.AssociatedPair;
import ij.ImagePlus;
import ij.ImageStack;
import ij.process.ColorProcessor;
import ij.process.FloatProcessor;

/**
 * Checks of Stitch Images with photos of a synthetic texture in a 2 x 4 grid, each with a known
 * perspective transform and brightness: the estimated transforms are compared with the true ones
 * (features with and without the adjustment, tie points only, an image without features joined by
 * tie points, stacks).
 */
public class StitchCheck {

	static final int BW = 3000, BH = 1800, PW = 900, PH = 700;

	public static void main(String[] args) {
		ColorProcessor base = texture(new Random(1));
		List<Homography> truth = new ArrayList<>();
		List<ImagePlus> photos = new ArrayList<>();
		Random r = new Random(4);
		int k = 0;
		for (int row = 0; row < 2; row++) {
			for (int col = 0; col < 4; col++) {
				double cx = 450 + col * 680 + r.nextGaussian() * 20, cy = 420 + row * 560 + r.nextGaussian() * 20;
				double a = r.nextGaussian() * 0.06, s = 1 + r.nextGaussian() * 0.04, px = r.nextGaussian() * 1e-4, py = r.nextGaussian() * 1e-4;
				/* photo pixel to base pixel: rotation, scale, perspective about the photo centre */
				Homography t = Homography.translation(cx, cy).times(new Homography(s * Math.cos(a), -s * Math.sin(a), 0, s * Math.sin(a), s * Math.cos(a), 0, px, py, 1))
						.times(Homography.translation(-PW / 2.0, -PH / 2.0));
				truth.add(t);
				double gain = 0.85 + 0.3 * r.nextDouble();
				photos.add(photo(base, t, gain, "photo" + (k++), 1));
			}
		}
		int fails = 0;
		Stitcher.Options feat = new Stitcher.Options(true, true, 1600, 3000, 0.8, 3, 0, Stitcher.PERSPECTIVE, false, false, Stitcher.FEATHER, true, 50, true, 8);
		fails += check("SIFT, no adjustment", photos, truth, feat, 2.0);
		Stitcher.Options adj = new Stitcher.Options(true, true, 1600, 3000, 0.8, 3, 0, Stitcher.PERSPECTIVE, false, true, Stitcher.FEATHER, true, 50, true, 8);
		fails += check("SIFT, adjusted", photos, truth, adj, 1.5);
		Stitcher.Options surf = new Stitcher.Options(true, false, 1600, 3000, 0.8, 3, 0, Stitcher.PERSPECTIVE, false, true, Stitcher.CENTRE, false, 50, true, 8);
		fails += check("SURF, adjusted, seams", photos, truth, surf, 2.0);

		/* Tie points only: 10 points in each overlap of the grid (0.3 pixel noise) */
		for (int i = 0; i < photos.size(); i++) {
			for (int j = i + 1; j < photos.size(); j++) {
				List<AssociatedPair> tp = ties(truth.get(i), truth.get(j), r, 10);
				if (tp.size() >= 10) {
					Stitch_Tie_Points.add(photos.get(i), photos.get(j), tp);
				}
			}
		}
		Stitcher.Options tie = new Stitcher.Options(false, true, 1600, 3000, 0.8, 3, 0, Stitcher.PERSPECTIVE, true, true, Stitcher.FEATHER, true, 50, true, 8);
		/* a perspective transform of tie points alone in narrow overlaps is only weakly defined: more points help */
		fails += check("tie points only, perspective", photos, truth, tie, 8.0);

		/* An image without features (blurred, flat): joined by its tie points */
		List<ImagePlus> mixed = new ArrayList<>(photos);
		ImagePlus flat = photo(base, truth.get(5), 1, "photo5", 1);
		flat.getProcessor().blurGaussian(25);
		flat.setProp(Stitcher.TIE_POINTS, photos.get(5).getProp(Stitcher.TIE_POINTS));
		mixed.set(5, flat);
		for (ImagePlus p : mixed) {
			if (p != flat) {
				/* only the tie points of photo5 stay */
				String own = p.getProp(Stitcher.TIE_POINTS);
				if (own != null) {
					StringBuilder s = new StringBuilder();
					for (String line : own.split("\\R")) {
						if (line.startsWith("photo5\t")) {
							s.append(s.length() > 0 ? "\n" : "").append(line);
						}
					}
					p.setProp(Stitcher.TIE_POINTS, s.length() > 0 ? s.toString() : null);
				}
			}
		}
		String own5 = flat.getProp(Stitcher.TIE_POINTS);
		Stitcher.Options both = new Stitcher.Options(true, true, 1600, 3000, 0.8, 3, 0, Stitcher.PERSPECTIVE, true, true, Stitcher.FEATHER, true, 50, true, 8);
		fails += check("SIFT + tie points (photo5 without features, " + (own5 == null ? 0 : own5.split("\\R").length) + " own tie points)", mixed, truth, both, 3.0);
		Stitcher.Options noTie = new Stitcher.Options(true, true, 1600, 3000, 0.8, 3, 0, Stitcher.PERSPECTIVE, false, true, Stitcher.FEATHER, true, 50, true, 8);
		Stitcher.Result nt = Stitcher.stitch(mixed, noTie, s -> {
		});
		System.out.println("  without the tie points photo5 placed: " + nt.views().get(5).placed + " (" + nt.views().get(5).message + ")");

		/* Stacks of 3 planes */
		List<ImagePlus> stacks = new ArrayList<>();
		for (int i = 0; i < photos.size(); i++) {
			stacks.add(photo(base, truth.get(i), 1, "stack" + i, 3));
		}
		Stitcher.Result sr = Stitcher.stitch(stacks, adj, s -> {
		});
		System.out.println("== stacks: " + sr.imp().getWidth() + " x " + sr.imp().getHeight() + ", " + sr.imp().getStackSize() + " planes, " + sr.imp().getBitDepth() + "-bit");
		fails += sr.imp().getStackSize() == 3 ? 0 : 1;
		/* Scanned tiles: shifts only (3 x 2 grid), features and tie points with the shift model */
		List<Homography> tt = new ArrayList<>();
		List<ImagePlus> tiles = new ArrayList<>();
		for (int i = 0; i < 6; i++) {
			Homography t = Homography.translation(100 + (i % 3) * 760 + r.nextGaussian() * 8, 100 + (i / 3) * 600 + r.nextGaussian() * 8);
			tt.add(t);
			tiles.add(photo(base, t, 1, "tile" + i, 1));
		}
		Stitcher.Options shift = new Stitcher.Options(true, true, 1600, 3000, 0.8, 3, 0, Stitcher.SHIFT, false, true, Stitcher.FEATHER, false, 100, true, 8);
		fails += check("tiles, SIFT, shift model", tiles, tt, shift, 0.3);
		for (int i = 0; i < tiles.size(); i++) {
			for (int j = i + 1; j < tiles.size(); j++) {
				List<AssociatedPair> tp = ties(tt.get(i), tt.get(j), r, 4);
				if (tp.size() >= 4) {
					Stitch_Tie_Points.add(tiles.get(i), tiles.get(j), tp);
				}
			}
		}
		Stitcher.Options shiftTies = new Stitcher.Options(false, true, 1600, 3000, 0.8, 3, 0, Stitcher.SHIFT, true, true, Stitcher.FEATHER, false, 100, true, 8);
		fails += check("tiles, 4 tie points per overlap, shift model", tiles, tt, shiftTies, 0.6);
		Stitcher.Options simTies = new Stitcher.Options(false, true, 1600, 3000, 0.8, 3, 0, Stitcher.SIMILARITY, true, true, Stitcher.FEATHER, false, 100, true, 8);
		fails += check("tiles, 4 tie points per overlap, rotation and scale model", tiles, tt, simTies, 2.0);
		System.out.println(fails == 0 ? "ALL CHECKS PASSED" : fails + " CHECK(S) FAILED");
		System.exit(fails);
	}

	static {
		Thread.setDefaultUncaughtExceptionHandler((t, e) -> {
			e.printStackTrace();
			System.exit(2);
		});
	}

	static int check(String name, List<ImagePlus> photos, List<Homography> truth, Stitcher.Options o, double limit) {
		long t0 = System.nanoTime();
		Stitcher.Result r = Stitcher.stitch(photos, o, s -> {
		});
		int ref = r.reference();
		Homography refInv = truth.get(ref).inverse();
		double max = 0, corner = 0;
		int placed = 0;
		for (int i = 0; i < photos.size(); i++) {
			Stitcher.View v = r.views().get(i);
			if (!v.placed) {
				continue;
			}
			placed++;
			/* pixel centres: index coordinates are 0.5 less than the continuous ones of the truth */
			Homography t = Homography.translation(-0.5, -0.5).times(refInv).times(truth.get(i)).times(Homography.translation(0.5, 0.5));
			for (int gy = 0; gy <= 20; gy++) {
				for (int gx = 0; gx <= 20; gx++) {
					double x = gx * (PW - 1) / 20.0, y = gy * (PH - 1) / 20.0;
					double[] e = v.toRef.apply(x, y), w = t.apply(x, y);
					double d = Math.hypot(e[0] - w[0], e[1] - w[1]);
					if ((gx == 0 || gx == 20) && (gy == 0 || gy == 20)) {
						corner = Math.max(corner, d);
					}
					if (inOther(truth, i, x + 0.5, y + 0.5)) {
						max = Math.max(max, d);
					}
				}
			}
		}
		boolean ok = placed == photos.size() && max <= limit;
		System.out.printf(Locale.ROOT, "== %s: %d of %d placed, %d overlaps, overlap error max %.2f px (limit %.1f), corners %.1f px, RMS %.2f -> %.2f, tie RMS %.2f, %.1f s %s%n", name, placed,
				photos.size(), r.edges(), max, limit, corner, r.rmsBefore(), r.rmsAfter(), r.tieRms(), (System.nanoTime() - t0) / 1e9, ok ? "OK" : "FAILED");
		return ok ? 0 : 1;
	}

	/* Whether a point of photo i is also in another photo */
	static boolean inOther(List<Homography> truth, int i, double x, double y) {
		double[] b = truth.get(i).apply(x, y);
		for (int j = 0; j < truth.size(); j++) {
			if (j != i) {
				double[] q = truth.get(j).inverse().apply(b[0], b[1]);
				if (q[0] >= 0 && q[1] >= 0 && q[0] < PW && q[1] < PH) {
					return true;
				}
			}
		}
		return false;
	}

	/* n tie points spread over the overlap of two photos (farthest first, 0.3 pixel noise) */
	static List<AssociatedPair> ties(Homography ti, Homography tj, Random r, int n) {
		Homography ij = tj.inverse().times(ti);
		List<double[]> cand = new ArrayList<>();
		for (int tries = 0; tries < 4000 && cand.size() < 300; tries++) {
			double x = 20 + r.nextDouble() * (PW - 40), y = 20 + r.nextDouble() * (PH - 40);
			double[] q = ij.apply(x, y);
			if (q[0] > 20 && q[1] > 20 && q[0] < PW - 20 && q[1] < PH - 20) {
				cand.add(new double[] { x, y, q[0], q[1] });
			}
		}
		List<AssociatedPair> res = new ArrayList<>();
		if (cand.size() < n) {
			return res;
		}
		List<double[]> pick = new ArrayList<>(List.of(cand.get(0)));
		while (pick.size() < n) {
			double[] best = null;
			double bd = -1;
			for (double[] c : cand) {
				double d = Double.MAX_VALUE;
				for (double[] p : pick) {
					d = Math.min(d, Math.hypot(c[0] - p[0], c[1] - p[1]));
				}
				if (d > bd) {
					bd = d;
					best = c;
				}
			}
			pick.add(best);
		}
		for (double[] c : pick) {
			res.add(new AssociatedPair(c[0] + r.nextGaussian() * 0.3, c[1] + r.nextGaussian() * 0.3, c[2] + r.nextGaussian() * 0.3, c[3] + r.nextGaussian() * 0.3));
		}
		return res;
	}

	/* Multi-scale noise in three colours */
	static ColorProcessor texture(Random r) {
		ColorProcessor cp = new ColorProcessor(BW, BH);
		for (int ch = 0; ch < 3; ch++) {
			float[] sum = new float[BW * BH];
			for (double sigma : new double[] { 2, 6, 20 }) {
				FloatProcessor f = new FloatProcessor(BW, BH);
				float[] p = (float[]) f.getPixels();
				for (int i = 0; i < p.length; i++) {
					p[i] = (float) r.nextGaussian();
				}
				f.blurGaussian(sigma);
				double sd = Math.sqrt(f.getStats().stdDev * f.getStats().stdDev);
				for (int i = 0; i < p.length; i++) {
					sum[i] += (float) (p[i] / sd * 25);
				}
			}
			for (int i = 0; i < sum.length; i++) {
				sum[i] = Math.max(0, Math.min(255, 128 + sum[i]));
			}
			cp.setPixels(ch, new FloatProcessor(BW, BH, sum));
		}
		return cp;
	}

	static ImagePlus photo(ColorProcessor base, Homography t, double gain, String title, int planes) {
		ImageStack st = new ImageStack(PW, PH);
		int[] bp = (int[]) base.getPixels();
		for (int pl = 0; pl < planes; pl++) {
			ColorProcessor cp = new ColorProcessor(PW, PH);
			int[] p = (int[]) cp.getPixels();
			for (int y = 0; y < PH; y++) {
				for (int x = 0; x < PW; x++) {
					double[] s = t.apply(x + 0.5, y + 0.5);
					/* bilinear, pixel centres at + 0.5 */
					double fx = s[0] - 0.5, fy = s[1] - 0.5;
					int sx = (int) Math.floor(fx), sy = (int) Math.floor(fy);
					if (sx < 0 || sy < 0 || sx >= BW - 1 || sy >= BH - 1) {
						continue;
					}
					double ax = fx - sx, ay = fy - sy;
					int[] ch = new int[3];
					for (int k = 0; k < 3; k++) {
						int sh = 16 - 8 * k;
						double v = (((bp[sy * BW + sx] >> sh) & 255) * (1 - ax) + ((bp[sy * BW + sx + 1] >> sh) & 255) * ax) * (1 - ay)
								+ (((bp[(sy + 1) * BW + sx] >> sh) & 255) * (1 - ax) + ((bp[(sy + 1) * BW + sx + 1] >> sh) & 255) * ax) * ay;
						ch[k] = (int) Math.min(255, Math.round(v * gain));
					}
					int rr = ch[0], gg = ch[1], bb = ch[2];
					if (pl > 0) {
						rr = 255 - rr;
					}
					p[y * PW + x] = (rr << 16) | (gg << 8) | bb;
				}
			}
			st.addSlice(cp);
		}
		return planes == 1 ? new ImagePlus(title, st.getProcessor(1)) : new ImagePlus(title, st);
	}
}
