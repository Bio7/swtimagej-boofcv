package boofcvswt;

import java.util.ArrayDeque;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.Comparator;
import java.util.List;
import java.util.concurrent.ExecutionException;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import java.util.concurrent.Future;
import java.util.function.Consumer;

import org.ddogleg.fitting.modelset.ModelMatcher;
import org.ddogleg.struct.DogArray;
import org.ddogleg.struct.FastAccess;

import boofcv.abst.feature.associate.AssociateDescription;
import boofcv.factory.feature.associate.ConfigAssociateGreedy;
import boofcv.factory.feature.associate.FactoryAssociation;
import boofcv.factory.geo.ConfigHomography;
import boofcv.factory.geo.ConfigRansac;
import boofcv.factory.geo.FactoryMultiViewRobust;
import boofcv.struct.feature.AssociatedIndex;
import boofcv.struct.feature.TupleDesc_F64;
import boofcv.struct.geo.AssociatedPair;
import boofcv.struct.image.GrayF32;
import georegression.struct.homography.Homography2D_F64;
import georegression.struct.point.Point2D_F64;
import ij.CompositeImage;
import ij.IJ;
import ij.ImagePlus;
import ij.ImageStack;
import ij.measure.Calibration;
import ij.process.ColorProcessor;
import ij.process.FloatProcessor;
import ij.process.ImageProcessor;

/**
 * Stitches overlapping images (photos, panoramas, microscopy) with BoofCV features: SIFT or SURF
 * features of each image, matched pairs with a perspective transform (homography, RANSAC), a
 * spanning tree of the strongest pairs from the most central image, then all overlaps adjusted
 * together (Levenberg-Marquardt of all homographies, a bundle adjustment of the plane), the
 * brightness balanced and the overlaps blended. Tie points set by hand (see {@link Stitch_Tie_Points})
 * join the matches with a higher weight and connect images without matching features. Stacks and
 * hyperstacks of the same size are aligned on their current planes and stitched plane by plane.
 */
final class Stitcher {

	static final int FEATHER = 0, CENTRE = 1, FIRST = 2, LAST = 3;
	static final int SHIFT = 0, SIMILARITY = 1, AFFINE = 2, PERSPECTIVE = 3;
	static final String[] MODELS = { "Shift (scanned tiles)", "Shift, rotation and scale", "Affine", "Perspective (photos)" };
	/* The parameters of the models and the fewest points that define them */
	private static final int[] DOF = { 2, 4, 6, 8 }, MIN_POINTS = { 1, 2, 3, 4 };
	static final String[] BLENDING = { "Feather (smooth transitions)", "Nearest to the image centre (sharp seams)", "First on top", "Last on top" };

	/** The property of an image with its tie points: lines "partner title, x, y, partner x, partner y" (tabs). */
	static final String TIE_POINTS = "Stitching tie points";
	/* The weight of a tie point compared to a matched feature */
	static final double TIE_WEIGHT = 10;

	/** The settings (features false: tie points only). */
	record Options(boolean features, boolean sift, int detectSize, int maxFeatures, double ratio, double distance, int neighbours, int model, boolean ties, boolean adjust,
			int blending, boolean gain, double scale, boolean bilinear, int threads) {
	}

	/** An image of the stitching. */
	static final class View {
		final ImagePlus imp;
		final String name;
		final int w, h;
		List<Point2D_F64> points = new ArrayList<>();
		DogArray<TupleDesc_F64> desc;
		/* The image to the plane of the reference image */
		Homography toRef;
		boolean placed;
		int links, inliers, ties;
		double gain = 1;
		String message = "";

		View(ImagePlus imp) {
			this.imp = imp;
			this.name = imp.getTitle();
			this.w = imp.getWidth();
			this.h = imp.getHeight();
		}
	}

	/** Matched images: h maps the pixels of a to b, the matches that agree and the tie points. */
	record Edge(int a, int b, Homography h, List<AssociatedPair> inliers, List<AssociatedPair> ties) {
		double strength() {
			return inliers.size() + 3.0 * ties.size();
		}
	}

	/** The result: the image (null if no image could be placed), the views and the errors. */
	record Result(ImagePlus imp, List<View> views, int reference, int edges, double rmsBefore, double rmsAfter, int ties, double tieRms) {
	}

	private Stitcher() {
	}

	/** Aligns and stitches the images; status gets messages of the steps. */
	static Result stitch(List<ImagePlus> imps, Options o, Consumer<String> status) {
		List<View> views = new ArrayList<>();
		for (ImagePlus imp : imps) {
			views.add(new View(imp));
		}
		int n = views.size();
		/* Features (a detector for each thread: BoofCV detectors keep state) */
		if (o.features) {
			status.accept("features of " + n + " images");
		}
		parallel(o.threads, o.features ? range(n) : List.of(), i -> {
			View v = views.get(i);
			double[] f = new double[1];
			GrayF32 g = Tools.gray(v.imp.getProcessor(), o.detectSize, f);
			v.desc = Register_To_Reference.describe(Register_To_Reference.detector(o.sift, o.maxFeatures), g, f[0], v.points);
		});
		/* Pairs */
		List<int[]> pairs = new ArrayList<>();
		for (int i = 0; i < n; i++) {
			for (int j = i + 1; j < n && (o.neighbours <= 0 || j - i <= o.neighbours); j++) {
				pairs.add(new int[] { i, j });
			}
		}
		status.accept("matching " + pairs.size() + " pairs");
		List<Edge> edges = Collections.synchronizedList(new ArrayList<>());
		parallel(o.threads, o.features ? pairs : List.of(), p -> {
			Edge e = match(views.get(p[0]), views.get(p[1]), p[0], p[1], o);
			if (e != null) {
				edges.add(e);
			}
		});
		List<Edge> all = o.ties ? withTies(views, new ArrayList<>(edges), o.model) : new ArrayList<>(edges);
		if (all.isEmpty() && n > 1) {
			throw new IllegalArgumentException(o.features ? "No pair of images matches (too few matching features, no tie points)."
					: "No tie points: set them with Add Tie Points for Stitching.");
		}
		all.sort(Comparator.comparingInt((Edge e) -> e.a * n + e.b));
		/* Maximum spanning tree */
		List<Edge> sorted = new ArrayList<>(all);
		sorted.sort(Comparator.comparingDouble((Edge e) -> -e.strength()));
		int[] parent = new int[n];
		for (int i = 0; i < n; i++) {
			parent[i] = i;
		}
		List<List<Edge>> tree = new ArrayList<>();
		for (int i = 0; i < n; i++) {
			tree.add(new ArrayList<>());
		}
		for (Edge e : sorted) {
			int ra = find(parent, e.a), rb = find(parent, e.b);
			if (ra != rb) {
				parent[ra] = rb;
				tree.get(e.a).add(e);
				tree.get(e.b).add(e);
			}
		}
		int[] count = new int[n];
		for (int i = 0; i < n; i++) {
			count[find(parent, i)]++;
		}
		int start = 0;
		for (int i = 0; i < n; i++) {
			if (count[find(parent, i)] > count[find(parent, start)]) {
				start = i;
			}
		}
		int ref = centre(tree, start, n);
		views.get(ref).toRef = Homography.identity();
		ArrayDeque<Integer> queue = new ArrayDeque<>(List.of(ref));
		while (!queue.isEmpty()) {
			int a = queue.poll();
			for (Edge e : tree.get(a)) {
				int b = e.a == a ? e.b : e.a;
				if (views.get(b).toRef != null) {
					continue;
				}
				/* toRef_b = toRef_a after (b to a) */
				Homography ba = e.a == a ? e.h.inverse() : e.h;
				views.get(b).toRef = views.get(a).toRef.times(ba);
				queue.add(b);
			}
		}
		for (View v : views) {
			v.placed = v.toRef != null;
			if (!v.placed) {
				v.message = n == 1 ? "" : "no overlap with the other images found (too few matching features)";
			}
		}
		/* The edges between placed images */
		List<Edge> used = all.stream().filter(e -> views.get(e.a).placed && views.get(e.b).placed).toList();
		for (Edge e : used) {
			views.get(e.a).links++;
			views.get(e.b).links++;
			views.get(e.a).inliers += e.inliers.size();
			views.get(e.b).inliers += e.inliers.size();
			views.get(e.a).ties += e.ties.size();
			views.get(e.b).ties += e.ties.size();
		}
		View rv = views.get(ref);
		double before = rms(views, used), after = before;
		if (o.adjust && used.size() > 0 && views.stream().filter(v -> v.placed).count() > 2) {
			status.accept("adjusting " + used.size() + " overlaps together");
			adjust(views, used, ref, o.model);
			after = rms(views, used);
		}
		double refArea = (double) rv.w * rv.h;
		for (View v : views) {
			if (v.placed && !plausible(v.toRef, v.w, v.h, refArea)) {
				v.placed = false;
				v.message = "the transform is implausible (too strong perspective)";
			} else if (v.placed) {
				v.message = (v == rv ? "reference, " : "") + v.links + " overlap(s), " + v.inliers + " matching features" + (v.ties > 0 ? ", " + v.ties + " tie points" : "");
			}
		}
		int ties = used.stream().mapToInt(e -> e.ties.size()).sum();
		double tieRms = tieRms(views, used);
		if (views.stream().noneMatch(v -> v.placed)) {
			return new Result(null, views, ref, used.size(), before, after, ties, tieRms);
		}
		if (o.gain) {
			gains(views, used);
		}
		status.accept("stitching");
		ImagePlus out = render(views, ref, o, status);
		return new Result(out, views, ref, used.size(), before, after, ties, tieRms);
	}

	/* ----------------------------------------------------------- tie points */

	/** The tie points of image a with image b (pairs: point of a, point of b). */
	static List<AssociatedPair> tiePoints(ImagePlus a, ImagePlus b) {
		List<AssociatedPair> res = new ArrayList<>();
		String text = a.getProp(TIE_POINTS);
		if (text == null) {
			return res;
		}
		for (String line : text.split("\\R")) {
			String[] f = line.split("\t");
			if (f.length == 5 && f[0].equals(b.getTitle())) {
				try {
					res.add(new AssociatedPair(Double.parseDouble(f[1]), Double.parseDouble(f[2]), Double.parseDouble(f[3]), Double.parseDouble(f[4])));
				} catch (NumberFormatException e) {
					/* Not a tie point */
				}
			}
		}
		return res;
	}

	/*
	 * The edges with the tie points: added to the matched pairs (the transform fitted again, the
	 * tie points weighted) or new edges of images without matches
	 */
	private static List<Edge> withTies(List<View> views, List<Edge> edges, int model) {
		int n = views.size();
		List<Edge> res = new ArrayList<>();
		boolean[][] done = new boolean[n][n];
		for (Edge e : edges) {
			List<AssociatedPair> t = ties(views, e.a, e.b);
			done[e.a][e.b] = true;
			if (t.isEmpty()) {
				res.add(e);
				continue;
			}
			Homography h = fit(e.inliers, t, model);
			res.add(new Edge(e.a, e.b, h != null ? h : e.h, e.inliers, t));
		}
		for (int a = 0; a < n; a++) {
			for (int b = a + 1; b < n; b++) {
				if (done[a][b]) {
					continue;
				}
				List<AssociatedPair> t = ties(views, a, b);
				Homography h = t.isEmpty() ? null : fit(List.of(), t, model);
				if (h != null) {
					res.add(new Edge(a, b, h, new ArrayList<>(), t));
				}
			}
		}
		return res;
	}

	/* The tie points of a and b (stored in a or, reversed, in b) */
	private static List<AssociatedPair> ties(List<View> views, int a, int b) {
		List<AssociatedPair> t = tiePoints(views.get(a).imp, views.get(b).imp);
		if (t.isEmpty()) {
			for (AssociatedPair p : tiePoints(views.get(b).imp, views.get(a).imp)) {
				t.add(new AssociatedPair(p.p2.x, p.p2.y, p.p1.x, p.p1.y));
			}
		}
		return t;
	}

	/*
	 * The transform of the model of matches and tie points (tie points weighted), least squares: a
	 * simpler model if the points are too few (a perspective transform of tie points alone needs 8)
	 */
	static Homography fit(List<AssociatedPair> matches, List<AssociatedPair> ties, int model) {
		int total = matches.size() + ties.size();
		while (model > SHIFT && (total < MIN_POINTS[model] || model == PERSPECTIVE && matches.isEmpty() && total < 8)) {
			model--;
		}
		if (total == 0) {
			return null;
		}
		Homography h;
		if (model == PERSPECTIVE) {
			int rep = (int) TIE_WEIGHT;
			int m = matches.size() + rep * ties.size();
			double[] s = new double[2 * m], d = new double[2 * m];
			int k = 0;
			for (AssociatedPair p : matches) {
				s[2 * k] = p.p1.x;
				s[2 * k + 1] = p.p1.y;
				d[2 * k] = p.p2.x;
				d[2 * k + 1] = p.p2.y;
				k++;
			}
			for (AssociatedPair p : ties) {
				for (int r = 0; r < rep; r++) {
					s[2 * k] = p.p1.x;
					s[2 * k + 1] = p.p1.y;
					d[2 * k] = p.p2.x;
					d[2 * k + 1] = p.p2.y;
					k++;
				}
			}
			h = Rectifier.fromPoints(s, d);
		} else {
			/* Linear in the parameters: normal equations, centred for the conditioning */
			int n = DOF[model];
			double cx = 0, cy = 0, sw = 0;
			for (int pass = 0; pass < 2; pass++) {
				for (AssociatedPair p : pass == 0 ? matches : ties) {
					double w = pass == 0 ? 1 : TIE_WEIGHT;
					cx += w * p.p1.x;
					cy += w * p.p1.y;
					sw += w;
				}
			}
			cx /= sw;
			cy /= sw;
			double[][] a = new double[n][n];
			double[] b = new double[n];
			double[][] rows = new double[2][n];
			for (int pass = 0; pass < 2; pass++) {
				for (AssociatedPair p : pass == 0 ? matches : ties) {
					double w = pass == 0 ? 1 : TIE_WEIGHT;
					double x = p.p1.x - cx, y = p.p1.y - cy;
					double[] tgt = { p.p2.x, p.p2.y };
					for (double[] r : rows) {
						Arrays.fill(r, 0);
					}
					switch (model) {
					case SHIFT -> {
						tgt[0] -= x;
						tgt[1] -= y;
						rows[0][0] = 1;
						rows[1][1] = 1;
					}
					case SIMILARITY -> {
						/* (a -b tx; b a ty) */
						rows[0][0] = x;
						rows[0][1] = -y;
						rows[0][2] = 1;
						rows[1][0] = y;
						rows[1][1] = x;
						rows[1][3] = 1;
					}
					default -> {
						rows[0][0] = x;
						rows[0][1] = y;
						rows[0][2] = 1;
						rows[1][3] = x;
						rows[1][4] = y;
						rows[1][5] = 1;
					}
					}
					for (int c = 0; c < 2; c++) {
						for (int u = 0; u < n; u++) {
							b[u] += w * rows[c][u] * tgt[c];
							for (int v = 0; v < n; v++) {
								a[u][v] += w * rows[c][u] * rows[c][v];
							}
						}
					}
				}
			}
			double[] x = gauss(a, b);
			if (x == null) {
				return null;
			}
			Homography t = switch (model) {
			case SHIFT -> Homography.translation(x[0], x[1]);
			case SIMILARITY -> new Homography(x[0], -x[1], x[2], x[1], x[0], x[3], 0, 0, 1);
			default -> new Homography(x[0], x[1], x[2], x[3], x[4], x[5], 0, 0, 1);
			};
			h = t.times(Homography.translation(-cx, -cy));
		}
		return h.m[0] * h.m[4] - h.m[1] * h.m[3] > 0 ? h : null;
	}

	private static List<AssociatedPair> concat(List<AssociatedPair> a, List<AssociatedPair> b) {
		List<AssociatedPair> r = new ArrayList<>(a);
		r.addAll(b);
		return r;
	}

	private static double[] gauss(double[][] a, double[] b) {
		int n = b.length;
		for (int c = 0; c < n; c++) {
			int p = c;
			for (int r = c + 1; r < n; r++) {
				if (Math.abs(a[r][c]) > Math.abs(a[p][c])) {
					p = r;
				}
			}
			if (Math.abs(a[p][c]) < 1e-12) {
				return null;
			}
			double[] t = a[c];
			a[c] = a[p];
			a[p] = t;
			double tb = b[c];
			b[c] = b[p];
			b[p] = tb;
			for (int r = c + 1; r < n; r++) {
				double f = a[r][c] / a[c][c];
				for (int k = c; k < n; k++) {
					a[r][k] -= f * a[c][k];
				}
				b[r] -= f * b[c];
			}
		}
		double[] x = new double[n];
		for (int r = n - 1; r >= 0; r--) {
			double s = b[r];
			for (int k = r + 1; k < n; k++) {
				s -= a[r][k] * x[k];
			}
			x[r] = s / a[r][r];
		}
		return x;
	}

	/* The RMS of the tie points in the reference plane (NaN without tie points) */
	static double tieRms(List<View> views, List<Edge> edges) {
		double s = 0;
		int c = 0;
		for (Edge e : edges) {
			Homography ha = views.get(e.a).toRef, hb = views.get(e.b).toRef;
			if (ha == null || hb == null) {
				continue;
			}
			for (AssociatedPair p : e.ties) {
				double[] u = ha.apply(p.p1.x, p.p1.y), v = hb.apply(p.p2.x, p.p2.y);
				s += (u[0] - v[0]) * (u[0] - v[0]) + (u[1] - v[1]) * (u[1] - v[1]);
				c++;
			}
		}
		return c > 0 ? Math.sqrt(s / c) : Double.NaN;
	}

	/* ------------------------------------------------------------ matching */

	private static Edge match(View a, View b, int ia, int ib, Options o) {
		if (a.points.size() < 4 || b.points.size() < 4) {
			return null;
		}
		AssociateDescription<TupleDesc_F64> assoc = FactoryAssociation.greedy(new ConfigAssociateGreedy(true, o.ratio), FactoryAssociation.defaultScore(TupleDesc_F64.class));
		assoc.setSource(a.desc);
		assoc.setDestination(b.desc);
		assoc.associate();
		FastAccess<AssociatedIndex> m = assoc.getMatches();
		List<AssociatedPair> pairs = new ArrayList<>();
		for (int i = 0; i < m.size; i++) {
			AssociatedIndex x = m.get(i);
			pairs.add(new AssociatedPair(a.points.get(x.src), b.points.get(x.dst)));
		}
		if (pairs.size() < 15) {
			return null;
		}
		ModelMatcher<Homography2D_F64, AssociatedPair> ransac = FactoryMultiViewRobust.homographyRansac(new ConfigHomography(true), new ConfigRansac(3000, o.distance));
		if (!ransac.process(pairs)) {
			return null;
		}
		List<AssociatedPair> in = new ArrayList<>();
		for (AssociatedPair p : ransac.getMatchSet()) {
			in.add(p.copy());
		}
		if (in.size() < Math.max(15, 0.1 * pairs.size())) {
			return null;
		}
		Homography h = fit(in, List.of(), o.model);
		if (h == null) {
			return null;
		}
		return new Edge(ia, ib, h, in, List.of());
	}

	private static int find(int[] p, int i) {
		while (p[i] != i) {
			p[i] = p[p[i]];
			i = p[i];
		}
		return i;
	}

	/* The image of the tree with the smallest largest distance to the others */
	private static int centre(List<List<Edge>> tree, int start, int n) {
		int[] d0 = bfs(tree, start, n);
		int best = start, depth = Integer.MAX_VALUE;
		for (int c = 0; c < n; c++) {
			if (d0[c] < 0) {
				continue;
			}
			int m = Arrays.stream(bfs(tree, c, n)).max().orElse(0);
			if (m < depth) {
				depth = m;
				best = c;
			}
		}
		return best;
	}

	private static int[] bfs(List<List<Edge>> tree, int start, int n) {
		int[] d = new int[n];
		Arrays.fill(d, -1);
		d[start] = 0;
		ArrayDeque<Integer> q = new ArrayDeque<>(List.of(start));
		while (!q.isEmpty()) {
			int a = q.poll();
			for (Edge e : tree.get(a)) {
				int b = e.a == a ? e.b : e.a;
				if (d[b] < 0) {
					d[b] = d[a] + 1;
					q.add(b);
				}
			}
		}
		return d;
	}

	/* --------------------------------------------------- bundle adjustment */

	/* The RMS (pixels of the reference plane) of the matches of the edges */
	static double rms(List<View> views, List<Edge> edges) {
		double s = 0;
		long c = 0;
		for (Edge e : edges) {
			Homography ha = views.get(e.a).toRef, hb = views.get(e.b).toRef;
			for (AssociatedPair p : e.inliers) {
				double[] u = ha.apply(p.p1.x, p.p1.y), v = hb.apply(p.p2.x, p.p2.y);
				s += (u[0] - v[0]) * (u[0] - v[0]) + (u[1] - v[1]) * (u[1] - v[1]);
				c++;
			}
		}
		return c > 0 ? Math.sqrt(s / c) : 0;
	}

	/*
	 * Levenberg-Marquardt of the transforms of all placed images except the reference (the
	 * parameters of the model, 8 for a perspective transform with a33 = 1) so that the matches of
	 * all edges agree, measured in the frames of the images; coordinates scaled to about 1 for the
	 * conditioning
	 */
	static void adjust(List<View> views, List<Edge> edges, int ref, int model) {
		int n = views.size();
		int[] index = new int[n];
		int m = 0;
		for (int i = 0; i < n; i++) {
			index[i] = views.get(i).placed && i != ref ? m++ : -1;
		}
		if (m == 0) {
			return;
		}
		int dof = DOF[model];
		int np = dof * m;
		double c = 1.0 / Math.max(views.get(ref).w, views.get(ref).h);
		Homography s = Homography.scaling(c, c), si = Homography.scaling(1 / c, 1 / c);
		double[] x = new double[np];
		for (int i = 0; i < n; i++) {
			if (index[i] >= 0) {
				double[] hm = s.times(views.get(i).toRef).times(si).m, hn = new double[9];
				for (int k = 0; k < 9; k++) {
					hn[k] = hm[k] / hm[8];
				}
				double[] pv = switch (model) {
				case SHIFT -> new double[] { hn[2], hn[5] };
				case SIMILARITY -> new double[] { (hn[0] + hn[4]) / 2, (hn[3] - hn[1]) / 2, hn[2], hn[5] };
				case AFFINE -> new double[] { hn[0], hn[1], hn[2], hn[3], hn[4], hn[5] };
				default -> Arrays.copyOf(hn, 8);
				};
				System.arraycopy(pv, 0, x, dof * index[i], dof);
			}
		}
		/* At most 400 matches of each edge (evenly), all tie points with a higher weight */
		List<double[]> obs = new ArrayList<>();
		for (Edge e : edges) {
			int step = Math.max(1, e.inliers.size() / 400);
			for (int k = 0; k < e.inliers.size(); k += step) {
				AssociatedPair p = e.inliers.get(k);
				obs.add(new double[] { e.a, e.b, p.p1.x * c, p.p1.y * c, p.p2.x * c, p.p2.y * c, 1 });
			}
			for (AssociatedPair p : e.ties) {
				obs.add(new double[] { e.a, e.b, p.p1.x * c, p.p1.y * c, p.p2.x * c, p.p2.y * c, TIE_WEIGHT });
			}
		}
		double lambda = 1e-3;
		double cost = cost(x, obs, index, model);
		double[] r = new double[4], rp = new double[4], jac = new double[4 * 2 * dof];
		for (int it = 0; it < 50; it++) {
			double[][] a = new double[np][np];
			double[] g = new double[np];
			for (double[] ob : obs) {
				int[] idx = { index[(int) ob[0]], index[(int) ob[1]] };
				residual(x, model, idx[0], idx[1], ob, r);
				/* Forward differences of the residuals by the parameters of both images */
				for (int u = 0; u < 2; u++) {
					for (int k = 0; k < dof; k++) {
						int col = u * dof + k;
						if (idx[u] < 0) {
							for (int q = 0; q < 4; q++) {
								jac[q * 2 * dof + col] = 0;
							}
							continue;
						}
						int pi = dof * idx[u] + k;
						double old = x[pi], h = 1e-7 * Math.max(1, Math.abs(old));
						x[pi] = old + h;
						residual(x, model, idx[0], idx[1], ob, rp);
						x[pi] = old;
						for (int q = 0; q < 4; q++) {
							jac[q * 2 * dof + col] = (rp[q] - r[q]) / h;
						}
					}
				}
				double wo = ob[6];
				for (int u = 0; u < 2 * dof; u++) {
					int iu = idx[u / dof];
					if (iu < 0) {
						continue;
					}
					int pu = dof * iu + u % dof;
					for (int q = 0; q < 4; q++) {
						g[pu] += wo * jac[q * 2 * dof + u] * r[q];
					}
					for (int v = 0; v < 2 * dof; v++) {
						int iv = idx[v / dof];
						if (iv < 0) {
							continue;
						}
						int pv = dof * iv + v % dof;
						double sum = 0;
						for (int q = 0; q < 4; q++) {
							sum += jac[q * 2 * dof + u] * jac[q * 2 * dof + v];
						}
						a[pu][pv] += wo * sum;
					}
				}
			}
			boolean improved = false;
			for (int tries = 0; tries < 10 && !improved; tries++) {
				double[][] al = new double[np][];
				for (int i = 0; i < np; i++) {
					al[i] = a[i].clone();
					al[i][i] += lambda * Math.max(a[i][i], 1e-12);
				}
				double[] mg = new double[np];
				for (int i = 0; i < np; i++) {
					mg[i] = -g[i];
				}
				double[] d = cholesky(al, mg);
				if (d == null) {
					lambda *= 10;
					continue;
				}
				double[] xn = x.clone();
				for (int i = 0; i < np; i++) {
					xn[i] += d[i];
				}
				double cn = cost(xn, obs, index, model);
				if (cn < cost) {
					improved = true;
					boolean done = (cost - cn) < 1e-12 * cost;
					x = xn;
					cost = cn;
					lambda = Math.max(1e-9, lambda / 10);
					if (done) {
						it = 50;
					}
				} else {
					lambda *= 10;
				}
			}
			if (!improved) {
				break;
			}
		}
		for (int i = 0; i < n; i++) {
			if (index[i] >= 0) {
				views.get(i).toRef = si.times(new Homography(matrix(x, model, index[i]))).times(s);
			}
		}
	}

	private static double cost(double[] x, List<double[]> obs, int[] index, int model) {
		double s = 0;
		double[] r = new double[4];
		for (double[] ob : obs) {
			residual(x, model, index[(int) ob[0]], index[(int) ob[1]], ob, r);
			s += ob[6] * (r[0] * r[0] + r[1] * r[1] + r[2] * r[2] + r[3] * r[3]);
		}
		return s;
	}

	/*
	 * The differences of a match in the frames of both images (not in the plane of the reference,
	 * where shrinking an image would make them smaller): b^-1 a p - q and a^-1 b q - p
	 */
	private static void residual(double[] x, int model, int ia, int ib, double[] ob, double[] r) {
		double[] ha = ia < 0 ? IDENTITY : matrix(x, model, ia), hb = ib < 0 ? IDENTITY : matrix(x, model, ib);
		double[] ab = mul(inv(hb), ha), ba = mul(inv(ha), hb);
		double w = ab[6] * ob[2] + ab[7] * ob[3] + ab[8];
		r[0] = (ab[0] * ob[2] + ab[1] * ob[3] + ab[2]) / w - ob[4];
		r[1] = (ab[3] * ob[2] + ab[4] * ob[3] + ab[5]) / w - ob[5];
		w = ba[6] * ob[4] + ba[7] * ob[5] + ba[8];
		r[2] = (ba[0] * ob[4] + ba[1] * ob[5] + ba[2]) / w - ob[2];
		r[3] = (ba[3] * ob[4] + ba[4] * ob[5] + ba[5]) / w - ob[3];
	}

	private static final double[] IDENTITY = { 1, 0, 0, 0, 1, 0, 0, 0, 1 };

	private static double[] mul(double[] a, double[] b) {
		double[] c = new double[9];
		for (int i = 0; i < 3; i++) {
			for (int j = 0; j < 3; j++) {
				c[3 * i + j] = a[3 * i] * b[j] + a[3 * i + 1] * b[3 + j] + a[3 * i + 2] * b[6 + j];
			}
		}
		return c;
	}

	private static double[] inv(double[] m) {
		double a = m[4] * m[8] - m[5] * m[7], b = m[5] * m[6] - m[3] * m[8], c = m[3] * m[7] - m[4] * m[6];
		double det = m[0] * a + m[1] * b + m[2] * c;
		return new double[] { a / det, (m[2] * m[7] - m[1] * m[8]) / det, (m[1] * m[5] - m[2] * m[4]) / det, b / det, (m[0] * m[8] - m[2] * m[6]) / det,
				(m[2] * m[3] - m[0] * m[5]) / det, c / det, (m[1] * m[6] - m[0] * m[7]) / det, (m[0] * m[4] - m[1] * m[3]) / det };
	}

	/* The 3 x 3 matrix of the parameters of image idx */
	private static double[] matrix(double[] x, int model, int idx) {
		int o = DOF[model] * idx;
		return switch (model) {
		case SHIFT -> new double[] { 1, 0, x[o], 0, 1, x[o + 1], 0, 0, 1 };
		case SIMILARITY -> new double[] { x[o], -x[o + 1], x[o + 2], x[o + 1], x[o], x[o + 3], 0, 0, 1 };
		case AFFINE -> new double[] { x[o], x[o + 1], x[o + 2], x[o + 3], x[o + 4], x[o + 5], 0, 0, 1 };
		default -> new double[] { x[o], x[o + 1], x[o + 2], x[o + 3], x[o + 4], x[o + 5], x[o + 6], x[o + 7], 1 };
		};
	}

	/* Solves A x = b for a symmetric positive definite A (null if not) */
	private static double[] cholesky(double[][] a, double[] b) {
		int n = b.length;
		double[][] l = new double[n][n];
		for (int i = 0; i < n; i++) {
			for (int j = 0; j <= i; j++) {
				double s = a[i][j];
				for (int k = 0; k < j; k++) {
					s -= l[i][k] * l[j][k];
				}
				if (i == j) {
					if (s <= 0) {
						return null;
					}
					l[i][i] = Math.sqrt(s);
				} else {
					l[i][j] = s / l[j][j];
				}
			}
		}
		double[] y = new double[n];
		for (int i = 0; i < n; i++) {
			double s = b[i];
			for (int k = 0; k < i; k++) {
				s -= l[i][k] * y[k];
			}
			y[i] = s / l[i][i];
		}
		double[] x = new double[n];
		for (int i = n - 1; i >= 0; i--) {
			double s = y[i];
			for (int k = i + 1; k < n; k++) {
				s -= l[k][i] * x[k];
			}
			x[i] = s / l[i][i];
		}
		return x;
	}

	/* Convex, in front of the camera and a sensible size */
	static boolean plausible(Homography h, int w, int hgt, double refArea) {
		double[][] c = { { 0, 0 }, { w, 0 }, { w, hgt }, { 0, hgt } };
		double[][] q = new double[4][];
		for (int i = 0; i < 4; i++) {
			if (h.w(c[i][0], c[i][1]) <= 0) {
				return false;
			}
			q[i] = h.apply(c[i][0], c[i][1]);
		}
		double area = 0;
		int sign = 0;
		for (int i = 0; i < 4; i++) {
			double[] a = q[i], b = q[(i + 1) % 4], d = q[(i + 2) % 4];
			double cross = (b[0] - a[0]) * (d[1] - b[1]) - (b[1] - a[1]) * (d[0] - b[0]);
			int sg = cross > 0 ? 1 : -1;
			if (sign != 0 && sg != sign) {
				return false;
			}
			sign = sg;
			area += a[0] * b[1] - b[0] * a[1];
		}
		area = Math.abs(area) / 2;
		return area > refArea / 20 && area < refArea * 20;
	}

	/* --------------------------------------------------------------- gains */

	/*
	 * A factor for each image so that matched points have the same brightness (5 x 5 means of the
	 * current planes), least squares with a weak pull to 1
	 */
	static void gains(List<View> views, List<Edge> edges) {
		int n = views.size();
		ImageProcessor[] ips = new ImageProcessor[n];
		for (int i = 0; i < n; i++) {
			ips[i] = views.get(i).imp.getProcessor();
		}
		List<double[]> stats = new ArrayList<>();
		double total = 0;
		long cnt = 0;
		for (Edge e0 : edges) {
			List<AssociatedPair> pts = concat(e0.inliers, e0.ties);
			Edge e = new Edge(e0.a, e0.b, e0.h, pts, List.of());
			int step = Math.max(1, e.inliers.size() / 200);
			double sa = 0, sb = 0;
			int c = 0;
			for (int k = 0; k < e.inliers.size(); k += step) {
				AssociatedPair p = e.inliers.get(k);
				double va = mean(ips[e.a], p.p1.x, p.p1.y), vb = mean(ips[e.b], p.p2.x, p.p2.y);
				if (Double.isFinite(va) && Double.isFinite(vb)) {
					sa += va;
					sb += vb;
					c++;
				}
			}
			if (c >= Math.max(1, Math.min(10, e.inliers.size()))) {
				stats.add(new double[] { e.a, e.b, c, sa / c, sb / c });
				total += sa + sb;
				cnt += 2L * c;
			}
		}
		if (stats.isEmpty() || total <= 0) {
			return;
		}
		double scale = cnt / total;
		double sn = 0.08, sg = 0.5;
		double[][] a = new double[n][n];
		double[] b = new double[n];
		for (double[] st : stats) {
			int i = (int) st[0], j = (int) st[1];
			double c = st[2], iij = st[3] * scale, iji = st[4] * scale;
			a[i][i] += c * (iij * iij / (sn * sn) + 1 / (sg * sg));
			a[j][j] += c * (iji * iji / (sn * sn) + 1 / (sg * sg));
			a[i][j] -= c * iij * iji / (sn * sn);
			a[j][i] -= c * iij * iji / (sn * sn);
			b[i] += c / (sg * sg);
			b[j] += c / (sg * sg);
		}
		for (int i = 0; i < n; i++) {
			if (a[i][i] == 0) {
				a[i][i] = 1;
				b[i] = 1;
			}
		}
		double[] g = cholesky(a, b);
		if (g != null) {
			for (int i = 0; i < n; i++) {
				views.get(i).gain = Double.isFinite(g[i]) && g[i] > 0.2 && g[i] < 5 ? g[i] : 1;
			}
		}
	}

	private static double mean(ImageProcessor ip, double x, double y) {
		int cx = (int) Math.floor(x), cy = (int) Math.floor(y);
		double s = 0;
		int c = 0;
		for (int dy = -2; dy <= 2; dy++) {
			for (int dx = -2; dx <= 2; dx++) {
				int xx = cx + dx, yy = cy + dy;
				if (xx < 0 || yy < 0 || xx >= ip.getWidth() || yy >= ip.getHeight()) {
					continue;
				}
				double v;
				if (ip instanceof ColorProcessor cp) {
					int rgb = cp.get(xx, yy);
					v = (((rgb >> 16) & 255) + ((rgb >> 8) & 255) + (rgb & 255)) / 3.0;
				} else {
					v = ip.getPixelValue(xx, yy);
				}
				if (Double.isFinite(v)) {
					s += v;
					c++;
				}
			}
		}
		return c > 0 ? s / c : Double.NaN;
	}

	/* -------------------------------------------------------------- render */

	/* All planes of the images (the same number of planes: else the current plane) */
	private static ImagePlus render(List<View> views, int ref, Options o, Consumer<String> status) {
		List<View> placed = views.stream().filter(v -> v.placed).toList();
		ImagePlus first = views.get(ref).imp;
		boolean stacks = placed.stream().allMatch(v -> v.imp.getStackSize() == first.getStackSize() && v.imp.getBitDepth() == first.getBitDepth());
		int planes = stacks ? first.getStackSize() : 1;
		double s = o.scale / 100;
		/* The image to the result: scaled, moved to start at 0, 0 */
		double x0 = Double.MAX_VALUE, y0 = Double.MAX_VALUE, x1 = -Double.MAX_VALUE, y1 = -Double.MAX_VALUE;
		for (View v : placed) {
			for (double[] c : new double[][] { { 0, 0 }, { v.w, 0 }, { 0, v.h }, { v.w, v.h } }) {
				double[] p = v.toRef.apply(c[0], c[1]);
				x0 = Math.min(x0, p[0] * s);
				y0 = Math.min(y0, p[1] * s);
				x1 = Math.max(x1, p[0] * s);
				y1 = Math.max(y1, p[1] * s);
			}
		}
		int W = (int) Math.ceil(x1 - Math.floor(x0)), H = (int) Math.ceil(y1 - Math.floor(y0));
		Homography shift = Homography.translation(-Math.floor(x0), -Math.floor(y0)).times(Homography.scaling(s, s));
		int bytes = first.getBitDepth() == 24 ? 4 : Math.max(1, first.getBitDepth() / 8);
		long need = (long) W * H * planes * bytes + (long) W * H * 8;
		long free = IJ.maxMemory() - IJ.currentMemory();
		if (need > 0.8 * free) {
			/* the used memory includes garbage */
			System.gc();
			free = IJ.maxMemory() - IJ.currentMemory();
		}
		if (W <= 0 || H <= 0 || need > 0.8 * free) {
			throw new IllegalArgumentException(String.format(java.util.Locale.ROOT, "The result (%d x %d, %d planes) needs %.0f MB of memory, %.0f MB are free: please reduce the output scale.",
					W, H, planes, need / 1e6, free / 1e6));
		}
		int k = placed.size();
		Homography[] toSrc = new Homography[k];
		double[][] box = new double[k][];
		for (int i = 0; i < k; i++) {
			View v = placed.get(i);
			Homography toOut = shift.times(v.toRef);
			toSrc[i] = toOut.inverse();
			double bx0 = Double.MAX_VALUE, by0 = Double.MAX_VALUE, bx1 = -Double.MAX_VALUE, by1 = -Double.MAX_VALUE;
			for (double[] c : new double[][] { { 0, 0 }, { v.w, 0 }, { 0, v.h }, { v.w, v.h } }) {
				double[] p = toOut.apply(c[0], c[1]);
				bx0 = Math.min(bx0, p[0]);
				by0 = Math.min(by0, p[1]);
				bx1 = Math.max(bx1, p[0]);
				by1 = Math.max(by1, p[1]);
			}
			box[i] = new double[] { Math.max(0, Math.floor(bx0)), Math.max(0, Math.floor(by0)), Math.min(W, Math.ceil(bx1)), Math.min(H, Math.ceil(by1)) };
		}
		ImageStack out = new ImageStack(W, H, planes);
		for (int pl = 1; pl <= planes; pl++) {
			status.accept("stitching plane " + pl + " of " + planes);
			IJ.showProgress(pl - 1, planes);
			ImageProcessor op = first.getBitDepth() == 24 ? new ColorProcessor(W, H) : first.getProcessor().createProcessor(W, H);
			int pc = op.getNChannels();
			float[][] acc = new float[pc][W * H];
			float[] wsum = new float[W * H];
			float[][][] src = new float[k][pc][];
			for (int i = 0; i < k; i++) {
				ImageProcessor ip = stacks ? placed.get(i).imp.getStack().getProcessor(pl) : placed.get(i).imp.getProcessor();
				for (int ch = 0; ch < pc; ch++) {
					src[i][ch] = (float[]) ip.toFloat(ch, null).getPixels();
				}
			}
			/* Rows in bands, in parallel */
			int bands = Math.max(1, Math.min(H, o.threads * 4));
			parallel(o.threads, range(bands), band -> {
				int ya = band * H / bands, yb = (band + 1) * H / bands;
				double[] val = new double[pc];
				for (int i = 0; i < k; i++) {
					View v = placed.get(i);
					double[] bx = box[i];
					if (bx[3] <= ya || bx[1] >= yb) {
						continue;
					}
					double[] hm = toSrc[i].m;
					float g = (float) v.gain;
					double half = 0.5 * Math.min(v.w, v.h);
					for (int y = (int) Math.max(ya, bx[1]); y < Math.min(yb, bx[3]); y++) {
						for (int x = (int) bx[0]; x < bx[2]; x++) {
							double px = x + 0.5, py = y + 0.5;
							double w = hm[6] * px + hm[7] * py + hm[8];
							double sx = (hm[0] * px + hm[1] * py + hm[2]) / w - 0.5, sy = (hm[3] * px + hm[4] * py + hm[5]) / w - 0.5;
							if (sx < -0.5 || sy < -0.5 || sx > v.w - 0.5 || sy > v.h - 0.5) {
								continue;
							}
							double wgt = Math.max(1e-4, Math.min(Math.min(sx + 0.5, v.w - 0.5 - sx), Math.min(sy + 0.5, v.h - 0.5 - sy)) / half);
							int idx = y * W + x;
							boolean take = switch (o.blending) {
							case CENTRE -> wgt > wsum[idx];
							case FIRST -> wsum[idx] == 0;
							default -> true;
							};
							if (!take) {
								continue;
							}
							for (int ch = 0; ch < pc; ch++) {
								val[ch] = sample(src[i][ch], v.w, v.h, sx, sy, o.bilinear) * g;
							}
							if (o.blending == FEATHER) {
								for (int ch = 0; ch < pc; ch++) {
									acc[ch][idx] += (float) (val[ch] * wgt);
								}
								wsum[idx] += (float) wgt;
							} else {
								for (int ch = 0; ch < pc; ch++) {
									acc[ch][idx] = (float) val[ch];
								}
								wsum[idx] = o.blending == CENTRE ? (float) wgt : 1;
							}
						}
					}
				}
			});
			if (o.blending == FEATHER) {
				for (int i = 0; i < wsum.length; i++) {
					if (wsum[i] > 0) {
						for (int ch = 0; ch < pc; ch++) {
							acc[ch][i] /= wsum[i];
						}
					}
				}
			}
			for (int ch = 0; ch < pc; ch++) {
				op.setPixels(ch, new FloatProcessor(W, H, acc[ch]));
			}
			out.setProcessor(op, pl);
			if (stacks) {
				out.setSliceLabel(first.getStack().getSliceLabel(pl), pl);
			}
		}
		IJ.showProgress(1.0);
		ImagePlus res = new ImagePlus("Stitched", out);
		if (stacks) {
			res.setDimensions(first.getNChannels(), first.getNSlices(), first.getNFrames());
			if (first.isComposite() && first.getNChannels() > 1) {
				CompositeImage ci = new CompositeImage(res, ((CompositeImage) first).getMode());
				ci.setLuts(((CompositeImage) first).getLuts());
				res = ci;
			} else if (first.getBitDepth() != 24) {
				res.getProcessor().setLut(first.getProcessor().getLut());
				res.setDisplayRange(first.getDisplayRangeMin(), first.getDisplayRangeMax());
			}
			if (first.isHyperStack()) {
				res.setOpenAsHyperStack(true);
			}
		}
		/* The pixel size of the reference image, scaled */
		Calibration cal = first.getCalibration().copy();
		cal.pixelWidth /= s;
		cal.pixelHeight /= s;
		cal.xOrigin = 0;
		cal.yOrigin = 0;
		res.setCalibration(cal);
		return res;
	}

	private static float sample(float[] s, int w, int h, double x, double y, boolean bilinear) {
		if (!bilinear) {
			int ix = (int) Math.max(0, Math.min(w - 1, Math.round(x))), iy = (int) Math.max(0, Math.min(h - 1, Math.round(y)));
			return s[iy * w + ix];
		}
		x = Math.max(0, Math.min(w - 1, x));
		y = Math.max(0, Math.min(h - 1, y));
		int x0 = Math.max(0, Math.min(w - 2, (int) Math.floor(x))), y0 = Math.max(0, Math.min(h - 2, (int) Math.floor(y)));
		int x1 = Math.min(w - 1, x0 + 1), y1 = Math.min(h - 1, y0 + 1);
		double fx = x - x0, fy = y - y0;
		return (float) ((s[y0 * w + x0] * (1 - fx) + s[y0 * w + x1] * fx) * (1 - fy) + (s[y1 * w + x0] * (1 - fx) + s[y1 * w + x1] * fx) * fy);
	}

	/* --------------------------------------------------------------- utils */

	private static List<Integer> range(int n) {
		List<Integer> r = new ArrayList<>(n);
		for (int i = 0; i < n; i++) {
			r.add(i);
		}
		return r;
	}

	private static <T> void parallel(int threads, List<T> items, Consumer<T> work) {
		if (items.isEmpty()) {
			return;
		}
		ExecutorService ex = Executors.newFixedThreadPool(Math.max(1, Math.min(threads, items.size())));
		try {
			List<Future<?>> fs = new ArrayList<>();
			for (T it : items) {
				fs.add(ex.submit(() -> work.accept(it)));
			}
			for (Future<?> f : fs) {
				try {
					f.get();
				} catch (InterruptedException e) {
					Thread.currentThread().interrupt();
					throw new IllegalStateException("interrupted");
				} catch (ExecutionException e) {
					if (e.getCause() instanceof RuntimeException re) {
						throw re;
					}
					if (e.getCause() instanceof Error er) {
						throw er;
					}
					throw new IllegalStateException(e.getCause());
				}
			}
		} finally {
			ex.shutdownNow();
		}
	}
}
