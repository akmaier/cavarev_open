package cavarev.phantom;

import java.io.IOException;
import java.io.OutputStream;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.channels.FileChannel;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.Arrays;
import java.util.stream.IntStream;

import edu.stanford.rsl.conrad.data.numeric.Grid2D;
import edu.stanford.rsl.conrad.data.numeric.Grid3D;
import edu.stanford.rsl.conrad.filtering.CosineWeightingTool;
import edu.stanford.rsl.conrad.filtering.RampFilteringTool;
import edu.stanford.rsl.conrad.filtering.rampfilters.RamLakRampFilter;
import edu.stanford.rsl.conrad.filtering.rampfilters.RampFilter;
import edu.stanford.rsl.conrad.filtering.redundancy.TrajectoryParkerWeightingTool;
import edu.stanford.rsl.conrad.geometry.trajectories.Trajectory;
import edu.stanford.rsl.conrad.opencl.OpenCLBackProjector;
import edu.stanford.rsl.conrad.utils.Configuration;

/**
 * ECG-gated FDK with CONRAD, as an independent counterpart of the Python code in cavarev/. Raw projections
 * pass CONRAD's cosine weighting, Parker weighting and ramp filter; all are back-projected with OpenCL.
 */
public final class ReconstructFDK {
	private static final int W = CavarevGeometry.WIDTH, H = CavarevGeometry.HEIGHT, N = CavarevGeometry.N;

	public static void main(String[] args) throws Exception {
		if (args.length != 6 && args.length != 8) {
			System.err.println("usage: ReconstructFDK raw|filtered <projections.bin> <matrices.bin> <heart phases> <reference phase,width | none> <output.vol> [size voxel_mm]");
			System.exit(2);
		}
		boolean raw = args[0].equals("raw");
		if (!raw && !args[0].equals("filtered")) throw new IllegalArgumentException(args[0]);
		int size = args.length > 6 ? Integer.parseInt(args[6]) : 256;
		double voxel = args.length > 6 ? Double.parseDouble(args[7]) : 0.43;
		CavarevGeometry geometry = new CavarevGeometry(Paths.get(args[2]));
		geometry.configure(null);
		double[] weights = gating(CavarevGeometry.readPhases(Paths.get(args[3])), args[4]);

		Trajectory t = Configuration.getGlobalConfiguration().getGeometry();
		t.setReconDimensions(size, size, size);
		t.setReconVoxelSizes(new double[] {voxel, voxel, voxel});
		t.setOriginInPixelsX((size - 1) / 2.0);
		t.setOriginInPixelsY((size - 1) / 2.0);
		t.setOriginInPixelsZ((size - 1) / 2.0);

		long t0 = System.nanoTime();
		Grid2D[] images = new Grid2D[N];
		try (FileChannel c = FileChannel.open(Paths.get(args[1]))) {
			if (c.size() != 4L * N * W * H) throw new IOException(args[1] + ": unexpected size");
			for (int i = 0; i < N; i++) {
				if (weights[i] == 0) continue;
				ByteBuffer b = ByteBuffer.allocate(4 * W * H).order(ByteOrder.LITTLE_ENDIAN);
				for (long p = 4L * i * W * H; b.hasRemaining();) p += c.read(b, p);
				b.flip();
				images[i] = new Grid2D(W, H);
				b.asFloatBuffer().get(images[i].getBuffer());
			}
		}
		if (raw) filter(images);
		long t1 = System.nanoTime();

		int used = 0;
		for (int i = 0; i < N; i++) {
			if (images[i] == null) continue;
			float[] f = images[i].getBuffer();
			for (int k = 0; k < f.length; k++) f[k] *= (float) weights[i];
			used++;
		}
		Grid3D volume = new Projector().reconstruct(images);
		long t2 = System.nanoTime();
		write(Paths.get(args[5]), volume, size, voxel);
		System.out.printf("%s: %d of %d projections, filtering %.1f s, back-projection %.1f s%n", args[5], used, N, (t1 - t0) / 1e9, (t2 - t1) / 1e9);
		System.exit(0); // CONRAD and JOCL leave worker threads running
	}

	/** Runs CONRAD's back-projector on the projections that are present. */
	private static final class Projector extends OpenCLBackProjector {
		private static final long serialVersionUID = 1L;

		Grid3D reconstruct(Grid2D[] images) {
			init();
			for (int i = 0; i < images.length; i++) if (images[i] != null) backproject(images[i], i);
			waitForResult();
			return projectionVolume;
		}
	}

	/** cos^2 window around the reference phase, as in the original CAVAREV example. */
	private static double[] gating(double[] phases, String window) {
		double[] w = new double[phases.length];
		Arrays.fill(w, 1);
		if (window.equals("none")) return w;
		String[] p = window.split(",");
		double ref = Double.parseDouble(p[0]), width = Double.parseDouble(p[1]);
		for (int i = 0; i < w.length; i++) {
			double d = Math.abs(phases[i] - ref);
			d = Math.min(d, 1 - d);
			w[i] = d < width / 2 ? Math.pow(Math.cos(Math.PI * d / width), 2) : 0;
		}
		return w;
	}

	private static void filter(Grid2D[] images) {
		Configuration config = Configuration.getGlobalConfiguration();
		config.getGeometry().updatePrimaryAngles();
		CosineWeightingTool cosine = new CosineWeightingTool();
		cosine.configure();
		TrajectoryParkerWeightingTool parker = new TrajectoryParkerWeightingTool(); // finds the scan direction itself
		RampFilteringTool ramp = new RampFilteringTool();
		SmoothRamp kernel = new SmoothRamp();
		kernel.setConfiguration(config);
		ramp.setRamp(kernel);
		try {
			parker.configure();
			// warm up the cached weights before going parallel
			cosine.applyToolToImage(new Grid2D(W, H));
		} catch (Exception e) {
			throw new IllegalStateException(e);
		}
		double[][] redundancy = new double[N][];
		for (int i = 0; i < N; i++) redundancy[i] = parker.computeParkerWeights1D(i);
		IntStream.range(0, N).parallel().filter(i -> images[i] != null).forEach(i -> {
			try {
				Grid2D x = cosine.applyToolToImage(images[i]);
				// the FFT of CONRAD pads to the next power of two only: extend truncated rows smoothly
				Grid2D wide = new Grid2D(4 * W, H);
				int pad = 3 * W / 2;
				for (int v = 0; v < H; v++)
					for (int u = 0; u < 4 * W; u++) {
						int c = Math.min(W - 1, Math.max(0, u - pad)), out = Math.abs(u - pad - c);
						double fade = out == 0 ? 1 : Math.pow(Math.cos(Math.PI / 2 * Math.min(1, out / (0.6 * W))), 2);
						wide.setAtIndex(u, v, (float) (fade * x.getAtIndex(c, v) * redundancy[i][c]));
					}
				wide = ramp.applyToolToImage(wide);
				Grid2D y = new Grid2D(W, H);
				for (int v = 0; v < H; v++) for (int u = 0; u < W; u++) y.setAtIndex(u, v, wide.getAtIndex(u + pad, v));
				images[i] = y;
			} catch (Exception e) {
				throw new IllegalStateException(e);
			}
		});
	}

	/** CONRAD's Ram-Lak filter with the Gaussian smoothing of the original CAVAREV data (sigma 2.1 pixels). */
	private static final class SmoothRamp extends RamLakRampFilter {
		private static final long serialVersionUID = 1L;

		@Override
		public double getFilterWeight(double ku) {
			return Math.exp(-0.5 * Math.pow(2.1 * ku, 2));
		}

		@Override
		public RampFilter clone() {
			SmoothRamp r = new SmoothRamp();
			r.setSourceToAxisDistance(getSourceToAxisDistance());
			r.setSourceToDetectorDistance(getSourceToDetectorDistance());
			r.setCutOffFrequency(getCutOffFrequency());
			r.setPhysicalPixelWidthInMilimeters(getPhysicalPixelWidthInMilimeters());
			return r;
		}
	}

	/** Save as 8 bit with min/max scaling, like the original example and cavarev.to_uint8. */
	private static void write(Path file, Grid3D volume, int size, double voxel) throws IOException {
		double lo = Double.MAX_VALUE, hi = -Double.MAX_VALUE;
		for (Grid2D g : volume.getBuffer())
			for (float f : g.getBuffer()) {
				lo = Math.min(lo, f);
				hi = Math.max(hi, f);
			}
		ByteBuffer h = ByteBuffer.allocate(28).order(ByteOrder.LITTLE_ENDIAN);
		for (int d = 0; d < 3; d++) h.putFloat((float) (-0.5 * voxel * (size - 1)));
		for (int d = 0; d < 3; d++) h.putInt(size);
		h.putFloat((float) voxel);
		try (OutputStream o = Files.newOutputStream(file)) {
			o.write(h.array());
			byte[] b = new byte[size * size];
			for (Grid2D g : volume.getBuffer()) {
				float[] f = g.getBuffer();
				for (int i = 0; i < b.length; i++) b[i] = (byte) (int) Math.floor((f[i] - lo) * 255 / (hi - lo) + 0.5);
				o.write(b);
			}
		}
	}
}
