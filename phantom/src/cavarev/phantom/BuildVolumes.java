package cavarev.phantom;

import java.io.BufferedOutputStream;
import java.io.IOException;
import java.io.OutputStream;
import java.io.OutputStreamWriter;
import java.io.PrintWriter;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.FloatBuffer;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.Locale;
import java.util.stream.IntStream;
import java.util.zip.GZIPOutputStream;

import com.jogamp.opencl.CLBuffer;
import com.jogamp.opencl.CLCommandQueue;
import com.jogamp.opencl.CLContext;
import com.jogamp.opencl.CLDevice;
import com.jogamp.opencl.CLMemory.Mem;

import edu.stanford.rsl.conrad.geometry.splines.TimeVariantSurfaceBSpline;
import edu.stanford.rsl.conrad.numerics.SimpleVector;
import edu.stanford.rsl.conrad.opencl.OpenCLEvaluatable;
import edu.stanford.rsl.conrad.opencl.OpenCLUtil;
import edu.stanford.rsl.conrad.phantom.xcat.WholeBodyScene;

/**
 * Ground truth: one binary vessel volume per projection, in the CAVAREV 1.0 volume format (gzipped).
 * CONRAD evaluates the artery surfaces on the GPU with the sampling of its projection renderer; the
 * closed meshes are then filled. A voxel is vessel if its centre lies inside an artery.
 */
public final class BuildVolumes {
	/** Samples along and around each artery, as in OpenCLProjectionPhantomRenderer. */
	private static final int ALONG = 100, AROUND = 100;
	private static final double MARGIN = 2;

	public static void main(String[] args) throws Exception {
		if (args.length != 6) {
			System.err.println("usage: BuildVolumes <scene.4dsp> <matrices.bin> <heart phases> <breathing phases|none> <voxel mm> <output dir/>");
			System.exit(2);
		}
		new CavarevGeometry(Paths.get(args[1])).configure(null);
		double[] phases = CavarevGeometry.readPhases(Paths.get(args[2]));
		WholeBodyScene scene = SceneFile.read(Paths.get(args[0]), phases);
		double voxel = Double.parseDouble(args[4]);
		Path dir = Paths.get(args[5]);
		Files.createDirectories(dir);

		long t0 = System.nanoTime();
		float[][][] meshes = evaluate(scene, phases);

		double[] breath = Breathing.phases(args[3]);
		for (int k = 0; k < phases.length; k++) {
			SimpleVector shift = Breathing.heartShift(breath[k]);
			for (float[] m : meshes[k])
				for (int i = 0; i < m.length; i++) m[i] += (float) shift.getElement(i % 3);
		}

		writeCentrelines(dir.resolve("centrelines.csv.gz"), scene, meshes);

		// one grid for all phases, with voxel centres at multiples of the voxel size from the iso-centre
		int[] first = new int[3], size = new int[3];
		for (int d = 0; d < 3; d++) {
			double lo = Double.MAX_VALUE, hi = -Double.MAX_VALUE;
			for (float[][] phase : meshes)
				for (float[] m : phase)
					for (int i = d; i < m.length; i += 3) {
						lo = Math.min(lo, m[i]);
						hi = Math.max(hi, m[i]);
					}
			first[d] = (int) Math.floor((lo - MARGIN) / voxel);
			size[d] = (int) Math.ceil((hi + MARGIN) / voxel) - first[d] + 1;
		}
		System.out.printf("grid %d x %d x %d, voxel %.3f mm%n", size[0], size[1], size[2], voxel);

		double[] filled = new double[phases.length], exact = new double[phases.length];
		IntStream.range(0, phases.length).parallel().forEach(k -> {
			byte[] mask = new byte[size[0] * size[1] * size[2]];
			for (float[] m : meshes[k]) exact[k] += fill(m, first, size, voxel, mask);
			for (byte b : mask) filled[k] += b;
			filled[k] *= voxel * voxel * voxel;
			try {
				write(dir.resolve(String.format("phase_%03d.vol.gz", k + 1)), mask, first, size, voxel);
			} catch (IOException e) {
				throw new java.io.UncheckedIOException(e);
			}
		});
		for (int k = 0; k < phases.length; k += 19)
			System.out.printf("phase %.3f: filled %.0f mm3, sum of artery meshes %.0f mm3%n", phases[k], filled[k], exact[k]);
		System.out.printf("%d volumes in %.1f s, wrote %s%n", phases.length, (System.nanoTime() - t0) / 1e9, dir);
		System.exit(0); // CONRAD and JOCL leave worker threads running
	}

	/** Surface points [phase][artery][3 * (around * ALONG + along) + axis]. */
	private static float[][][] evaluate(WholeBodyScene scene, double[] phases) {
		int n = scene.getVariants().size(), points = ALONG * AROUND;
		float[][][] out = new float[phases.length][n][3 * points];
		CLContext context = OpenCLUtil.createContext();
		CLDevice device = context.getMaxFlopsDevice();
		CLCommandQueue queue = device.createCommandQueue();
		CLBuffer<FloatBuffer> in = context.createFloatBuffer(3 * points, Mem.READ_ONLY);
		CLBuffer<FloatBuffer> result = context.createFloatBuffer(3 * points, Mem.READ_WRITE);
		for (int a = 0; a < n; a++) {
			TimeVariantSurfaceBSpline v = scene.getVariants().get(a);
			OpenCLEvaluatable surface = OpenCLUtil.getOpenCLEvaluatableSubclass(v, device);
			for (int k = 0; k < phases.length; k++) {
				float t = (float) SceneFile.parameter(phases[k]);
				FloatBuffer b = in.getBuffer();
				b.rewind();
				for (int j = 0; j < AROUND; j++)
					for (int i = 0; i < ALONG; i++) b.put(i / (float) ALONG).put(j / (float) AROUND).put(t);
				b.rewind();
				queue.putWriteBuffer(in, true);
				surface.evaluate(in, result);
				queue.putReadBuffer(result, true);
				result.getBuffer().rewind();
				result.getBuffer().get(out[k][a]);
				result.getBuffer().rewind();
			}
		}
		context.release();
		return out;
	}

	/** Centre and mean radius of each cross-section of the surfaces that are rendered and voxelised. */
	private static void writeCentrelines(Path file, WholeBodyScene scene, float[][][] meshes) throws IOException {
		try (PrintWriter w = new PrintWriter(new OutputStreamWriter(new GZIPOutputStream(Files.newOutputStream(file)), StandardCharsets.US_ASCII))) {
			w.print("projection,vessel,point,x_mm,y_mm,z_mm,radius_mm\n");
			for (int k = 0; k < meshes.length; k++)
				for (int a = 0; a < meshes[k].length; a++) {
					float[] m = meshes[k][a];
					String name = scene.getVariants().get(a).getTitle().replaceAll("[^A-Z0-9]", "");
					double[] last = null;
					int point = 0;
					for (int i = 0; i < ALONG; i++) {
						double[] c = new double[3]; // weighted by arc length, as samples cluster at the seam
						double length = 0, radius = 0;
						for (int pass = 0; pass < 2; pass++) {
							length = 0;
							double[] sum = new double[3];
							for (int j = 0; j < AROUND; j++) {
								int p = 3 * (j * ALONG + i), q = 3 * ((j + 1) % AROUND * ALONG + i);
								double e = Math.sqrt(sq(m[p] - m[q]) + sq(m[p + 1] - m[q + 1]) + sq(m[p + 2] - m[q + 2]));
								double[] mid = {(m[p] + m[q]) / 2, (m[p + 1] + m[q + 1]) / 2, (m[p + 2] + m[q + 2]) / 2};
								length += e;
								if (pass == 0) for (int d = 0; d < 3; d++) sum[d] += e * mid[d];
								else radius += e * Math.sqrt(sq(mid[0] - c[0]) + sq(mid[1] - c[1]) + sq(mid[2] - c[2]));
							}
							if (pass == 0) for (int d = 0; d < 3; d++) c[d] = length > 0 ? sum[d] / length : m[3 * i + d]; // ends taper to a point
						}
						// the spline repeats its end sections
						if (last != null && Math.sqrt(sq(c[0] - last[0]) + sq(c[1] - last[1]) + sq(c[2] - last[2])) < 1e-3) continue;
						last = c;
						w.printf(Locale.ROOT, "%d,%s,%d,%.3f,%.3f,%.3f,%.3f\n", k + 1, name, point++, c[0], c[1], c[2], length > 0 ? radius / length : 0);
					}
				}
		}
	}

	private static double sq(double x) {
		return x * x;
	}

	/** Fill one closed artery into the mask and return the volume enclosed by its mesh in mm3. */
	private static double fill(float[] mesh, int[] first, int[] size, double voxel, byte[] mask) {
		// vertices in voxel units, followed by the centres of the two end caps
		int n = ALONG * AROUND;
		double[][] p = new double[n + 2][3];
		int[] lo = new int[3], hi = new int[3];
		for (int d = 0; d < 3; d++) {
			double min = Double.MAX_VALUE, max = -Double.MAX_VALUE;
			for (int i = 0; i < n; i++) {
				p[i][d] = mesh[3 * i + d] / voxel - first[d];
				min = Math.min(min, p[i][d]);
				max = Math.max(max, p[i][d]);
			}
			for (int j = 0; j < AROUND; j++) {
				p[n][d] += p[j * ALONG][d] / AROUND;
				p[n + 1][d] += p[j * ALONG + ALONG - 1][d] / AROUND;
			}
			lo[d] = (int) Math.floor(min);
			hi[d] = (int) Math.ceil(max) + 1;
		}
		int nx = hi[0] - lo[0] + 1, ny = hi[1] - lo[1] + 1, nz = hi[2] - lo[2] + 1;
		int[] winding = new int[nx * ny * nz]; // change of the winding number along x
		double volume = 0;
		for (int j = 0; j < AROUND; j++) {
			int a = j * ALONG, b = (j + 1) % AROUND * ALONG;
			for (int i = 0; i + 1 < ALONG; i++) {
				volume += triangle(p[a + i], p[a + i + 1], p[b + i], lo, nx, ny, winding);
				volume += triangle(p[a + i + 1], p[b + i + 1], p[b + i], lo, nx, ny, winding);
			}
			volume += triangle(p[n], p[a], p[b], lo, nx, ny, winding);
			volume += triangle(p[n + 1], p[b + ALONG - 1], p[a + ALONG - 1], lo, nx, ny, winding);
		}
		for (int z = 0; z < nz; z++)
			for (int y = 0; y < ny; y++) {
				int w = 0, row = (z * ny + y) * nx;
				for (int x = 0; x < nx; x++) {
					w += winding[row + x];
					if (w != 0) mask[((z + lo[2]) * size[1] + y + lo[1]) * size[0] + x + lo[0]] = 1;
				}
				if (w != 0) throw new IllegalStateException("artery mesh is not closed");
			}
		return Math.abs(volume) * voxel * voxel * voxel;
	}

	/**
	 * Record where rays along x cross the triangle; returns its signed volume towards the origin.
	 * Half-open rules and a fixed vertex order per edge make neighbouring triangles share rays exactly.
	 */
	private static double triangle(double[] a, double[] b, double[] c, int[] lo, int nx, int ny, int[] winding) {
		double ux = b[0] - a[0], uy = b[1] - a[1], uz = b[2] - a[2], vx = c[0] - a[0], vy = c[1] - a[1], vz = c[2] - a[2];
		double mx = uy * vz - uz * vy, my = uz * vx - ux * vz, mz = ux * vy - uy * vx;
		double volume = (a[0] * mx + a[1] * my + a[2] * mz) / 6;
		if (mx == 0) return volume; // parallel to the rays
		int sign = mx > 0 ? -1 : 1;
		double min = Math.min(a[2], Math.min(b[2], c[2])), max = Math.max(a[2], Math.max(b[2], c[2]));
		for (int z = (int) Math.ceil(min); z <= max; z++) {
			double[] y = {Double.NaN, Double.NaN};
			int hits = 0;
			for (double[][] e : new double[][][] {{a, b}, {b, c}, {c, a}})
				if ((e[0][2] <= z) != (e[1][2] <= z)) y[hits++] = crossing(e[0], e[1], z);
			if (hits != 2) continue;
			double from = Math.min(y[0], y[1]), to = Math.max(y[0], y[1]);
			for (int r = (int) Math.ceil(from); r < to; r++) {
				double x = a[0] - ((r - a[1]) * my + (z - a[2]) * mz) / mx;
				x = Math.min(Math.max(x, Math.min(a[0], Math.min(b[0], c[0]))), Math.max(a[0], Math.max(b[0], c[0])));
				winding[((z - lo[2]) * ny + r - lo[1]) * nx + (int) Math.ceil(x) - lo[0]] += sign;
			}
		}
		return volume;
	}

	private static double crossing(double[] p, double[] q, double z) {
		if (p[2] > q[2]) return crossing(q, p, z);
		return p[1] + (z - p[2]) / (q[2] - p[2]) * (q[1] - p[1]);
	}

	private static void write(Path file, byte[] mask, int[] first, int[] size, double voxel) throws IOException {
		ByteBuffer h = ByteBuffer.allocate(28).order(ByteOrder.LITTLE_ENDIAN);
		for (int f : first) h.putFloat((float) (f * voxel));
		for (int s : size) h.putInt(s);
		h.putFloat((float) voxel);
		try (OutputStream o = new BufferedOutputStream(new GZIPOutputStream(Files.newOutputStream(file), 1 << 16))) {
			o.write(h.array());
			o.write(mask);
		}
	}
}
