package cavarev.phantom;

import java.io.OutputStream;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.Arrays;

import edu.stanford.rsl.conrad.data.numeric.Grid2D;

/** Render torso, heart and contrasted arteries for all or selected CAVAREV views as float32 images. */
public final class RenderCombined {
	public static void main(String[] args) throws Exception {
		if (args.length < 5) {
			System.err.println("usage: RenderCombined <scene dir/> <matrices.bin> <heart phases> <breathing phases> <output.bin> [projection,...]");
			System.err.println("       heart phases: file with 133 values or one fixed value; breathing phases: file or none; projections count from 1");
			System.exit(2);
		}
		CavarevGeometry geometry = new CavarevGeometry(Paths.get(args[1]));
		geometry.configure(null);
		double[] heart = phases(args[2]), breath = Breathing.phases(args[3]);
		int[] views = args.length > 5 ? Arrays.stream(args[5].split(",")).mapToInt(s -> Integer.parseInt(s) - 1).toArray()
				: java.util.stream.IntStream.range(0, CavarevGeometry.N).toArray();
		Path dir = Paths.get(args[0]), out = Paths.get(args[4]);

		CombinedRenderer renderer = new CombinedRenderer(geometry);
		renderer.add(SceneFile.readRaw(dir.resolve("card.4dsp")), CombinedRenderer.Cycle.CARDIAC);
		renderer.add(SceneFile.readRaw(dir.resolve("heart.4dsp")), CombinedRenderer.Cycle.CARDIAC);
		renderer.add(SceneFile.readRaw(dir.resolve("torso.4dsp")), CombinedRenderer.Cycle.BREATHING);
		renderer.configure();
		long t0 = System.nanoTime();
		ByteBuffer b = ByteBuffer.allocate(CavarevGeometry.WIDTH * CavarevGeometry.HEIGHT * 4).order(ByteOrder.LITTLE_ENDIAN);
		Files.createDirectories(out.toAbsolutePath().getParent());
		try (OutputStream os = Files.newOutputStream(out)) {
			for (int k : views) {
				Grid2D image = renderer.render(k, heart[k], breath[k], Breathing.heartShift(breath[k]));
				b.clear();
				b.asFloatBuffer().put(image.getBuffer());
				os.write(b.array());
			}
		}
		System.out.printf("%d projections in %.1f s, wrote %s%n", views.length, (System.nanoTime() - t0) / 1e9, out);
		System.exit(0); // CONRAD and JOCL leave worker threads running
	}

	private static double[] phases(String arg) throws Exception {
		if (Files.exists(Paths.get(arg))) return CavarevGeometry.readPhases(Paths.get(arg));
		double[] h = new double[CavarevGeometry.N];
		Arrays.fill(h, Double.parseDouble(arg));
		return h;
	}
}
