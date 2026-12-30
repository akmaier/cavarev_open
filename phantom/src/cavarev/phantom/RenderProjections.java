package cavarev.phantom;

import java.io.OutputStream;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;

import edu.stanford.rsl.conrad.data.numeric.Grid2D;
import edu.stanford.rsl.conrad.phantom.xcat.WholeBodyScene;
import edu.stanford.rsl.conrad.utils.Configuration;

/** Render the coronary path length (mm) for all CAVAREV views as float32, 133 x 960 x 960. */
public final class RenderProjections {
	public static void main(String[] args) throws Exception {
		if (args.length != 4) {
			System.err.println("usage: RenderProjections <scene.4dsp> <matrices.bin> <phasedata.txt> <output.bin>");
			System.exit(2);
		}
		CavarevGeometry geometry = new CavarevGeometry(Paths.get(args[1]));
		geometry.configure(null);
		double sad = Configuration.getGlobalConfiguration().getGeometry().getSourceToAxisDistance();

		long t0 = System.nanoTime();
		WholeBodyScene scene = SceneFile.read(Paths.get(args[0]), CavarevGeometry.readPhases(Paths.get(args[2])));
		long t1 = System.nanoTime();
		PathLengthRenderer renderer = new PathLengthRenderer();
		renderer.setPhantom(scene);
		renderer.configure();
		renderer.createPhantom();
		long t2 = System.nanoTime();

		Path out = Paths.get(args[3]);
		if (out.toAbsolutePath().getParent() != null) Files.createDirectories(out.toAbsolutePath().getParent());
		ByteBuffer row = ByteBuffer.allocate(CavarevGeometry.WIDTH * CavarevGeometry.HEIGHT * 4).order(ByteOrder.LITTLE_ENDIAN);
		try (OutputStream os = Files.newOutputStream(out)) {
			for (int k = 0; k < CavarevGeometry.N; k++) {
				Grid2D image = renderer.getNextProjection();
				PathLengthRenderer.toRayLength(image, geometry.matrices[k], geometry.sourceToAxis(k) / sad);
				row.clear();
				row.asFloatBuffer().put(image.getBuffer());
				os.write(row.array());
			}
		}
		System.out.printf("loading %.1f s, rendering %.1f s, wrote %s%n", (t1 - t0) / 1e9, (t2 - t1) / 1e9, out);
		System.exit(0); // CONRAD and JOCL leave worker threads running
	}
}
