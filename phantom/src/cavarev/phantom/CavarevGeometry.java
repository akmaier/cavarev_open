package cavarev.phantom;

import java.io.IOException;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.HashMap;
import java.util.List;

import com.jogamp.opencl.CLDevice;
import com.jogamp.opencl.CLPlatform;

import edu.stanford.rsl.conrad.geometry.Projection;
import edu.stanford.rsl.conrad.geometry.trajectories.Trajectory;
import edu.stanford.rsl.conrad.numerics.SimpleMatrix;
import edu.stanford.rsl.conrad.utils.Configuration;
import edu.stanford.rsl.conrad.utils.RegKeys;

/** The original CAVAREV acquisition (matrices, detector, motion phases) as a CONRAD configuration. */
final class CavarevGeometry {
	static final int N = 133, WIDTH = 960, HEIGHT = 960;
	static final double PIXEL = 0.32;

	/** Original 3x4 matrices, row-major. Their depth is 1 at the iso-centre. */
	final double[][] matrices = new double[N][12];

	CavarevGeometry(Path file) throws IOException {
		ByteBuffer b = ByteBuffer.wrap(Files.readAllBytes(file)).order(ByteOrder.LITTLE_ENDIAN);
		if (b.remaining() != N * 12 * 4) throw new IOException(file + ": expected " + N + " 3x4 float32 matrices");
		for (double[] m : matrices) for (int i = 0; i < 12; i++) m[i] = b.getFloat();
	}

	/** Source to iso-centre distance along the principal ray of projection i, in mm. */
	double sourceToAxis(int i) {
		double[] m = matrices[i];
		return m[11] / Math.sqrt(m[8] * m[8] + m[9] * m[9] + m[10] * m[10]);
	}

	/** Install an in-memory CONRAD configuration; ~/Conrad.xml is neither read nor written. */
	void configure(String xcatDirectory) {
		Trajectory t = new Trajectory();
		t.setDetectorWidth(WIDTH);
		t.setDetectorHeight(HEIGHT);
		t.setPixelDimensionX(PIXEL);
		t.setPixelDimensionY(PIXEL);
		t.setProjectionStackSize(N);
		Projection[] p = new Projection[N];
		double sad = 0;
		for (int i = 0; i < N; i++) {
			SimpleMatrix m = new SimpleMatrix(3, 4);
			for (int k = 0; k < 12; k++) m.setElementValue(k / 4, k % 4, matrices[i][k]);
			p[i] = new Projection(m);
			sad += sourceToAxis(i) / N;
		}
		t.setProjectionMatrices(p);
		t.setNumProjectionMatrices(N);
		t.setSourceToAxisDistance(sad);
		t.setSourceToDetectorDistance(sad * 1.5);

		Configuration c = new Configuration();
		c.setRegistry(new HashMap<>());
		c.setGeometry(t);
		c.setNumSweeps(1);
		Configuration.setGlobalConfiguration(c);
		CLDevice d = CLPlatform.getDefault().getMaxFlopsDevice();
		c.getRegistry().put(RegKeys.OPENCL_DEVICE_SELECTION, d.getName() + " " + d.getVendor());
		c.getRegistry().put(RegKeys.XCAT_PATH, xcatDirectory);
		c.getRegistry().put(RegKeys.DISABLE_CENTERING_4DPHANTOM_PROJECTION_RENDERING, "true");
	}

	static double[] readPhases(Path file) throws IOException {
		List<String> lines = Files.readAllLines(file);
		double[] h = lines.stream().map(String::trim).filter(s -> !s.isEmpty()).mapToDouble(Double::parseDouble).toArray();
		if (h.length != N) throw new IOException(file + ": expected " + N + " phases, found " + h.length);
		return h;
	}
}
